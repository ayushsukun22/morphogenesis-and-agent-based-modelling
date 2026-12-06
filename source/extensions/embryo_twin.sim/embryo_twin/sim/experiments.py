"""Live, resettable E014-E019 assays, independent of Kit and research scripts."""
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
import csv
import json
import hashlib

import numpy as np

from .cell import Cell
from .simulation import EmbryoSimulation
from . import experiment_rules as rules


@dataclass(frozen=True)
class ExperimentConfig:
    setup: str = 'original'
    seed: int = 42
    selective: bool = False
    match_attraction: bool = False
    mechanics: str = 'material_junctions'
    load: str = 'one_front_cell'
    junctions: bool = True
    guidance: bool = True
    inhibition: bool = True
    prepattern: bool = False
    active_motion: bool = True
    matched_budget: bool = True
    force_budget: float = 7.5
    follower_fraction: float = 0.
    steeper: bool = False
    contracted: bool = False

    def __post_init__(self):
        if self.setup not in ('original', 'adhesion', 'mechanics', 'sprouting', 'force', 'signaling'):
            raise ValueError('Unknown experiment setup')
        if self.seed < 0:
            raise ValueError('Seed must be nonnegative')
        if self.mechanics not in ('original', 'stiffer', 'short_range', 'material_junctions'):
            raise ValueError('Unknown mechanical rule')
        if self.load not in ('none', 'one_front_cell', 'all_mobile'):
            raise ValueError('Unknown imposed load')
        if not np.isfinite(self.force_budget) or not 0 <= self.force_budget <= 100:
            raise ValueError('Force budget must be finite and between 0 and 100')
        if not np.isfinite(self.follower_fraction) or not 0 <= self.follower_fraction <= 1:
            raise ValueError('Follower weight must be between 0 and 1')

    @property
    def condition(self):
        if self.setup == 'original':
            return 'original'
        if self.setup == 'mechanics':
            return f'{self.mechanics}/{self.load}'
        if self.setup == 'signaling':
            circuit = 'no_inhibition' if not self.inhibition else ('steeper' if self.steeper else 'E015')
            return f'{"contracted_E015" if self.contracted else "initial_sheet"}/{circuit}'
        if self.setup in ('sprouting', 'force'):
            signal = 'both' if self.guidance and self.inhibition else ('guidance' if self.guidance else ('competition' if self.inhibition else 'neither'))
            if self.setup == 'force':
                signal = f'F{self.force_budget:g}_b{self.follower_fraction:g}' if self.matched_budget else 'per-cell traction'
            return f'{self.setup}/{signal}/{"junctions" if self.junctions else "no junctions"}/{"prepatterned" if self.prepattern else "immediate"}' + ('' if self.active_motion else '/motion off')
        if self.selective:
            return 'selective_compensated' if self.match_attraction else 'selective'
        return 'uniform_reduced' if self.match_attraction else 'equal'


class AdhesionSimulation:
    """E014 fine-step protocol: fixed identities, radii, no GRN/fields/growth."""
    MAX_CELLS = 1500
    fixed_dt = .0015625
    horizon = 5.
    growth_rate = 0.
    division_radius = .9

    def __init__(self, config):
        self.config = config
        self.reset()

    def reset(self):
        rng = np.random.default_rng(self.config.seed)
        self.positions = np.array(list(np.ndindex(4, 4, 4)), dtype=float) * 1.05
        self.positions += rng.normal(0, .025, self.positions.shape)
        self.positions -= self.positions.mean(axis=0)
        self.labels = np.repeat([0, 1], 32)
        rng.shuffle(self.labels)
        d = np.linalg.norm(self.positions[:, None] - self.positions[None, :], axis=2)
        pairs = np.triu((d > 1e-8) & (d <= 2.5), 1)
        mixed = self.labels[:, None] != self.labels[None, :]
        mean = float(np.where(mixed, .2, 1.)[pairs].mean())
        conditions = {'equal': (1., 1.), 'uniform_reduced': (mean, mean),
                      'selective': (1., .2), 'selective_compensated': (1/mean, .2/mean)}
        self.same, self.cross = conditions[self.config.condition]
        self.cells = {i + 1: Cell(cell_id=i + 1, position=p, radius=.5,
                                 fate=f'IDENTITY_{self.labels[i]}', adhesion_strength=.7,
                                 protrusion_strength=0.) for i, p in enumerate(self.positions)}
        self.steps = 0
        self.time = 0.
        self.history = [self.metrics()]

    @property
    def complete(self):
        return self.steps >= round(self.horizon / self.fixed_dt)

    def alive_cells(self):
        return list(self.cells.values())

    def update(self, dt):
        if not np.isclose(dt, self.fixed_dt, rtol=0, atol=1e-15):
            raise ValueError('The adhesion protocol requires its fixed timestep')
        if self.complete:
            return
        delta = self.positions[None, :, :] - self.positions[:, None, :]
        d = np.linalg.norm(delta, axis=2)
        valid = (d > 1e-8) & (d <= 2.5)
        adhesion = .7**2 * np.where(self.labels[:, None] == self.labels[None, :], self.same, self.cross)
        magnitude = np.where(valid, adhesion - 4 * np.maximum(1-d, 0), 0.)
        force = np.sum(delta / np.maximum(d[:, :, None], 1e-8) * magnitude[:, :, None], axis=1)
        self.positions += dt * force / 2
        for i, cell in enumerate(self.cells.values()):
            cell.velocity = force[i] / 2
            cell.pressure = float(np.linalg.norm(force[i]))
        self.steps += 1
        self.time = self.steps * self.fixed_dt
        if self.steps % 320 == 0:
            self.history.append(self.metrics())

    def metrics(self):
        x = self.positions
        d = np.linalg.norm(x[:, None] - x[None, :], axis=2)
        edges = np.triu((d > 1e-8) & (d <= 1.2), 1)
        mixed = self.labels[:, None] != self.labels[None, :]
        centered = x - x.mean(axis=0)
        return dict(time=self.time, cells=64,
                    rms_radius=float(np.sqrt(np.mean(np.sum(centered**2, axis=1)))),
                    unlike_contact_fraction=float((edges & mixed).sum() / edges.sum()) if edges.any() else 0.,
                    contact_edges=int(edges.sum()))


class SheetSimulation:
    """Live E015-E019 protocols and explicitly configured mechanism comparisons."""
    MAX_CELLS = 1500
    growth_rate = 0.
    division_radius = .9

    def __init__(self, config):
        self.config = config
        self.reset()

    def reset(self):
        c = self.config
        self.positions, self.fixed, self.activity = rules.initial_sheet(c.seed)
        self.inhibitor = np.zeros(36)
        if c.setup == 'signaling' and c.contracted:
            # Reconstruct the E015 neither-arm input, avoiding a runtime data-file dependency.
            precursor = SheetSimulation(ExperimentConfig(setup='sprouting', seed=c.seed,
                junctions=False, guidance=False, inhibition=False))
            while not precursor.complete:
                precursor.update(precursor.fixed_dt)
            self.positions[:] = precursor.positions
        self.rest = np.linalg.norm(self.positions[:, None] - self.positions[None, :], axis=2)
        self.material = c.mechanics == 'material_junctions' if c.setup == 'mechanics' else c.junctions and c.setup != 'signaling'
        self.bonds = rules.graph(self.positions) if self.material else np.zeros((36, 36), bool)
        self.leader = int(np.arange(30, 36)[np.argmin(np.abs(self.positions[30:36, 1]))])
        if c.prepattern and c.setup in ('sprouting', 'force'):
            for _ in range(400):
                self.activity, self.inhibitor = rules.regulate(self.positions, self.activity, self.inhibitor, c.inhibition)
        self.fixed_dt = .0025 if c.setup == 'mechanics' else (.025 if c.setup == 'signaling' else .05)
        self.horizon = 5. if c.setup == 'mechanics' else (20. if c.setup == 'signaling' else 12.)
        self.initial_positions = self.positions.copy()
        self.steps = 0
        self.time = 0.
        self.broken = 0
        self.last_active = np.zeros_like(self.positions)
        self.cells = {i+1: Cell(cell_id=i+1, position=p, radius=.5,
                      fate='FIXED_PARENT' if self.fixed[i] else 'MOBILE',
                      adhesion_strength=.7, protrusion_strength=0.) for i, p in enumerate(self.positions)}
        self.history = [self.metrics()]

    def alive_cells(self):
        return list(self.cells.values())

    @property
    def complete(self):
        return self.steps >= round(self.horizon / self.fixed_dt)

    def update(self, dt):
        if not np.isclose(dt, self.fixed_dt, rtol=0, atol=1e-15):
            raise ValueError('This protocol requires its fixed timestep')
        if self.complete:
            return
        c = self.config
        if c.setup == 'signaling':
            self.activity, self.inhibitor = rules.regulate(self.positions, self.activity, self.inhibitor,
                c.inhibition, dt, uniform=True, steeper=c.steeper)
        else:
            if c.setup == 'mechanics':
                active = np.zeros_like(self.positions)
                if c.load == 'one_front_cell':
                    active[self.leader, 0] = 2.5
                elif c.load == 'all_mobile':
                    active[~self.fixed, 0] = 2.5
                substeps = 1
                repulsion, cutoff = {'original': (4., 2.5), 'stiffer': (40., 2.5),
                    'short_range': (40., 1.2), 'material_junctions': (40., 1.2)}[c.mechanics]
            else:
                self.activity, self.inhibitor = rules.regulate(self.positions, self.activity, self.inhibitor, c.inhibition)
                if c.setup == 'force' and c.matched_budget:
                    active = rules.allocate(self.activity, self.fixed, c.force_budget, c.follower_fraction)
                else:
                    active = rules.traction(self.positions, self.activity, True if c.setup == 'force' else c.guidance)
                substeps = 32
                repulsion, cutoff = (40., 1.2) if c.setup == 'force' else (4., 2.5)
            if not c.active_motion:
                active[:] = 0
            active[self.fixed] = 0
            self.last_active = active.copy()
            for _ in range(substeps):
                if self.material:
                    force = rules.force(self.positions, 40., 1.2, self.bonds, self.rest)
                elif c.setup == 'sprouting':
                    force = rules.passive_force(self.positions)
                else:
                    force = rules.force(self.positions, repulsion, cutoff)
                force += active
                force[self.fixed] = 0
                self.positions += dt/substeps * force/2
                if self.material:
                    distance = np.linalg.norm(self.positions[:, None] - self.positions[None, :], axis=2)
                    remove = self.bonds & (distance > 1.6)
                    self.broken += int(np.triu(remove, 1).sum())
                    self.bonds[remove] = False
            for i, cell in enumerate(self.cells.values()):
                cell.velocity = force[i]/2
                cell.pressure = float(np.linalg.norm(force[i]))
        self.steps += 1
        self.time = self.steps*self.fixed_dt
        period = .25 if c.setup == 'mechanics' else .5
        if self.steps % round(period/self.fixed_dt) == 0:
            self.history.append(self.metrics())

    def metrics(self):
        x = self.positions
        geometric = rules.attached(rules.graph(x), self.fixed)
        material = rules.attached(self.bonds, self.fixed)
        dist = np.linalg.norm(x[:, None]-x[None, :], axis=2)
        return dict(time=self.time, cells=36,
            geometric_attachment=float(geometric[~self.fixed].mean()),
            material_attachment=float(material[~self.fixed].mean()) if self.material else None,
            geometric_extent=float(max(0, x[geometric, 0].max())),
            material_extent=float(max(0, x[material, 0].max())) if self.material else None,
            loaded_cell_displacement=float(x[self.leader, 0]-self.initial_positions[self.leader, 0]),
            max_overlap=float(np.maximum(1-dist[np.triu_indices(36, 1)], 0).max()),
            activity_std=float(self.activity.std()), high_activity_cells=int((self.activity > .6).sum()),
            broken_junctions=self.broken, junction_edges=int(np.triu(self.bonds, 1).sum()),
            last_total_force=float(self.last_active[:, 0].sum()))


def create_simulation(config):
    if config.setup == 'adhesion':
        return AdhesionSimulation(config)
    if config.setup != 'original':
        return SheetSimulation(config)
    sim = EmbryoSimulation()
    if config.seed != 42:
        sim.rng = np.random.default_rng(config.seed)
        sim._spawn_seed_cell()
    return sim


class ExperimentRunner:
    """Accumulate display time; assay steps never depend on rendering speed."""
    def __init__(self, config=ExperimentConfig()):
        self.config = config
        self.simulation = create_simulation(config)
        self.accumulator = 0.

    def advance(self, elapsed, speed):
        dt = min(max(float(elapsed), 0.), .1) * speed
        if self.config.setup == 'original':
            self.simulation.update(dt)  # Preserve original application's stepping.
            return
        self.accumulator += dt
        for _ in range(256):  # Bound UI work, retaining unprocessed time.
            if self.simulation.complete:
                self.accumulator = 0.
                break
            if self.accumulator + 1e-12 < self.simulation.fixed_dt:
                break
            self.simulation.update(self.simulation.fixed_dt)
            self.accumulator = max(0., self.accumulator - self.simulation.fixed_dt)

    def save(self, root):
        folder = Path(root) / datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
        folder.mkdir(parents=True, exist_ok=False)
        sim = self.simulation
        cells = sim.alive_cells()
        settings = dict(config=asdict(self.config), condition=self.config.condition,
                        time=sim.time, fixed_dt=getattr(sim, 'fixed_dt', None),
                        stepping='legacy frame timestep' if self.config.setup == 'original' else 'fixed',
                        snapshot_only=True, note='State export, not a complete restart checkpoint')
        arrays = dict(positions=np.array([c.position for c in cells]),
                      radii=np.array([c.radius for c in cells]),
                      cell_ids=np.array([c.cell_id for c in cells]),
                      snail=np.array([c.grn.snail for c in cells]))
        if self.config.setup == 'adhesion':
            arrays['labels'] = sim.labels
            settings.update(same_multiplier=sim.same, cross_multiplier=sim.cross,
                            cutoff=2.5, repulsion=4., damping=2., per_cell_adhesion=.7,
                            contact_threshold=1.2, horizon=sim.horizon,
                            grn=False, growth=False, fields=False, active_motion=False)
        elif self.config.setup != 'original':
            arrays.update(fixed=sim.fixed, activity=sim.activity, inhibitor=sim.inhibitor,
                          bonds=sim.bonds, rest=sim.rest, last_active=sim.last_active,
                          initial_positions=sim.initial_positions)
            settings.update(horizon=sim.horizon, grn=False, growth=False, fields=False,
                active_motion=self.config.active_motion and self.config.setup != 'signaling',
                material_junctions=sim.material, broken_junctions=sim.broken,
                signaling=self.config.setup != 'mechanics', regulator_dt=(.025 if self.config.setup == 'signaling' else .05) if self.config.setup != 'mechanics' else None,
                mechanical_substeps=32 if self.config.setup in ('sprouting', 'force') else 1,
                prepattern_duration=20 if self.config.prepattern and self.config.setup in ('sprouting', 'force') else 0,
                spring=4., break_distance=1.6, contact_threshold=1.2, damping=2.,
                note='State export, not a complete restart checkpoint. Changed control combinations are new exploratory conditions.')
        settings['code_sha256'] = {name: hashlib.sha256((Path(__file__).parent/name).read_bytes()).hexdigest()
                                   for name in ('experiments.py', 'experiment_rules.py', 'simulation.py', 'mechanics.py', 'grn.py')}
        if self.config.setup != 'original':
            rows = list(sim.history)
            if rows[-1]['time'] != sim.time:
                rows.append(sim.metrics())
            with (folder / 'metrics.csv').open('w', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
        np.savez_compressed(folder / 'state.npz', **arrays)
        (folder / 'settings.json').write_text(json.dumps(settings, indent=2) + '\n')
        return folder
