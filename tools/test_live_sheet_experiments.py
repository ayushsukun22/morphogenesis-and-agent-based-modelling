"""Validate the live E015-E019 engines against archived fine-resolution states."""
import importlib
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from branching_baseline import load_simulation

load_simulation()
live = importlib.import_module('_branching_model.experiments')
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'research/experiments'


class SheetExperimentsTests(unittest.TestCase):
    def compare(self, config, file):
        sim = live.SheetSimulation(config)
        with np.load(file) as saved:
            initial = sim.positions.copy()
            while not sim.complete:
                sim.update(sim.fixed_dt)
            positions = saved['positions']
            expected = positions[-1] if positions.ndim == 3 else positions
            np.testing.assert_array_equal(sim.positions, expected)
            if 'dll4' in saved:
                np.testing.assert_array_equal(sim.activity, saved['dll4'][-1])
                np.testing.assert_array_equal(sim.inhibitor, saved['notch'][-1])
            if sim.material:
                key = 'bonds' if 'bonds' in saved else 'final_bonds'
                expected_bonds = saved[key][-1] if saved[key].ndim == 3 else saved[key]
                np.testing.assert_array_equal(sim.bonds, expected_bonds)
            if config.setup == 'signaling':
                np.testing.assert_array_equal(sim.positions, initial)
            else:
                np.testing.assert_array_equal(sim.positions[sim.fixed], initial[sim.fixed])
            for i, cell in enumerate(sim.alive_cells()):
                np.testing.assert_array_equal(cell.position, sim.positions[i])
        return sim

    def test_E017_all_36_fine_endpoints(self):
        for seed in [42, 43, 44]:
            for variant in ['original', 'stiffer', 'short_range', 'material_junctions']:
                for load in ['none', 'one_front_cell', 'all_mobile']:
                    with self.subTest(seed=seed, variant=variant, load=load):
                        self.compare(live.ExperimentConfig(setup='mechanics', seed=seed, mechanics=variant, load=load),
                            DATA / '2026-11-07-loaded-tissue-mechanics' / f'seed{seed}_dt0.0025_{variant}_{load}.npz')

    def test_E015_all_12_fine_endpoints(self):
        conditions = {'neither': (False, False), 'guidance': (True, False),
                      'competition': (False, True), 'both': (True, True)}
        for seed in [42, 43, 44]:
            for name, (guidance, inhibition) in conditions.items():
                with self.subTest(seed=seed, condition=name):
                    self.compare(live.ExperimentConfig(setup='sprouting', seed=seed, junctions=False,
                        guidance=guidance, inhibition=inhibition),
                        DATA / '2026-11-07-guidance-tip-competition' / f'seed{seed}_steps32_{name}.npz')

    def test_E018_all_24_fine_endpoints(self):
        conditions = {'neither': (False, False), 'guidance': (True, False),
                      'competition': (False, True), 'both': (True, True)}
        for seed in [42, 43, 44]:
            for prepattern in [False, True]:
                timing = 'prepatterned' if prepattern else 'immediate'
                for name, (guidance, inhibition) in conditions.items():
                    with self.subTest(seed=seed, timing=timing, condition=name):
                        self.compare(live.ExperimentConfig(setup='sprouting', seed=seed, junctions=True,
                            guidance=guidance, inhibition=inhibition, prepattern=prepattern),
                            DATA / '2026-11-08-junction-sprouting' / f'seed{seed}_{timing}_steps32_{name}.npz')

    def test_E019_all_30_fine_endpoints(self):
        for seed in [42, 43, 44]:
            for budget in [2.5, 7.5, 15.]:
                for follower in [0., .25, 1.]:
                    with self.subTest(seed=seed, budget=budget, follower=follower):
                        self.compare(live.ExperimentConfig(setup='force', seed=seed, prepattern=True,
                            force_budget=budget, follower_fraction=follower),
                            DATA / '2026-11-08-traction-budget' / f'seed{seed}_steps32_F{budget}_b{follower}.npz')
            self.compare(live.ExperimentConfig(setup='force', seed=seed, prepattern=True, matched_budget=False),
                DATA / '2026-11-08-traction-budget' / f'seed{seed}_steps32_E018_reference.npz')

    def test_E016_all_18_fine_endpoints(self):
        for seed in [42, 43, 44]:
            for contracted in [False, True]:
                topology = 'contracted_E015' if contracted else 'initial_sheet'
                for circuit in ['no_inhibition', 'E015', 'steeper']:
                    with self.subTest(seed=seed, topology=topology, circuit=circuit):
                        self.compare(live.ExperimentConfig(setup='signaling', seed=seed, contracted=contracted,
                            inhibition=circuit != 'no_inhibition', steeper=circuit == 'steeper'),
                            DATA / '2026-11-07-static-tip-selection' / f'seed{seed}_{topology}_{circuit}_dt0.025.npz')

    def test_custom_switches_and_exports(self):
        for setup in ['mechanics', 'sprouting', 'force', 'signaling']:
            config = live.ExperimentConfig(setup=setup, junctions=False, active_motion=False, inhibition=False)
            runner = live.ExperimentRunner(config)
            runner.advance(.05, 1.)
            sim = runner.simulation
            self.assertTrue(np.isfinite(sim.positions).all())
            np.testing.assert_array_equal(sim.last_active, np.zeros((36, 3)))
            if setup in ('force', 'sprouting', 'signaling'):
                self.assertFalse(sim.material)
            with tempfile.TemporaryDirectory() as tmp:
                folder = runner.save(tmp)
                settings = json.loads((folder / 'settings.json').read_text())
                self.assertEqual(settings['stepping'], 'fixed')
                self.assertEqual(len(settings['code_sha256']), 5)
                self.assertTrue((folder / 'metrics.csv').is_file())
                with np.load(folder / 'state.npz') as state:
                    for key in ['positions', 'fixed', 'activity', 'inhibitor', 'bonds', 'rest']:
                        self.assertIn(key, state)

    def test_force_budget_and_speed(self):
        for follower in [0., .25, 1.]:
            config = live.ExperimentConfig(setup='force', prepattern=True, follower_fraction=follower)
            a, b = live.ExperimentRunner(config), live.ExperimentRunner(config)
            for _ in range(50):
                a.advance(.01, 1.)
            for _ in range(5):
                b.advance(.01, 10.)
            self.assertEqual(a.simulation.steps, 10)
            np.testing.assert_array_equal(a.simulation.positions, b.simulation.positions)
            self.assertAlmostEqual(a.simulation.last_active[:, 0].sum(), 7.5)
        for kwargs in [dict(force_budget=float('nan')), dict(force_budget=-1), dict(follower_fraction=2)]:
            with self.assertRaises(ValueError):
                live.ExperimentConfig(**kwargs)


if __name__ == '__main__':
    unittest.main(verbosity=2)
