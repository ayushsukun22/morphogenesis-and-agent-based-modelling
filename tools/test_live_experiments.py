"""Check integrated assay against archived E014 and preserve original behavior."""
import importlib
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from branching_baseline import load_simulation

OriginalSimulation = load_simulation()
live = importlib.import_module('_branching_model.experiments')
ROOT = Path(__file__).resolve().parents[1]


class LiveExperimentTests(unittest.TestCase):
    def test_original_default_and_restore_match_unmodified_model(self):
        direct = OriginalSimulation()
        runner = live.ExperimentRunner()
        for dt in [.02, .05, .01, .1]:
            direct.update(dt)
            runner.advance(dt, 1.)
        for a, b in zip(direct.alive_cells(), runner.simulation.alive_cells()):
            np.testing.assert_array_equal(a.position, b.position)
            self.assertEqual(a.grn.snail, b.grn.snail)
        restored = live.ExperimentRunner()
        fresh = OriginalSimulation()
        for a, b in zip(restored.simulation.alive_cells(), fresh.alive_cells()):
            np.testing.assert_array_equal(a.position, b.position)

    def test_all_twelve_archived_endpoints_match_exactly(self):
        folder = ROOT / 'research/experiments/2026-11-07-pair-specific-adhesion'
        for seed in [42, 43, 44]:
            for selective in [False, True]:
                for match in [False, True]:
                    config = live.ExperimentConfig('adhesion', seed, selective, match)
                    sim = live.AdhesionSimulation(config)
                    start = sim.positions.copy()
                    while not sim.complete:
                        sim.update(sim.fixed_dt)
                    saved = np.load(folder / f'final_seed{seed}_dt0.0015625_{config.condition}.npz')
                    np.testing.assert_array_equal(sim.positions, saved['positions'])
                    np.testing.assert_array_equal(sim.labels, saved['labels'])
                    saved.close()
                    self.assertEqual(len(sim.history), 11)
                    self.assertTrue(np.any(sim.positions != start))
                    for i, cell in enumerate(sim.alive_cells()):
                        np.testing.assert_array_equal(cell.position, sim.positions[i])
                    self.assertEqual(len(sim.cells), 64)

    def test_speed_changes_do_not_change_assay_trajectory(self):
        config = live.ExperimentConfig('adhesion', 42, True)
        a = live.ExperimentRunner(config)
        b = live.ExperimentRunner(config)
        for _ in range(50):
            a.advance(.01, 1.)
        for _ in range(5):
            b.advance(.01, 10.)
        self.assertEqual(a.simulation.steps, 320)
        self.assertEqual(b.simulation.steps, 320)
        np.testing.assert_array_equal(a.simulation.positions, b.simulation.positions)

    def test_fixed_step_and_export(self):
        runner = live.ExperimentRunner(live.ExperimentConfig('adhesion', 43, True))
        with self.assertRaises(ValueError):
            runner.simulation.update(.1)
        runner.advance(.01, 1.)
        with tempfile.TemporaryDirectory() as tmp:
            folder = runner.save(tmp)
            settings = json.loads((folder / 'settings.json').read_text())
            self.assertEqual(settings['config']['seed'], 43)
            self.assertEqual(settings['fixed_dt'], .0015625)
            self.assertFalse(settings['grn'])
            saved = np.load(folder / 'state.npz')
            np.testing.assert_array_equal(saved['positions'], runner.simulation.positions)
            saved.close()
            self.assertTrue((folder / 'metrics.csv').is_file())
            self.assertNotEqual(folder, runner.save(tmp))


if __name__ == '__main__':
    unittest.main()
