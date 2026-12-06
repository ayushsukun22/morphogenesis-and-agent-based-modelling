"""Run inside Kit via --exec to exercise real UI models and USD synchronization."""
import asyncio
import json
from pathlib import Path
import traceback

import omni.kit.app
import omni.usd


async def check():
    app = omni.kit.app.get_app()
    extension = None
    result = {}
    try:
        for _ in range(5):
            await app.next_update_async()
        from embryo_twin.sim.extension import EmbryoTwinExtension
        extension = EmbryoTwinExtension()
        extension.on_startup('live_experiment_smoke')
        assert extension.runner.config.setup == 'original'
        assert len(extension.simulation.cells) == 2
        extension.setup_combo.model.get_item_value_model().set_value(1)
        extension.selective_model.set_value(True)
        assert extension.runner.config.setup == 'original', 'Pending controls changed active model'
        extension._apply_experiment()
        assert extension.runner.config.condition == 'selective'
        assert len(extension.simulation.cells) == 64
        extension.runner.advance(.1, 1)
        extension._sync_usd()
        extension._refresh_labels()
        assert extension.stage.GetPrimAtPath('/World/Embryo/Cell_000064').IsValid()
        extension._reset()
        assert extension.simulation.time == 0
        assert extension.runner.config.condition == 'selective'
        extension.match_model.set_value(True)
        extension._apply_experiment()
        assert extension.runner.config.condition == 'selective_compensated'
        extension.selective_model.set_value(False)
        extension._apply_experiment()
        assert extension.runner.config.condition == 'uniform_reduced'
        extension.match_model.set_value(False)
        extension._apply_experiment()
        assert extension.runner.config.condition == 'equal'
        extension._save_results()
        assert extension.export_label.text.startswith('Saved:'), extension.export_label.text
        for index, setup in [(2, 'mechanics'), (3, 'sprouting'), (4, 'force'), (5, 'signaling')]:
            extension.setup_combo.model.get_item_value_model().set_value(index)
            await app.next_update_async()
            extension._apply_experiment()
            assert extension.runner.config.setup == setup
            assert len(extension.simulation.cells) == 36
            assert extension.simulation.time == 0
            if setup == 'force':
                assert extension.runner.config.prepattern, 'Force preset did not prepattern'
                assert extension.force_frame.visible
            extension.runner.advance(.1, 1.)
            extension._sync_usd()
            extension._refresh_labels()
            assert extension.stage.GetPrimAtPath('/World/Embryo/Cell_000036').IsValid()
            if extension.simulation.material:
                assert extension.stage.GetPrimAtPath('/World/Connections/Intact').IsValid()
                extension.connections_model.set_value(False)
                assert not extension.stage.GetPrimAtPath('/World/Connections').IsValid()
                extension.connections_model.set_value(True)
                assert extension.stage.GetPrimAtPath('/World/Connections/Intact').IsValid()
            extension._save_results()
            assert extension.export_label.text.startswith('Saved:')
            extension._reset()
            assert extension.simulation.time == 0
            assert extension.runner.config.setup == setup
        extension.setup_combo.model.get_item_value_model().set_value(4)
        extension.force_model.set_value(-1.)
        old_runner = extension.runner
        extension._apply_experiment()
        assert extension.runner is old_runner, 'Invalid configuration replaced the active run'
        extension.force_model.set_value(7.5)
        extension.active_model.set_value(False)
        extension.setup_combo.model.get_item_value_model().set_value(2)
        extension._apply_experiment()
        assert extension.runner.config.active_motion, 'Hidden movement switch affected mechanical load test'
        extension.force_model.set_value(-1.)
        extension._restore_original()
        assert extension.runner.config.setup == 'original'
        assert extension.runner.config.seed == 42
        assert len(extension.simulation.cells) == 2
        assert not extension.stage.GetPrimAtPath('/World/Embryo/Cell_000064').IsValid()
        assert not extension.stage.GetPrimAtPath('/World/Connections').IsValid()
        result = dict(passed=True, checks=['default original', 'pending settings isolated',
                      'four adhesion controls', '64 USD cells', 'reset active setup',
                      'exports for all setups', 'all six setup controls', 'junction overlays and display switch',
                      'force prepattern default', 'invalid settings preserve run', 'hidden controls isolated',
                      'restore original and clear assay geometry'])
    except Exception:
        result = dict(passed=False, error=traceback.format_exc())
    finally:
        if extension is not None:
            extension.on_shutdown()
        root = Path(__file__).resolve().parents[1]
        target = root / 'output/experiment_runs/kit_smoke.json'
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(result, indent=2))
        print('[LIVE EXPERIMENT SMOKE]', result, flush=True)
        # Close the transient stage before requesting shutdown, otherwise Kit
        # cancels the first quit request while the file window closes it.
        await omni.usd.get_context().close_stage_async()
        app.post_quit(0 if result.get('passed') else 1)


asyncio.ensure_future(check())
