

print("[EmbryoTwin] extension.py imported")

import omni.ext
import omni.ui as ui
import omni.usd
import omni.kit.app

from pxr import UsdGeom
from pxr import Gf

from pathlib import Path
from .experiments import ExperimentConfig, ExperimentRunner


class EmbryoTwinExtension(omni.ext.IExt):

    def on_startup(self, ext_id):

        print(
            "[EmbryoTwin] Starting Embryo Digital Twin"
        )

        # ----------------------------------------
        # Simulation
        # ----------------------------------------

        self.runner = ExperimentRunner()
        self.simulation = self.runner.simulation

        self.running = False

        # Simulation speed:
        # biological hours per real second.
        self.simulation_speed = 1.0

        # ----------------------------------------
        # USD
        # ----------------------------------------

        self.usd_context = omni.usd.get_context()

        self.stage = None

        # ----------------------------------------
        # UI
        # ----------------------------------------

        self.window = ui.Window(
            "Embryo Digital Twin",
            width=440,
            height=850
        )

        self._build_ui()

        # ----------------------------------------
        # Kit update callback
        # ----------------------------------------

        update_stream = (
            omni.kit.app
            .get_app()
            .get_update_event_stream()
        )

        self._update_subscription = (
            update_stream.create_subscription_to_pop(
                self._on_update,
                name="Embryo Twin Update"
            )
        )

        # Create initial scene

        self._create_stage()

        self._sync_usd()
        self._refresh_labels()

    # =====================================================
    # UI
    # =====================================================

    SETUPS = ("original", "adhesion", "mechanics", "sprouting", "force", "signaling")
    MECHANICS = ("original", "stiffer", "short_range", "material_junctions")
    LOADS = ("none", "one_front_cell", "all_mobile")

    def _checkbox(self, label, default=False):
        model = ui.SimpleBoolModel(default)
        with ui.HStack(height=22):
            ui.CheckBox(model=model, width=24)
            ui.Label(label)
        return model

    def _build_ui(self):
        with self.window.frame:
            with ui.ScrollingFrame():
                with ui.VStack(spacing=6, height=0):
                    ui.Label("EMBRYO DIGITAL TWIN", height=30, style={"font_size": 20})
                    self.time_label = ui.Label("Model time: 0")
                    self.cell_label = ui.Label("Cells: 2")
                    self.status_label = ui.Label("Status: STOPPED")
                    with ui.HStack(height=30):
                        ui.Button("START", clicked_fn=self._start)
                        ui.Button("STOP", clicked_fn=self._stop)
                        ui.Button("RESET", clicked_fn=self._reset)
                    ui.Label("Playback speed (model time / real second)")
                    self.speed_model = ui.SimpleFloatModel(self.simulation_speed)
                    self.speed_slider = ui.FloatSlider(model=self.speed_model, min=.1, max=10., height=22)
                    self.speed_value = ui.Label(f"{self.simulation_speed:.1f}")
                    self.speed_model.add_value_changed_fn(self._speed_changed)
                    ui.Separator(height=6)
                    ui.Label("Experiments", style={"font_size": 18})
                    self.setup_combo = ui.ComboBox(0, "Original growing model", "Adhesion comparison (E014)",
                        "Junction mechanics (E017)", "Guidance and signaling (E015 / E018)",
                        "Force allocation (E019)", "Static signaling (E016)", height=24)
                    ui.Label("Seed (applied with Apply and Reset)")
                    self.seed_model = ui.SimpleIntModel(42)
                    ui.IntField(model=self.seed_model, min=0, height=22)

                    self.adhesion_frame = ui.CollapsableFrame("Adhesion controls", visible=False, height=0)
                    with self.adhesion_frame:
                        with ui.VStack(height=0):
                            self.selective_model = self._checkbox("Pair-specific attraction")
                            self.match_model = self._checkbox("Match initial mean attraction (control)")

                    self.mechanics_frame = ui.CollapsableFrame("Mechanical rule and imposed load", visible=False, height=0)
                    with self.mechanics_frame:
                        with ui.VStack(height=0, spacing=4):
                            self.mechanics_combo = ui.ComboBox(3, "Original attraction / repulsion",
                                "Stronger repulsion", "Short-range attraction", "Material junctions", height=24)
                            self.load_combo = ui.ComboBox(1, "No imposed load", "Pull one front cell",
                                "Pull all mobile cells", height=24)
                            ui.Label("Loaded cells receive force 2.5 along +x.", word_wrap=True, height=28)

                    self.guidance_frame = ui.CollapsableFrame("Guidance", visible=False, height=0)
                    with self.guidance_frame:
                        with ui.VStack(height=0):
                            self.guidance_model = self._checkbox("Directional guidance (+x cue)", True)

                    self.signaling_frame = ui.CollapsableFrame("Experimental signaling", visible=False, height=0)
                    with self.signaling_frame:
                        with ui.VStack(height=0):
                            self.inhibition_model = self._checkbox("Local inhibitory signaling", True)
                            ui.Label("Abstract activity and inhibitor; separate from the original GRN.", word_wrap=True, height=34)

                    self.movement_frame = ui.CollapsableFrame("Tissue motion", visible=False, height=0)
                    with self.movement_frame:
                        with ui.VStack(height=0):
                            self.junction_model = self._checkbox("Material junctions", True)
                            self.prepattern_model = self._checkbox("Prepattern signaling for 20 model units")
                            self.active_model = self._checkbox("Active traction", True)

                    self.force_frame = ui.CollapsableFrame("Matched force allocation", visible=False, height=0)
                    with self.force_frame:
                        with ui.VStack(height=0, spacing=4):
                            self.budget_model = self._checkbox("Use fixed total force budget", True)
                            ui.Label("Total budget F (tested: 2.5, 7.5, 15)")
                            self.force_model = ui.SimpleFloatModel(7.5)
                            ui.FloatField(model=self.force_model, min=0, max=100, height=22)
                            ui.Label("Follower weight b (0 selective, 0.25 mixed, 1 uniform)", word_wrap=True, height=28)
                            self.follower_model = ui.SimpleFloatModel(0.)
                            ui.FloatField(model=self.follower_model, min=0, max=1, height=22)
                            ui.Label("Budget off uses per-cell traction. Force direction is +x. Global normalization is a diagnostic control.", word_wrap=True, height=44)

                    self.static_frame = ui.CollapsableFrame("Fixed network", visible=False, height=0)
                    with self.static_frame:
                        with ui.VStack(height=0):
                            self.steeper_model = self._checkbox("Steeper inhibitory circuit")
                            self.contracted_model = self._checkbox("Use contracted E015 network")
                            ui.Label("Positions fixed; uniform cue 0.7. Contracted input is reconstructed on Apply.", word_wrap=True, height=34)

                    ui.Label("Controls take effect only with Apply and Reset. Other combinations are exploratory.", word_wrap=True, height=34)
                    with ui.HStack(height=30):
                        ui.Button("Apply and Reset", clicked_fn=self._apply_experiment)
                        ui.Button("Restore Original", clicked_fn=self._restore_original)
                    ui.Button("Save Results", clicked_fn=self._save_results, height=26)
                    self.connections_model = self._checkbox("Show intact / broken junctions (green / red)", True)
                    self.connections_model.add_value_changed_fn(lambda _: self._sync_usd())
                    self.experiment_label = ui.Label("", word_wrap=True, height=74)
                    self.measurement_label = ui.Label("", word_wrap=True, height=100)
                    self.export_label = ui.Label("", word_wrap=True, height=44)
                    self.growth_label = ui.Label("")
                    self.division_label = ui.Label("")
        self.setup_combo.model.add_item_changed_fn(self._setup_changed)

    def _setup_changed(self, *_):
        setup = self.SETUPS[self.setup_combo.model.get_item_value_model().as_int]
        self.adhesion_frame.visible = setup == "adhesion"
        self.mechanics_frame.visible = setup == "mechanics"
        self.guidance_frame.visible = setup == "sprouting"
        self.signaling_frame.visible = setup in ("sprouting", "force", "signaling")
        self.movement_frame.visible = setup in ("sprouting", "force")
        self.force_frame.visible = setup == "force"
        self.static_frame.visible = setup == "signaling"
        self.prepattern_model.set_value(setup == "force")
        self.status_label.text = "Status: settings pending - Apply and Reset"

    def _start(self):

        if getattr(self.simulation, "complete", False):
            self.status_label.text = "Status: COMPLETE - RESET to repeat"
            return

        if len(self.simulation.cells) >= self.simulation.MAX_CELLS:
            self._stop_at_cell_limit()
            return

        self.running = True

        self.status_label.text = (
            "Status: RUNNING"
        )

        print("[EmbryoTwin] Simulation started")

    def _stop_at_cell_limit(self):

        self.running = False
        self.simulation.log_metrics(" FINAL")

        self.status_label.text = (
            "Status: MAX CELLS REACHED"
        )

        print("[EmbryoTwin] Maximum cell count reached; simulation stopped")

    def _stop(self):

        self.running = False

        self.status_label.text = (
            "Status: STOPPED"
        )

        print("[EmbryoTwin] Simulation stopped")

    def _reset(self):

        self.running = False

        # Reconstruct the active setup; pending controls do not affect Reset.
        self.runner = ExperimentRunner(self.runner.config)
        self.simulation = self.runner.simulation

        self._create_stage()

        self._sync_usd()
        self._refresh_labels()

        self.status_label.text = (
            "Status: RESET"
        )

        print("[EmbryoTwin] Simulation reset")

    def _apply_experiment(self):
        try:
            setup = self.SETUPS[self.setup_combo.model.get_item_value_model().as_int]
            config = ExperimentConfig(
                setup=setup,
                seed=self.seed_model.as_int,
                selective=self.selective_model.as_bool if setup == "adhesion" else False,
                match_attraction=self.match_model.as_bool if setup == "adhesion" else False,
                mechanics=self.MECHANICS[self.mechanics_combo.model.get_item_value_model().as_int],
                load=self.LOADS[self.load_combo.model.get_item_value_model().as_int],
                junctions=self.junction_model.as_bool,
                guidance=self.guidance_model.as_bool if setup == "sprouting" else True,
                inhibition=self.inhibition_model.as_bool,
                prepattern=self.prepattern_model.as_bool if setup in ("sprouting", "force") else False,
                active_motion=self.active_model.as_bool if setup in ("sprouting", "force") else True,
                matched_budget=self.budget_model.as_bool,
                force_budget=self.force_model.as_float if setup == "force" else 7.5,
                follower_fraction=self.follower_model.as_float if setup == "force" else 0.,
                steeper=self.steeper_model.as_bool if setup == "signaling" else False,
                contracted=self.contracted_model.as_bool if setup == "signaling" else False,
            )
            runner = ExperimentRunner(config)
        except (ValueError, OverflowError) as error:
            self.status_label.text = f"Settings error: {error}"
            return
        self.running = False
        self.runner = runner
        self.simulation = runner.simulation
        self._create_stage()
        self._sync_usd()
        self._refresh_labels()
        self.status_label.text = "Status: READY - press START"
        self.export_label.text = ""

    def _restore_original(self):
        self.setup_combo.model.get_item_value_model().set_value(0)
        self.seed_model.set_value(42)
        self.selective_model.set_value(False)
        self.match_model.set_value(False)
        self.force_model.set_value(7.5)
        self.follower_model.set_value(0.)
        self._apply_experiment()

    def _save_results(self):
        try:
            # Resolve from extension source in either source/ or _build/.../exts/.
            project = next((p for p in Path(__file__).resolve().parents
                            if (p / "repo.bat").exists()), Path.home() / "EmbryoTwin")
            folder = self.runner.save(project / "output" / "experiment_runs")
            self.export_label.text = f"Saved: {folder}"
            print(f"[EmbryoTwin] Results saved: {folder}")
        except OSError as error:
            self.export_label.text = f"Save failed: {error}"

    def _refresh_labels(self):
        config = self.runner.config
        assay = config.setup != "original"
        self.time_label.text = f"Model time: {self.simulation.time:.3f}" + (f" / {self.simulation.horizon:g}" if assay else " h")
        self.cell_label.text = f"Cells: {len(self.simulation.alive_cells())}"
        self.growth_label.text = f"Growth rate: {self.simulation.growth_rate:.3f}"
        self.division_label.text = "Division: off" if assay else f"Division radius: {self.simulation.division_radius:.3f}"
        self.experiment_label.text = (
            f"Active: {self.runner.config.condition}; seed {self.runner.config.seed}\n"
            + (f"Fixed dt {self.simulation.fixed_dt:g}; original GRN, growth, fields off" if assay else "Original GRN, growth and frame stepping")
        )
        if config.setup == "adhesion":
            m = self.simulation.metrics()
            self.measurement_label.text = (
                f"Unlike contacts: {m['unlike_contact_fraction']:.3f}; RMS radius: {m['rms_radius']:.3f}\n"
                "Blue/orange: fixed abstract identities (not GRN fates)"
            )
        elif assay:
            m = self.simulation.metrics()
            material = "n/a" if m['material_attachment'] is None else f"{m['material_attachment']:.2f}"
            self.measurement_label.text = (
                f"Attached: contact {m['geometric_attachment']:.2f}; junction paths {material}\n"
                f"Broken junctions: {m['broken_junctions']}; overlap: {m['max_overlap']:.3f}\n"
                + (f"Connected extent: {m['material_extent']:.3f}; total force: {m['last_total_force']:.2f}\n"
                   if config.setup == 'force' and m['material_extent'] is not None
                   else f"Contact-connected extent: {m['geometric_extent']:.3f}\n")
                + (f"Activity std: {m['activity_std']:.3f}; high cells: {m['high_activity_cells']}\n"
                   if config.setup != 'mechanics' else f"Pulled cell displacement: {m['loaded_cell_displacement']:.3f}\n")
                + ("Red: fixed parent; magenta: pulled cell. " if config.setup == 'mechanics'
                   else "Red: fixed parent; blue/yellow: activity. ")
                + "Extension is not proof of branching."
            )
        else:
            self.measurement_label.text = "Colors: blue to red = SNAIL"

    def _speed_changed(self, model):

        self.simulation_speed = (
            model.as_float
        )

        self.speed_value.text = (
            f"{self.simulation_speed:.1f}"
        )

    # =====================================================
    # UPDATE LOOP
    # =====================================================

    def _on_update(self, event):

        if not self.running:

            return

        self.runner.advance(event.payload["dt"], self.simulation_speed)

        self._sync_usd()

        self._refresh_labels()
        if getattr(self.simulation, "complete", False):
            self.running = False
            self.status_label.text = f"Status: COMPLETE (model time {self.simulation.horizon:g})"

        if len(self.simulation.cells) >= self.simulation.MAX_CELLS:
            self._stop_at_cell_limit()

    # =====================================================
    # USD
    # =====================================================

    def _create_stage(self):

        self.usd_context.new_stage()

        self.stage = (
            self.usd_context.get_stage()
        )

        # Root

        UsdGeom.Xform.Define(
            self.stage,
            "/World"
        )

        UsdGeom.Xform.Define(
            self.stage,
            "/World/Embryo"
        )

        # Camera-friendly ground/reference

        self.stage.SetDefaultPrim(
            self.stage.GetPrimAtPath(
                "/World"
            )
        )

    def _sync_usd(self):

        if self.stage is None:

            return

        embryo_path = "/World/Embryo"

        # Existing cell paths

        existing_paths = set()

        embryo_prim = self.stage.GetPrimAtPath(
            embryo_path
        )

        if embryo_prim:

            for child in embryo_prim.GetChildren():

                existing_paths.add(
                    str(child.GetPath())
                )

        active_paths = set()

        # ----------------------------------------
        # Create/update cells
        # ----------------------------------------

        for cell in self.simulation.alive_cells():

            path = (
                f"{embryo_path}/"
                f"Cell_{cell.cell_id:06d}"
            )

            active_paths.add(path)

            sphere = UsdGeom.Sphere.Define(
                self.stage,
                path
            )

            sphere.GetRadiusAttr().Set(
                float(cell.radius)
            )

            # --------------------------------
            # Cell color from the GRN:
            # blue = SNAIL low (calm cell)
            # red  = SNAIL high (tip candidate)
            # --------------------------------

            tip = min(float(cell.grn.snail), 1.0)

            color = Gf.Vec3f(
                0.1 + 0.9 * tip,
                0.3,
                1.0 - 0.9 * tip,
            )
            if self.runner.config.setup == "adhesion":
                identity = self.simulation.labels[cell.cell_id - 1]
                color = Gf.Vec3f(.15, .55, 1.) if identity == 0 else Gf.Vec3f(1., .45, .1)
            elif self.runner.config.setup != "original":
                index = cell.cell_id - 1
                activity = float(self.simulation.activity[index])
                color = Gf.Vec3f(.1 + .85*activity, .3 + .6*activity, 1. - .9*activity)
                if self.simulation.fixed[index]:
                    color = Gf.Vec3f(.85, .12, .12)
                elif self.runner.config.setup == "mechanics":
                    color = Gf.Vec3f(.15, .55, 1.)
                    if self.runner.config.load == "one_front_cell" and index == self.simulation.leader:
                        color = Gf.Vec3f(1., .1, .9)

            sphere.GetDisplayColorAttr().Set(
                [color]
            )

            # --------------------------------
            # Position
            # --------------------------------

            xformable = UsdGeom.Xformable(
                sphere.GetPrim()
            )

            translate_op = None

            for op in xformable.GetOrderedXformOps():

                if op.GetOpType() == UsdGeom.XformOp.TypeTranslate:

                    translate_op = op
                    break

            if translate_op is None:

                translate_op = xformable.AddTranslateOp()

            translate_op.Set(
                Gf.Vec3d(
                    float(cell.position[0]),
                    float(cell.position[1]),
                    float(cell.position[2])
                )
            )

            prim = sphere.GetPrim()

            # --------------------------------
            # Biological metadata
            # --------------------------------

            custom_data = {
                "cell_id": int(cell.cell_id),

                "parent_id": (
                    int(cell.parent_id)
                    if cell.parent_id is not None
                    else -1
                ),

                "generation": int(cell.generation),

                "age_hours": float(cell.age),

                "oxygen": float(cell.oxygen),

                "morphogen_A": float(cell.morphogen_a),

                "cell_cycle": str(cell.cell_cycle),

                "fate": str(cell.fate),

                "lineage_id": str(cell.lineage_id),

                "snail": float(cell.grn.snail),

                "sox2": float(cell.grn.sox2),
            }

            prim.SetCustomData(custom_data)
            if self.runner.config.setup not in ("original", "adhesion"):
                prim.SetCustomDataByKey("fixed_parent", bool(self.simulation.fixed[cell.cell_id-1]))
                prim.SetCustomDataByKey("experimental_activity", float(self.simulation.activity[cell.cell_id-1]))
                prim.SetCustomDataByKey("experimental_inhibitor", float(self.simulation.inhibitor[cell.cell_id-1]))

        # ----------------------------------------
        # Remove cells that divided
        # ----------------------------------------

        for path in existing_paths - active_paths:

            prim = self.stage.GetPrimAtPath(
                path
            )

            if prim.IsValid():

                self.stage.RemovePrim(
                    path
                )

        self._sync_connections()

    def _sync_connections(self):
        sim = self.simulation
        root = "/World/Connections"
        if not getattr(sim, "material", False) or not self.connections_model.as_bool:
            if self.stage.GetPrimAtPath(root).IsValid():
                self.stage.RemovePrim(root)
            return
        import numpy as np
        UsdGeom.Xform.Define(self.stage, root)
        initial = (sim.rest > 1e-8) & (sim.rest <= 1.2)
        for name, edges, color in [("Intact", sim.bonds, (.15, .9, .25)),
                                   ("Broken", initial & ~sim.bonds, (1., .15, .1))]:
            pairs = np.argwhere(np.triu(edges, 1))
            curves = UsdGeom.BasisCurves.Define(self.stage, root + "/" + name)
            curves.CreateTypeAttr("linear")
            curves.CreateWrapAttr("nonperiodic")
            curves.CreateCurveVertexCountsAttr([2]*len(pairs))
            points = [Gf.Vec3f(*map(float, sim.positions[i])) for pair in pairs for i in pair]
            curves.CreatePointsAttr(points)
            curves.CreateWidthsAttr([.025])
            curves.SetWidthsInterpolation("constant")
            curves.GetDisplayColorAttr().Set([Gf.Vec3f(*color)])

    # =====================================================
    # SHUTDOWN
    # =====================================================

    def on_shutdown(self):

        print(
            "[EmbryoTwin] Shutting down"
        )

        self._update_subscription = None

        if self.window:

            self.window.destroy()

            self.window = None
