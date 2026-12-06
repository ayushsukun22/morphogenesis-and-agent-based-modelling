# Live experiments in the main application

Launch `embryo_twin.digital.kit` as usual. The Embryo Digital Twin panel now contains six live setups. The original growing model remains the startup default, including its GRN and existing frame-based stepping. All other setups run live simulations of the experimental protocols, not recorded animations.

## Common workflow

Select a setup, adjust its visible controls, and click **Apply and Reset**, then **START**. Changes are pending until applied. **STOP** pauses the run; **RESET** repeats the active setup and seed. **Restore Original** returns to the original two-cell model with seed 42. The panel scrolls on smaller displays.

Selecting force allocation enables prepatterning by default to match E019; selecting another setup disables it. Other controls retain their values, so check the switches before applying. The active configuration is identified below the buttons.

All diagnostic setups disable the original six-node GRN, growth and fields, as in their protocols. Experimental activity/inhibitor signaling is a separate circuit, not the original GRN's SNAIL or Notch. The original GRN remains in the original setup. These experiments do not inject their rules into the growing population automatically. New switch combinations are exploratory conditions, not previously established scientific results.

## Suggested tour

| Setup | Comparison | What to look for |
| --- | --- | --- |
| Adhesion E014 | Equal, uniformly weaker, selective | Sorting that is not reproduced by uniform weakening |
| Junction mechanics E017 | Original, short range, material junctions; single-cell pull | Collapse versus escape versus transmission of a localized pull |
| Static signaling E016 | Inhibition off/on; intact versus contracted network | Circuit and contact geometry affect pattern formation |
| Guidance and signaling E015/E018 | Guidance, inhibition and junctions off/on | How isolated mechanisms combine; detachment is a valid observation |
| Force allocation E019 | F=7.5 with follower weight 0, 0.25, 1 | More selective pulling can increase connected extent at matched total force |

Use the same seed across comparisons. Seeds 42, 43 and 44 have archived references. None of these comparisons establishes robust vessel branching.

## Adhesion comparison

Choose **Adhesion comparison (E014)**, choose a seed (42, 43 or 44 reproduce archived runs), set the switches, then click **Apply and Reset** and **START**.

| Pair-specific attraction | Match initial mean attraction | Condition |
| --- | --- | --- |
| Off | Off | Equal attraction |
| Off | On | Uniformly weaker attraction, matching the initial selective condition mean |
| On | Off | Selective attraction: same identity 1, different identity 0.2 |
| On | On | Selective attraction scaled up to match the initial equal-condition mean |

Matching uses the initial interacting pairs, not a normalization recomputed during movement. Changes to setup, seed and switches are pending until Apply and Reset. RESET repeats the active configuration. Restore Original returns to the original two-cell model with seed 42. The attraction switches only affect the adhesion setup; they do not alter attraction in the original growing model.

The assay has 64 radius-0.5 cells, balanced fixed identities, no GRN updates, growth, division, fields, polarity or active motion. Blue and orange show identities, not biological fate or regulatory activity. The original model retains its SNAIL color scale. The assay ends at model time 5. Its fixed timestep is 0.0015625; the speed slider changes scheduling, not step size. At high speeds the application may run slower than requested to retain the fixed integration steps.

Read unlike-contact fraction and RMS radius in the panel. Lower unlike-contact fraction indicates sorting; a larger RMS radius indicates population spread. Neither is evidence of branching. Try equal, uniformly weaker, and selective attraction with the same seed to see the key controlled comparison.

## Junction mechanics E017

36 cells in a sheet, with 12 fixed parent cells. Choose original repulsion/attraction, stronger repulsion, short-range attraction or material junctions. Choose no load, a force of 2.5 along +x on one front cell, or that same force on every mobile cell. The latter therefore imposes a much larger total load.

Material junctions join initial contacts, have spring strength 4 and break at distance 1.6 without re-forming. The timestep is 0.0025 and the horizon is 5. Fixed parent cells are red, mobile cells blue and the single pulled cell magenta. Green lines show intact springs; red lines show broken initial springs. Lines are display aids, not extra forces. The connection visibility checkbox changes the display only.

## Static signaling E016

All positions are fixed and the uniform cue is 0.7. Toggle local inhibition and the steeper circuit (Hill exponent 8, half-inhibition 0.2, versus the reference 4 and 0.3). With inhibition off the steepness switch has no effect. Choose an intact initial sheet or the contracted E015 neither-arm network. The latter is reconstructed from the same seed on Apply, without an archived-data dependency. The timestep is 0.025 and the horizon is 20. Colors show abstract activity, not the original GRN.

## Guidance and signaling E015 and E018

36-cell sheet with 12 fixed parent cells. Independently toggle guidance along the +x cue, local inhibitory signaling, material junctions and active traction. Prepatterning runs the signaling circuit for 20 model units on the initial fixed geometry before motion starts; this time is not included in the displayed motion time.

Junctions off reproduces E015 mechanics (repulsion 4, attraction cutoff 2.5). Junctions on reproduces E018 material mechanics (repulsion 40, initial springs, break distance 1.6). Turning active traction off leaves passive relaxation and signaling active. The outer step is 0.05 with 32 mechanical substeps, and the horizon is 12. For archived comparisons, keep active traction on and use the recorded guidance/inhibition and immediate/prepatterned conditions.

## Force allocation E019

Guidance is fixed to +x in this setup. Enable a fixed total budget F and set follower weight b. Weights are `b + (1-b) * activity**4`, normalized across all mobile cells to F. At b=0 pulling is activity weighted; b=0.25 supplies a follower floor; b=1 is uniform. Recorded budgets are 2.5, 7.5 and 15. Budget off restores the E018 per-cell traction rule rather than fixing total force.

Global normalization is a diagnostic device, not a local cell-autonomous biological mechanism. Default force settings reproduce E019: inhibition, prepatterning, junctions and active motion on. Turning these off is exploratory. Junctions off uses repulsion 40 and short-range attraction cutoff 1.2. The outer step is 0.05 with 32 mechanical substeps, and the horizon is 12.

## Measurements and Save Results

The panel separates contact attachment (distance <=1.2) from material attachment (paths through surviving springs). A spring path can remain even when adjacent cells no longer touch. Forward extent is not automatically branch length. Current overlap, broken-junction count, loaded-cell displacement or activity statistics help interpret the visible behavior.

Exports are created under `output/experiment_runs/<UTC timestamp>/` in this repository. A standalone installation falls back to `~/EmbryoTwin/output/experiment_runs/`. `settings.json` records active configuration, numerical protocol and code hashes. `state.npz` contains current positions, radii, IDs and SNAIL (plus fixed identity labels in E014). Sheet setups also export fixed parents, experimental activity/inhibitor, bonds, rest lengths, initial positions and last active forces.

`metrics.csv` records assay measurements every 0.5 model units (0.25 for E017), plus the current state if saving between samples. These are state exports, not full restart checkpoints or complete trajectories. SNAIL is inactive in these assays and should not be interpreted as a regulatory observation. Earlier research datasets and reports are preserved.

## Validation and scope

`python tools/test_live_experiments.py` checks baseline equivalence, all 12 archived E014 fine-step endpoints, speed independence and exports. `python tools/test_live_sheet_experiments.py` checks all 120 archived fine-resolution E015-E019 endpoints: 12 guidance, 18 static signaling, 36 loaded mechanics, 24 combined and 30 force-allocation/reference cases. Positions, signaling and junction states are compared exactly where applicable. Other checks cover fixed parents, display-cell synchronization, force budgets, custom switches and exports.

`tools/test_live_experiments_kit.py` tests the real Kit UI models, USD creation, pending settings, overlays, all setups, resets, exports, invalid inputs and restoration. These are implementation checks, not new biological experiments. No growth-model rule or original GRN equation has been changed.
