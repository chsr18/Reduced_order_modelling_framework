# ID2433 Simulink project

Start with **model_and_hysteresis_simulink** to work on the model. The **results** folder is not in the repository: run `replay_and_tests/run_five_records_nltha_ID2433.m` to regenerate the plots and comparisons.

## Active hybrid backbone (Stories 4-5 updated October 14)

`model_and_hysteresis_simulink/input_data/envelope_points_all_roof_drifts.csv` now
combines two extractions from `../intermidiate_fidelity_ID2433_lumped_plasticity`:

- Stories 1-3: the previous height-pattern rows, unchanged.
- Stories 4 and 5: the target-story cyclic envelopes of the storey-targeted
  runs `backbone_extraction_results/story4_modal_pattern_extended` (with an
  isolation pair) and `backbone_extraction_results/story5_modal_pattern`
  (ranges +/-312 mm and +/-234 mm), the same runs as Stories 4-5 of the
  `storey_targeted_patterns` set. Their load patterns are SRSS modal
  combinations of the OpenSees frame's own modes
  (`compute_frame_modal_patterns.py`). Until October 14 Stories 4-5 came from
  `results/backbone_story{4,5}_frame_modal_pattern` (Story 4 range
  -156/+195 mm; Story 5 identical to now). Every modal pattern in
  this project now comes from the frame model; the September 27 shear-model
  set and its runs were deleted on 2026-10-14.

`input_data/yield_points.csv` gives each story's yield displacement: the first
point on the full-resolution first-loading path where the force is 5% below
`kUnload*d`. `load_backbone_ID2433` reads the yield force from the backbone
itself and stops if the file's `kUnload` no longer matches the envelope.
Folders without `yield_points.csv` keep the earlier largest-slope-drop rule.
Regenerate both files with `python_scripts/build_hybrid_backbone_ID2433.py`;
`hybrid_backbone_manifest.json` records the sources and hashes. The previous
input is kept in `archive/input_data_before_hybrid_20260927/`.

### Selectable backbone sets

`model_and_hysteresis_simulink/input_data_sets/` holds three complete inputs, each with
its own `yield_points.csv` (same 5% rule) and `manifest.json`. Rebuild the height
sets with `python_scripts/build_input_data_sets_ID2433.py` and the storey-targeted
set with `python_scripts/build_storey_targeted_backbone_ID2433.py`.

| `backboneSet` | Backbone |
| --- | --- |
| `input_data` (default) | active input; this **is** the frame-modal hybrid set - Stories 1-3 height-pattern cyclic, Stories 4-5 from the storey-targeted frame-modal runs, identical to Stories 4-5 of `storey_targeted_patterns` (October 14). The duplicate copy under `input_data_sets` was removed on 2026-10-07 (see `archive/removed_20261007/`) |
| `height_cyclic_story5_pushover_extension` | height-pattern cyclic; Story 5 extended to +/-120 mm by the roof-load pushover (September 19) |
| `height_cyclic_only` | height-pattern cyclic only (input before September 27); Story 5 ends at -31.4/+26.9 mm, so El Centro stops near 2.2 s |
| `storey_targeted_patterns` | every story from a cyclic run under its own frame-model SRSS modal pattern, all five on the same 8 % story-drift protocol with one script (`backbone_extraction_main.py`; Story 2 stops at 5 % and Story 5 at 6 % where the analysis stops converging): Stories 1-4 with an isolation pair so the target story sets its own strength, Story 5 without one since its shear is the roof force (rebuilt October 14); built by `python_scripts/build_storey_targeted_backbone_ID2433.py` |

```matlab
backboneSet = 'height_cyclic_story5_pushover_extension';
workspace_ID2433
% or, for the full El Centro run and plots:
run_workspace_extended_nltha_ID2433([], 'height_cyclic_story5_pushover_extension')
```

`workspace_ID2433` loads `input_data` unless `backboneSet` is set.
`run_workspace_extended_nltha_ID2433` writes to `results/simulink/<record>_scale_<s>/rom_hybrid`
for `input_data` and to `results/simulink/<record>_scale_<s>/rom_<set>` otherwise
(see **Results: what to open**). The September 27
hybrid run was deleted in the 2026-10-08 cleanup.

### Seeing the Simulink results

The active `simulink_ID2433.slx` model logs its 20 response channels to the
MATLAB workspace as `out.response` when you click **Run**. From the project
root, open the plots from that completed run and save a CSV and summary with:

```matlab
addpath('replay_and_tests')
show_latest_simulink_results_ID2433
```

The figures appear in MATLAB, and files are saved under
`results/simulink/latest_simulink_run/`. The workspace runner
`run_workspace_extended_nltha_ID2433` also opens its plots during interactive
MATLAB runs and saves them in the selected result folder. The active input's
plots are in `results/simulink/<record>_scale_1/rom_hybrid/` for the five
project records (see **Results: what to open**).

## Legacy El Centro model (September 19, removed)

The separate full-record model `simulink_ID2433_ElCentro_full.slx` embedded the
September 19 inputs and a supplemental Story 5 backbone extension. Its MATLAB
runners were deleted on 2026-10-08, and the model itself and its summariser
`summarize_full_elcentro_ID2433.py` were removed on 2026-10-27 (both are still
in git history). El Centro now runs through the active `simulink_ID2433.slx`.
The extension transferred measured incremental stiffness from independent
roof-load pushovers and anchors it to the old endpoints. This is an explicit
modeling assumption, not independently validated continuation of the original
cyclic calibration. Its result folder `results/simulink/nltha_completion_20260919/` was
deleted on 2026-10-08 apart from the 32 KB `anchored_probe/` input; it held the
full response, numerical checks, sensitivity runs, reference comparison and
accepted additional extraction data beyond 4% from separate monotonic runs.

## Dynamic NLTHA restoring-force subsystem

`model_and_hysteresis_simulink/story_restoring_forces_library_ID2433.slx` is a
separate, copyable library block for the five-story dynamic model. It does
not need to modify the earlier quasi-static comparison outputs. The saved
`simulink_ID2433.slx` is now the manually assembled dynamic Fig. 9 model with
this block installed. The library block accepts `delta = Ts*x` as five
interstory displacements in mm and returns the five total story restoring
forces in kN. Its output is connected through the existing `Ts'` gain. The dynamic
equilibrium uses `-Cs*xd - Ts'*Fstory`; do not add `Ks*x` in parallel.

The Level-2 MATLAB S-function evaluates every continuous-solver trial from
the last committed five-story history. Its `Update` callback alone writes the
Simulink-managed DWork state at accepted major steps. A Unit Delay is not the
commit mechanism. Run `workspace_ID2433` before compiling the model so that
`backbone` and `hysteresisInitialStates` exist, and reset those initial states
for each independent ground-motion record.

The workspace prints the intentional validation discrepancy: the reference
`Kl` stiffness gives 3.421 rad/s, whereas the actual backbone initial tangents
give approximately 3.342 rad/s. `Ks` remains the reference stiffness used to
form Rayleigh damping; this diagnostic does not change the hysteresis law.

The corrected scale-1 El Centro input starts at zero, placing the original
first sample at 0.02 s, exactly as in the intermediate-fidelity run. See
`results/simulink/archive/old_hybrid_backbone_before_20261014/nltha_matched_rightmost/README.md` and its plots for the comparison
using the rightmost node line, gravity-relative displacements, and identical
input samples. The full intermediate-fidelity record completes, but the ROM
still stops at 2.2175037672966358 s when Story 5 leaves its calibrated
range. The earlier unaligned result was deleted in the 2026-10-08 cleanup.

## Single-cycle cyclic loading (removed)

The quasi-static, roof-displacement-controlled cyclic model is **no longer part
of this project**. Its four source files (`cyclic_protocol_ID2433.m`,
`cyclic_roof_step_ID2433.m`, `cyclic_roof_sfun_ID2433.m`,
`build_cyclic_model_ID2433.m`) were removed before 2026-10-07, and the runners
that called them, together with all cyclic result folders
(`single_cycle_comparison/`, `cyclic_retest_20260917/`,
`cyclic_solver_update_20260917/`), were deleted permanently on 2026-10-08.
Nothing of the cyclic workflow remains in `archive/`.

The saved `model_and_hysteresis_simulink/simulink_ID2433.slx` is, and always was, the
dynamic model; the cyclic builder wrote a separate `simulink_ID2433_cyclic.slx`
and never modified it. The backbone and hysteresis law are unchanged by this
removal.

## Folder guide

| Folder | What belongs here |
| --- | --- |
| `model_and_hysteresis_simulink/` | Simulink model and the MATLAB functions defining its parameters, backbone and hysteresis |
| `model_and_hysteresis_simulink/input_data/` | Active backbone CSVs, hybrid manifest, interval stiffness table and the El Centro record |
| `replay_and_tests/` | MATLAB replay runners, harness builders, regression tests and the inspection helper |
| `python_scripts/` | Backbone extraction, envelope preparation and motion diagnostics |
| `results/` | Existing analysis outputs, replay data, metrics and plots; each run keeps its own folder |
| `docs/` | Detailed hysteresis explanation and source records |
| `archive/` | Old inputs, dated backups, execution logs and originals from the folder reorganization |

## MATLAB: where to start

Set MATLAB's Current Folder to this project folder, then run:

```matlab
cd('model_and_hysteresis_simulink')
addpath(pwd,fullfile(fileparts(pwd),'replay_and_tests'))
workspace_ID2433
open_system('simulink_ID2433')
```

Alternatively, open `model_and_hysteresis_simulink/workspace_ID2433.m` and click Run. It sets the model-function path and finds the active input folder automatically.

### One command for the response plots and the reference comparison

`replay_and_tests/run_nltha_my_run_ID2433.m` loads the variables, runs the full
record and writes the response plots **and** the overlay against the
intermediate-fidelity run into a single results folder:

```matlab
addpath('replay_and_tests','model_and_hysteresis_simulink')
run_nltha_my_run_ID2433
```

```
results/simulink/elCentro_scale_1/rom_hybrid/
  response.csv                            20 logged channels
  summary.json                            peaks and run metadata
  displacement_histories.png              x vs t, five stories + roof
  hysteresis_loops.png
  absolute_floor_accelerations.png
  peak_response_summary.png
  comparison/
    full_response_overlay.png             Simulink vs intermediate fidelity
    history_difference.png
    peak_displacement_comparison.png
    comparison_metrics.csv                per-story r, peak %, RMS
    summary.json
```

If you pressed Run on `simulink_ID2433` yourself, reuse that result instead of
simulating again:

```matlab
run_nltha_my_run_ID2433('Source','base')
```

Other options: `'Out'` (folder under `results/`, `/`-separated; default
`simulink/<record>_scale_<s>/rom_hybrid` or `.../rom_<set>`), `'BackboneSet'`
(as in `workspace_ID2433`), `'Record'` and `'Scale'` (see below),
`'Reference'` (results folder of the matched reference run), `'Compare'`
(`false` skips the Python step) and `'Python'` (interpreter, default `python`).
The comparison step shells out to
`python_scripts/compare_workspace_nltha_to_intermediate_ID2433.py` and needs the
matched reference run, by default `results/simulink/<record>_scale_<s>/reference_opensees/`;
if that folder or Python is missing the function warns and still leaves the
complete response plots.

### Any record, any scale

Both models read the record file you name, so nothing is tied to El Centro.
Records are PEER `.AT2` files in g (NGA-West2 downloads work as they are). Run
the reference first, then the ROM with the **same file and scale**:

```bash
python python_scripts/run_matched_reference_ID2433.py --record D:/.../RSN953_NORTHR_MUL009.AT2 --scale 2.5
```

```matlab
run_nltha_my_run_ID2433('Record', 'D:\...\RSN953_NORTHR_MUL009.AT2', 'Scale', 2.5)
```

Both go into the same earthquake folder, `results/simulink/<record>_scale_<s>/`
(`.` in the scale becomes `p`): the reference to `reference_opensees/`, the
ROM run to `rom_hybrid/`, which is where `run_nltha_my_run_ID2433` looks for the
reference unless you pass `'Reference'`. Both runs write the record's SHA-256 and the scale factor
into their summaries, and the comparison stops if they differ.

For the Run button, `excitation_ID2433` is fixed to El Centro N-S at scale 1.
To run another record, set the record before the excitation script; both
variables stay set until you clear them:

```matlab
groundMotionFile = fullfile(pwd, 'model_and_hysteresis_simulink', 'ground_motions', 'RSN953_NORTHR_MUL009.AT2');
groundMotionScale = 2.5;
workspace_ID2433
excitation_ID2433
```

Or uncomment one of the record lines at the top of `excitation_ID2433.m`
(the other four records in `ground_motions/`, with paths relative to the
script) and comment it again to return to El Centro.

For batch runs (IDA), `run_workspace_extended_nltha_ID2433('', '', 'Record',
file, 'Scale', s, 'Plots', false)` writes only `response.csv`, `response.mat`
and `summary.json`; `run_matched_reference_ID2433.py --no-plots` does the same
for the reference.

### What a fresh clone can and cannot run

`.gitignore` is a whitelist: it tracks the model, its source and its inputs, but
no `results/` output. From a clean clone the response plots work immediately -
the model and `input_data/` are all they need. The **comparison** needs the
reference run, which is not in the repository:

```
results/simulink/elCentro_scale_1/reference_opensees/interstorey_displacement_from_gravity.csv
```

Regenerate it with `python_scripts/run_matched_reference_ID2433.py`.
That script imports the **neighbouring intermediate-fidelity project** at
`../intermidiate_fidelity_ID2433_lumped_plasticity`, which is a separate repository - without it
the reference cannot be produced. Until then, `run_nltha_my_run_ID2433` warns
and still writes the complete response plots:

```matlab
run_nltha_my_run_ID2433('Compare', false)   % skip the step explicitly
```

The two underlying steps remain usable on their own:
`run_workspace_extended_nltha_ID2433` (or `show_latest_simulink_results_ID2433`
for a Run-button result) produces the response folder, and the Python script
compares any such folder against the reference.

These nine files are the runtime chain of the active model. `workspace_ID2433`
loads the backbone and initial states; `simulink_ID2433.slx` calls the
S-function, which calls the per-story hysteresis update:

| File in model_and_hysteresis_simulink | Purpose |
| --- | --- |
| `simulink_ID2433.slx` | Saved five-story dynamic Fig. 9 model with restoring-force feedback |
| `workspace_ID2433.m` | Story transformation, mass, stiffness, damping, backbone data and initial hysteresis states; displays the backbone-point table |
| `load_backbone_ID2433.m` | Reads the active envelope and calculates unloading stiffness and yield properties; an explicit folder argument can load a candidate envelope |
| `backbone_force_ID2433.m` | Evaluates a story's backbone force at a displacement |
| `peak_oriented_initial_state_ID2433.m` | Creates an independent initial hysteresis history |
| `peak_oriented_step_ID2433.m` | Updates one story's force and history using the peak-oriented hysteresis rules |
| `story_restoring_forces_ID2433.m` | Applies the hysteresis update independently to every story |
| `story_restoring_forces_sfun_ID2433.m` | Simulink S-function wrapper the model calls: a pure trial in Outputs, history committed only in Update, stored per instance in DWork |
| `excitation_ID2433.m` | Loads the record for the From Workspace block: `ground_motions/elCentro.at2` at scale 1 unless `groundMotionFile` / `groundMotionScale` are set in the Command Window or one of its commented record lines is uncommented; run before simulation. Output in mm/s^2 |
| `load_ground_motion_ID2433.m` | Reads any PEER AT2 record in g, applies the scale and returns `ag_input` with the record's name, SHA-256 and run tag; the same header rules as the reference model's reader |

Supporting files in the same folder, not part of that chain:

| File in model_and_hysteresis_simulink | Purpose |
| --- | --- |
| `input_data/` | Active backbone CSVs, the hybrid manifest and the El Centro record (the stale interval stiffness table moved to `archive/removed_20261013/` on 2026-10-13) |
| `input_data_sets/` | Alternative backbone sets selectable with `backboneSet` (see the table near the top) |
| `story_restoring_forces_library_ID2433.slx` | Copyable S-function subsystem. The active model does **not** link to it. Its only caller, `test_dynamic_story_sfun_ID2433.m`, was deleted on 2026-10-08, so it is now unreferenced |
| `build_story_restoring_forces_library_ID2433.m` | Rebuilds that library. Errors out if the `.slx` already exists, so delete it first |

See **Single-cycle cyclic loading (removed)** above for the cyclic files that
this table used to list.

The active envelope is `model_and_hysteresis_simulink/input_data/envelope_points_all_roof_drifts.csv`, with yield points in `yield_points.csv` (see the hybrid backbone section above; do not run `fit_backbone_segments.py`, which would overwrite it with height-pattern rows only). Candidate extraction records were deleted in the 2026-10-08 cleanup.

## Replay and checks

After adding the two MATLAB folders to the path:

```matlab
results = runtests('test_peak_oriented_ID2433.m');
assertSuccess(results)
```

`replay_and_tests/` was reduced on 2026-10-08 to the four files the active
workflow needs. The story-replay harnesses, the cyclic-solver checks, the
El Centro-full runners and the one-off diagnostic scripts were deleted
permanently; they are not in `archive/`.

| File in replay_and_tests | Purpose |
| --- | --- |
| `run_nltha_my_run_ID2433.m` | **One command**: run the full NLTHA and the reference comparison into one results folder |
| `run_five_records_nltha_ID2433.m` | Runs `run_nltha_my_run_ID2433` for the five records in `ground_motions/` at scale 1, then the five-record summary (new file: call `rehash toolboxreset` after `addpath` once, because the project sits inside the MATLAB root) |
| `run_workspace_extended_nltha_ID2433.m` | Run the full record (`'Record'`, `'Scale'`; El Centro at scale 1 by default) through workspace/model; writes `response.csv`, `response.mat`, `summary.json` and four PNGs (`'Plots', false` skips them) |
| `show_latest_simulink_results_ID2433.m` | Same outputs from the `out` variable left by the Simulink Run button |
| `test_peak_oriented_ID2433.m` | Hysteresis regression tests |

Two files in `model_and_hysteresis_simulink/` are now unreferenced, because their only
caller (`test_dynamic_story_sfun_ID2433.m`) was among the deleted scripts:
`story_restoring_forces_library_ID2433.slx` and
`build_story_restoring_forces_library_ID2433.m`. They are kept deliberately;
nothing in the active workflow loads them.

## Python scripts

Use your existing Python environment with the required analysis packages. Paths
are resolved from each script's location. The ten one-off plotting scripts and
`__pycache__/` were deleted permanently on 2026-10-08.

| Script | Purpose / output |
| --- | --- |
| `compare_workspace_nltha_to_intermediate_ID2433.py` | Overlay of a ROM run against the intermediate-fidelity reference (`--sim-folder`, `--reference-folder`, `--out`: paths under `results/`, or absolute); stops if the two runs used different records or scales. Called by `run_nltha_my_run_ID2433` and the Python ROM |
| `compare_backbone_sets_nltha_ID2433.py` | Same metrics across two backbone sets; imports the script above as a module (its run folders are now in `results/simulink/archive/`) |
| `summarize_five_records_nltha_ID2433.py` | Five-record ROM-vs-reference summary, with the archived old hybrid for before/after; writes `results/simulink/five_records_summary/` |
| `run_matched_reference_ID2433.py` | Runs the reference on the ROM's node line for any record and scale (`--record`, `--scale`, `--out`, `--no-plots`) into `results/simulink/<record>_scale_<s>/reference_opensees/`; with no arguments, El Centro. Imports the neighbouring intermediate-fidelity project and needs `openseespy` |
| `build_hybrid_backbone_ID2433.py` | Builds the active hybrid envelope; reads the modal runs from the neighbouring intermediate-fidelity project |
| `build_input_data_sets_ID2433.py` | Rebuilds `input_data_sets/`; reads `results/simulink/nltha_completion_20260919/anchored_probe/` |
| `backbone_extraction_full_resolution_ID2433.py` | Runs the OpenSees extraction; imports model helpers from the neighbouring intermediate-fidelity project |
| `fit_backbone_segments.py` | Extracts labelled envelope points and interval stiffness; **overwrites the active envelope in model_and_hysteresis_simulink/input_data**, so run only when you intend to regenerate those inputs |
| `build_candidate_backbone_from_full_history_ID2433.py` | Builds a candidate envelope from local story extrema |
| `build_extended_backbone_ID2433.py`, `extend_nltha_calibration_ID2433.py` | Backbone extension and calibration beyond 4% drift |
| `analyze_all_story_opposite_motion_ID2433.py` | Cross-story opposite-motion summary; writes `results/simulink/diagnostics/` |
| `analyze_story3_full_resolution_turn_ID2433.py`, `locate_story3_direction_changes_ID2433.py` | Story 3 reversal diagnostics |
| `run_single_cycle_reference_ID2433.py` | Single-cycle reference run |

Several of these read result folders that the 2026-10-08 cleanup removed, or the
neighbouring `intermidiate_fidelity_ID2433_lumped_plasticity` project. They are kept as provenance
for how the active input was produced; re-running them needs those inputs back.

## Python ROM (no Simulink) - written 2026-10-14, validated 2026-10-16

`python_rom/rom_id2433.py` is a one-to-one Python port of the ROM: the same
backbone loader, peak-oriented hysteresis (trial/commit, tolerances, errors),
storey range check, `workspace_ID2433` matrices and damping, and AT2 reader.
Only the integrator differs: explicit central difference with a fixed 2 ms
step instead of Simulink's ode45 (MaxStep 2 ms). It writes the same
`response.csv` / `summary.json` as a Simulink run, plus a `comparison/`
against the OpenSees reference, into `results/python/<record>_scale_<s>/rom_<set>/`.

```bash
python python_rom/rom_id2433.py --record RSN953_NORTHR_MUL009.AT2 --scale 1 --set input_data
python python_rom/validate_python_rom_ID2433.py --dt 0.002 0.001
```

The validation script reruns the five records with both backbone sets and
compares every storey history with the stored Simulink runs:
`results/python/<record>_scale_1/validation_vs_simulink.csv` per record and
`results/python/validation_summary.csv` overall. Result: identical inputs,
largest peak-drift difference 0.01 %, correlation 1.0000, about 0.4-1.7 s per
record against 22-46 s in Simulink. Not yet checked: runs that stop at a
backbone end (IDA failure levels).

## Results: what to open

All five project records (El Centro N-S, RSN953 Northridge MUL009 / MUL279,
RSN900 Landers YER270 / YER360, in `model_and_hysteresis_simulink/ground_motions/`) were
rerun at scale 1 on 2026-10-14 with the current hybrid `input_data` backbone
(Stories 4-5 from the storey-targeted runs). One command reruns them all:

```matlab
addpath('replay_and_tests','model_and_hysteresis_simulink'); rehash toolboxreset
run_five_records_nltha_ID2433
```

Since 2026-10-16 `results/` has two folders, one per ROM implementation, and
inside each **one folder per earthquake record** that holds everything about
that record, comparisons included:

```
results/
  simulink/
    <record>_scale_1/                 elCentro, RSN953_NORTHR_MUL009, ... (5 records)
      reference_opensees/             OpenSees reference run (required input)
      rom_hybrid/                     Simulink ROM, input_data backbone
        response.csv, summary.json, 4 PNGs
        comparison/                   overlay, history difference, metrics vs the reference
      rom_storey_targeted_patterns/   the same with the storey-targeted set
    five_records_summary/             the five records together (cross-record figure and tables)
    archive/old_hybrid_backbone_before_20261014/   kept until you ask to delete it
    nltha_completion_20260919/anchored_probe/      required input of build_input_data_sets_ID2433.py
    diagnostics/                      cross-story opposite-motion summary
    _logs/                            console logs of the runs
  python/
    <record>_scale_1/
      rom_hybrid/, rom_storey_targeted_patterns/   Python ROM runs, each with comparison/ vs the reference
      validation_vs_simulink.csv      per storey: Python vs Simulink for this record
    validation_summary.csv            one row per record, set and time step
```

| Folder | What it is |
| --- | --- |
| `simulink/<record>_scale_1/rom_hybrid/` | ROM run of one record with the active backbone; `comparison/` holds the overlay and `comparison_metrics.csv` against `../reference_opensees` |
| `simulink/<record>_scale_1/rom_storey_targeted_patterns/` | The same with the `storey_targeted_patterns` set (`run_five_records_nltha_ID2433('BackboneSet', 'storey_targeted_patterns')`) |
| `simulink/<record>_scale_1/reference_opensees/` | **Required input.** The intermediate-fidelity (OpenSees) run on the ROM's node line (`run_matched_reference_ID2433.py --record ... --scale 1`) |
| `simulink/five_records_summary/` | `peak_drift_profiles.png`, `peak_drift_summary.csv`, `record_error_summary.csv`: current hybrid, old hybrid (before/after) and storey-targeted set, all five records (`python_scripts/summarize_five_records_nltha_ID2433.py`) |
| `simulink/archive/old_hybrid_backbone_before_20261014/` | Every NLTHA result made with the hybrid backbone before its Story 4-5 update, under their old flat folder names. Kept until you ask to delete it |
| `python/` | Python ROM runs and their validation against the Simulink runs (`python_rom/validate_python_rom_ID2433.py`) |

The references are OpenSees runs and do not depend on the ROM backbone; they
were rerun on 2026-10-14 only so their calibrated-range checks show the current
backbone. Every runner writes into this layout by default: a ROM run of record
R at scale s with backbone set B goes to `results/simulink/R_scale_s/rom_hybrid`
(B = `input_data`) or `.../rom_B`, its reference to `.../reference_opensees`.

## Detailed notes and archive

See [the hysteresis rules](docs/README_peak_oriented_ID2433.md) for model
behavior and validation scope. The saved diagram now implements the dynamic
earthquake-response model; the earlier quasi-static comparison remains as
separate historical results and a reproducible builder.

`archive/reorganization_original_scripts/` preserves the scripts and documentation from immediately before cleanup. `archive/reorganization_manifest.csv` records every original file, its new location and original SHA-256 hash. Archived code retains old paths and is for reference, not normal execution. Add only the active model and replay folders to MATLAB's path; do not recursively add the archive.
