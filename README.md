# ID2433 — multifidelity model of a five-storey frame

Two models of the same building, and the calibration chain that connects them:

- **`intermidiate_fidelity_ID2433_lumped_plasticity/`** — an OpenSees frame model (concentrated
  plasticity, IMK peak-oriented hinges, leaning column for P-Delta). It provides
  the storey force-displacement backbones through cyclic pushover, and the
  reference nonlinear time-history analysis (NLTHA).
- **`reduced_order_model_ID2433/`** — a five-degree-of-freedom reduced-order model
  (ROM) in Simulink. One nonlinear spring per storey, peak-oriented hysteresis,
  backbones taken from the frame model.

The chain:

```
OpenSees frame model
  ├─ modal analysis ─────────────► storey load patterns (SRSS of the frame's modes)
  ├─ cyclic pushover ────────────► storey backbones (force vs interstorey drift)
  │                                   │
  │                                   ▼
  │                            Simulink ROM input (envelope + yield points)
  │                                   │
  │                                   ▼
  └─ El Centro NLTHA ──────────► compared with ─► Simulink El Centro run
```

## What is in this repository

- **Source code** for both models and every step between them.
- **The inputs the ROM reads**: the storey backbones, their yield points and the
  El Centro record.
- **The extraction data those backbones were selected from**: every completed
  reversal point of the pushover runs, the chosen envelope and each run's
  summary (about 290 kB), so the numbers in `input_data` can be traced back
  rather than taken on trust.

**No analysis output is included.** Every result folder named below is created
by running the scripts.

### Tracing a backbone point

```
backbone_extraction_labeled/backbone_data/
  story_3_load_reversal_points.csv   every completed reversal
  first_loading_path.csv             the outward first-loading path
        │  envelope  = largest |force| at each drift level and direction
        │  yield      = where the force first falls 5% below kUnload·d
        ▼
reduced_order_model_ID2433/.../input_data/
  envelope_points_all_roof_drifts.csv   the curve the ROM interpolates
  yield_points.csv                      where each storey starts dissipating
```

For Storeys 4 and 5 the same chain starts in
`results/backbone_story{4,5}_frame_modal_pattern/backbone_data/`, where
`storyN_frame_modal_pattern_backbone_points.csv` is the selected envelope.
`input_data/hybrid_backbone_manifest.json` records the source file and SHA-256
of each part.

### Keeping the ROM input in step with the frame model

The ROM input is **built from** the extraction, not maintained by hand. Change
the OpenSees model, and the input follows:

```bash
cd intermidiate_fidelity_ID2433_lumped_plasticity
python backbone_extraction.py                        # re-extract what changed
python backbone_extraction_story5_modal_pattern.py

cd ../reduced_order_model_ID2433
python python_scripts/build_hybrid_backbone_ID2433.py    # rewrite input_data
python python_scripts/build_input_data_sets_ID2433.py    # and the backbone sets
```

To find out whether the committed input still matches the extraction it came
from, without writing anything:

```bash
python python_scripts/build_hybrid_backbone_ID2433.py --check
```

It rebuilds in memory, compares, and exits non-zero naming anything that drifted.

Each extraction writes `backbone_data/first_loading_path.csv` beside its
reversal points: the outward first-loading path only, a few hundred kB instead
of the 80-140 MB full step history, which is what the yield rule needs. The
build prefers that file and falls back to the full history when a run predates
it. Storeys 1-3 of the active backbone are taken from a frozen envelope,
`reduced_order_model_ID2433/archive/input_data_before_hybrid_20260927/`, because 35
of their 77 points were picked from full-resolution local extrema at and above
3% drift rather than from reversal points.

On the MATLAB side the link is guarded: `load_backbone_ID2433.m` refuses to load
a `yield_points.csv` whose `kUnload` disagrees with the envelope beside it.

## Requirements

| For | Needs |
| --- | --- |
| OpenSees extraction and reference NLTHA | Python 3 with `openseespy`, `numpy`, `pandas`, `matplotlib` |
| Simulink ROM | MATLAB with Simulink (built and tested on R2025b) |
| Comparison plots | Python 3 with `numpy`, `pandas`, `matplotlib` (`pip install -r reduced_order_model_ID2433/requirements.txt`) |

## Quick start — run the ROM and compare it with the reference

The backbones are already extracted and committed, so steps 1 and 2 below are
optional. To go straight to the model, in MATLAB:

```matlab
cd reduced_order_model_ID2433/model_and_hysteresis_simulink
workspace_ID2433            % masses, damping, backbones, initial hysteresis states
excitation_ID2433           % El Centro record -> ag_input
open_system('simulink_ID2433')
```

Click **Run**. The model has no scopes: the 20-channel response is logged to the
workspace as `out.response`. Then show and save it:

```matlab
addpath('../replay_and_tests')
show_latest_simulink_results_ID2433
```

Figures open (storey and roof displacement histories, hysteresis loops, floor
accelerations, peaks) and are saved with `response.csv` in
`reduced_order_model_ID2433/results/simulink/latest_simulink_run/`.

To compare against the frame model, first produce the reference run (OpenSees,
a few minutes), then run the ROM and its comparison in one command. From
`reduced_order_model_ID2433/`:

```bash
python python_scripts/run_matched_reference_ID2433.py
```

```matlab
addpath('replay_and_tests','model_and_hysteresis_simulink')
run_nltha_my_run_ID2433
```

The first runs El Centro on the frame model along the same column line the ROM
backbones were taken from. Everything for that record then sits in one folder,
`reduced_order_model_ID2433/results/simulink/elCentro_scale_1/`: the reference in
`reference_opensees/`, the ROM run in `rom_hybrid/`, and the overlay of
Storeys 1-5 and the roof in `rom_hybrid/comparison/full_response_overlay.png`.
Python ROM runs go to the matching `results/python/<record>_scale_<s>/` folder.

Neither model is tied to El Centro: both read any PEER `.AT2` record in g at any
scale factor (`--record` / `--scale` in Python, `'Record'` / `'Scale'` in
MATLAB). See "Any record, any scale" in `reduced_order_model_ID2433/README.md`.

### Expected result, El Centro N-S scale 1, 31.18 s

| Response | Simulink peak (mm) | Intermediate peak (mm) | Peak difference | Correlation |
| --- | ---: | ---: | ---: | ---: |
| Story 1 | 40.5 | 39.2 | +3.1% | 0.924 |
| Story 2 | 46.2 | 42.3 | +9.2% | 0.938 |
| Story 3 | 45.8 | 42.7 | +7.2% | 0.938 |
| Story 4 | 45.1 | 46.2 | -2.4% | 0.879 |
| Story 5 | 35.9 | 43.2 | -17.0% | 0.800 |
| Roof | 177.8 | 192.7 | -7.8% | 0.947 |

Story 5's peak difference comes from one early excursion at 2.3 s; its history
error is lower than that of the backbones it replaced.

## 1. Load patterns from the frame's modes

```bash
cd intermidiate_fidelity_ID2433_lumped_plasticity
python compute_frame_modal_patterns.py
```

Builds the frame, runs an eigen analysis and forms one load pattern per target
storey: each mode's peak floor forces, weighted by that mode's signed share of
the **target storey's** SRSS peak shear, scaled to a roof force of 1. The
spectrum is generic (Sa = 1 up to 0.6 s, 0.6/T above), so the patterns depend on
the structure only, not on any ground motion.

| Storey | Floor 1 → roof | Shear share, modes 1 / 2 / 3 |
| --- | --- | --- |
| 4 | -0.076, -0.067, 0.157, 0.676, 1.000 | 74% / 25% / 0% |
| 5 | -0.089, -0.142, -0.052, 0.338, 1.000 | 47% / 43% / 9% |

Creates `results/modal_patterns_from_frame_model/`.

## 2. Cyclic pushover extraction

```bash
python backbone_extraction.py                        # height-proportional pattern
python backbone_extraction_story4_modal_pattern.py   # Storey 4 target
python backbone_extraction_story5_modal_pattern.py   # Storey 5 target
```

Three cycles per drift level, positive then negative; the envelope keeps the
largest absolute force at each level. Each run takes a few minutes and writes
its own results folder.

Set `ID2433_MODAL_PATTERN_SOURCE=shear` to reproduce the earlier runs that used
a 5-DOF shear-model estimate of the modes instead of the frame's own modes.

Compare the resulting Storey 4 and Storey 5 envelopes:

```bash
python compare_modal_backbones.py
```

## 3. Build the ROM input

`reduced_order_model_ID2433/model_and_hysteresis_simulink/input_data/` holds the active
backbone: Storeys 1-3 from the height-pattern run, Storeys 4-5 from the
modal-pattern runs. `yield_points.csv` gives each storey's yield displacement,
the first point on the full-resolution first-loading path where the storey force
falls 5% below `kUnload·d`; the yield force is read from the backbone.

`input_data_sets/` holds alternatives, selectable before running the workspace:

```matlab
backboneSet = 'height_cyclic_story5_pushover_extension';
workspace_ID2433
```

| `backboneSet` | Backbone |
| --- | --- |
| `input_data` (default) | active input, identical to `hybrid_height_s123_frame_modal_s45` |
| `hybrid_height_s123_frame_modal_s45` | Storeys 1-3 height pattern, 4-5 frame-model modal patterns |
| `hybrid_height_s123_modal_s45` | Storeys 1-3 height pattern, 4-5 earlier shear-model modal patterns |
| `height_cyclic_story5_pushover_extension` | height pattern; Storey 5 extended to ±120 mm by a post-failure roof-load pushover |
| `height_cyclic_only` | height pattern only; Storey 5 ends near ±30 mm, so El Centro stops at about 2.2 s |
| `storey_targeted_patterns` | every storey from its own SRSS modal pattern (Storeys 1-4 with an isolation pair, to 8 % drift); built by `python_scripts/build_storey_targeted_backbone_ID2433.py` |

`build_hybrid_backbone_ID2433.py` and `build_input_data_sets_ID2433.py` under
`reduced_order_model_ID2433/python_scripts/` document how these were assembled. They
read the full-resolution extraction histories, which are too large to keep here,
so they are included for provenance rather than for re-running.

## 4. Reference NLTHA of the frame model

```bash
cd intermidiate_fidelity_ID2433_lumped_plasticity
python nltha_intermediate_fidelity_id2433.py
```

With no arguments: El Centro N-S, scale 1, through 31.18 s, on node line 306.
Every run, El Centro included, goes to its own folder
`nltha_results/<record>_scale_<s>/` (for example `nltha_results/elCentro_scale_1/`;
`_node<N>` is added for another `--top-node`). Another record or scale:
`--record file.AT2 --scale 2.5`. `--all` runs El Centro and every AT2 in
`ground_motions/` that has no completed folder yet; add a record there and run
`--all` again. Earlier El Centro outputs are kept in `nltha_results/legacy/`. The comparison in the quick start instead
uses `run_matched_reference_ID2433.py`, which runs the same record on the
rightmost column line, the one the ROM backbones were taken from, and expresses
displacements relative to the gravity state.

## Tests

```matlab
cd reduced_order_model_ID2433/replay_and_tests
addpath('../model_and_hysteresis_simulink')
assertSuccess(runtests('test_peak_oriented_ID2433.m'))
```

23 tests covering the hysteresis rules: loading in both directions, pre-yield
retracing, unloading and reloading targets, nested loops, stored peaks and the
calibrated-range guard.

## Modelling notes

- The ROM solves `M ẍ + C ẋ + Tsᵀ F(Ts x) = -M r a_g`. The restoring force comes
  only from the storey springs; `Ks` is used solely to form Rayleigh damping.
- Hysteresis: peak-oriented, non-degrading, with a fixed envelope and unloading
  stiffness. No cyclic strength loss or pinching. Details in
  `reduced_order_model_ID2433/docs/README_peak_oriented_ID2433.md`.
- Storey force is the primary frame force plus the leaning-column (P-Delta)
  force, matching the ROM's reference definition.
- Backbone displacements are interstorey displacements relative to the gravity
  equilibrium state.

## License and citation

The code in this repository is released under the [MIT License](LICENSE).
If you use it in your work, please cite it using [`CITATION.cff`](CITATION.cff)
(GitHub shows this as "Cite this repository" on the repository page).

The El Centro record and the published data the models are built from
remain the property of their original sources.
