# Reduced-order modelling framework for seismic response: Building ID2433

A five-degree-of-freedom **reduced-order model (ROM)** of a five-storey reinforced
concrete moment frame, calibrated from a detailed OpenSees frame model and
validated against it by nonlinear time-history analysis (NLTHA) and incremental
dynamic analysis (IDA) over the 42 FEMA P695 far-field records.

The ROM runs a 30 s earthquake record in under a second, so it can replace the
frame model inside IDA and seismic risk studies where thousands of runs are needed.

Undergraduate research project (CE4901, CE4902 and CE4050) by **Cholleti Srishanth
Reddy**, Department of Civil Engineering, IIT Madras, guided by **Prof. Prakash
Singh Badal**.

**Presentation:** [CE4050 project slides (PDF, 13 slides)](docs/CE4050_presentation.pdf), the quickest overview of the method and results.

## The building

Building ID 2433 from the archetype set of Badal and Sinha (2019), *Archetypical
SMRF Buildings* (technical report).

- 5-storey RC special moment-resisting frame, 3 bays of 8.2 m, total height 20.1 m
- Leaning column tied to the frame by axially rigid links, to carry P-Delta effects
- First-mode period T1 = 1.84 s; 5 % Rayleigh damping on modes 1 and 3

## Three models

| Model | Folder | Role |
| --- | --- | --- |
| High fidelity (HF): fibre-section frame, Mander confined concrete | `high_fidelity_ID2433/` | Most detailed model; pushover and NLTHA. Used to check the section and hinge assumptions. |
| Intermediate fidelity (IF): elastic elements with IMK peak-oriented hinges (Haselton et al. parameters) | `intermidiate_fidelity_ID2433_lumped_plasticity/` | **Reference model.** Gives the storey backbones (cyclic pushover) and the reference NLTHA and IDA. |
| Reduced order (ROM): one nonlinear shear spring per storey, peak-oriented hysteresis | `reduced_order_model_ID2433/` | The model this project builds. Simulink version, plus a Python port used for IDA. |

```
IF frame model (OpenSees)
  ├─ modal analysis ──► one load pattern per storey (SRSS of modes 1-3)
  ├─ cyclic pushover ─► storey backbones (storey shear vs interstorey drift)
  │                         │
  │                         ▼
  │                   ROM input: envelope + yield points (CSV, committed)
  │                         │
  │                         ▼
  └─ NLTHA / IDA ─────► compared with ◄── ROM NLTHA / IDA (Simulink or Python)
```

## Main results

ROM (storey-targeted backbones) against the IF frame, 42 FEMA P695 far-field
records, 579 IDA levels completed by both models. Full tables and figures are in
[`key_results/`](key_results/README.md).

| Measure | Result |
| --- | --- |
| Peak interstorey drift ratio (MIDR), median error | 12 % (median ROM / frame ratio 0.99, no overall bias) |
| Peak roof drift, median error | 7 % |
| Peak drift of every storey, median error | 14 % |
| Same critical storey as the frame | 53 % of levels exactly, 80 % counting near ties |
| Median capacity | ROM 0.72 g (end of calibrated backbone) vs frame collapse 0.84 g |
| Speed | Python ROM 18 to 64 times faster than the Simulink ROM, same response to 0.012 % |

The ROM is accurate below about 2 % drift. Above about 4 % drift it concentrates
damage in storey 1, while the frame spreads it over storeys 2 to 4, because
uncoupled storey springs cannot carry the beam bending that ties storeys together.

![ROM vs frame IDA curves](key_results/ida/rom_vs_reference_midr_vs_sa.png)

## Repository map

| Path | Contents |
| --- | --- |
| `ground_motions/` | El Centro record, and the list of the 42 FEMA P695 records with download steps |
| `high_fidelity_ID2433/` | HF fibre model, section data, moment-curvature, pushover and NLTHA scripts; notes in `PUSHOVER_NOTES.md` |
| `intermidiate_fidelity_ID2433_lumped_plasticity/` | IF model, modal load patterns, cyclic pushover extraction, reference NLTHA and IDA; see `MODEL_WORKFLOW.md` |
| `reduced_order_model_ID2433/model_and_hysteresis_simulink/` | Simulink ROM, hysteresis law, and the **ROM input** (`input_data/`, `input_data_sets/`) |
| `reduced_order_model_ID2433/python_rom/` | Python port of the ROM (used for the IDA) |
| `reduced_order_model_ID2433/python_rom_coupled/` | Experimental coupled-storey ROM |
| `reduced_order_model_ID2433/python_scripts/` | Backbone builders, comparison and plotting scripts |
| `reduced_order_model_ID2433/replay_and_tests/` | MATLAB run scripts for the Simulink ROM |
| `calibration_ROM_IDA/` | ROM IDA (Python and Simulink) and ROM-vs-frame IDA comparison |
| `key_results/` | The only results kept in git: IDA and NLTHA summary tables and figures |

More detail on the ROM is in [`reduced_order_model_ID2433/README.md`](reduced_order_model_ID2433/README.md),
and the hysteresis rules are in
[`reduced_order_model_ID2433/docs/README_peak_oriented_ID2433.md`](reduced_order_model_ID2433/docs/README_peak_oriented_ID2433.md).

## Quick start (Python only, about one minute)

Needs Python 3 with `openseespy`, `numpy`, `pandas` and `matplotlib`:

```bash
pip install openseespy -r reduced_order_model_ID2433/requirements.txt
cd reduced_order_model_ID2433

# 1. Reference: El Centro on the IF frame model (about 40 s)
python python_scripts/run_matched_reference_ID2433.py

# 2. ROM: same record (under 1 s); compares itself with step 1 automatically
python python_rom/rom_id2433.py --record elCentro.at2 --scale 1
```

Results go to `reduced_order_model_ID2433/results/` (not tracked). The comparison
figures are in `results/python/elCentro_scale_1/rom_hybrid/comparison/`, for
example `full_response_overlay.png`. Expected peaks:

| Response | ROM peak (mm) | Frame peak (mm) | Difference | History correlation |
| --- | ---: | ---: | ---: | ---: |
| Storey 1 | 39.4 | 39.2 | +0.4 % | 0.96 |
| Storey 2 | 47.0 | 42.3 | +11.2 % | 0.97 |
| Storey 3 | 46.0 | 42.7 | +7.6 % | 0.96 |
| Storey 4 | 41.9 | 46.2 | -9.4 % | 0.91 |
| Storey 5 | 36.6 | 43.2 | -15.4 % | 0.85 |
| Roof | 175.6 | 192.7 | -8.9 % | 0.97 |

Add `--set storey_targeted_patterns` to use the backbone set from the IDA. Any
PEER `.AT2` record in `ground_motions/` works with `--record <file> --scale <factor>`.

### Simulink version

Needs MATLAB with Simulink (built on R2025b). In MATLAB:

```matlab
cd reduced_order_model_ID2433/model_and_hysteresis_simulink
workspace_ID2433            % masses, damping, backbones, initial hysteresis states
excitation_ID2433           % El Centro record -> ag_input
open_system('simulink_ID2433')   % then click Run
```

To run it and compare with the frame in one step (after the reference run above),
from `reduced_order_model_ID2433/`:

```matlab
addpath('replay_and_tests','model_and_hysteresis_simulink')
run_nltha_my_run_ID2433
```

## How the ROM input is built

The committed CSV files in `model_and_hysteresis_simulink/input_data/` and
`input_data_sets/` are the ROM input, so the steps below are only needed to
rebuild them after changing the frame model. Each pushover takes several minutes.

```bash
cd intermidiate_fidelity_ID2433_lumped_plasticity
python compute_frame_modal_patterns.py      # one SRSS load pattern per storey
python backbone_height_pattern.py           # cyclic pushover, height-proportional pattern
python backbone_story1_modal_pattern.py     # one run per target storey (1 to 5),
python backbone_story2_modal_pattern.py     # each with an isolation pair so the
python backbone_story3_modal_pattern.py     # target storey yields first
python backbone_story4_modal_pattern_extended.py
python backbone_story5_modal_pattern.py

cd ../reduced_order_model_ID2433
python python_scripts/build_storey_targeted_backbone_ID2433.py   # -> input_data_sets/storey_targeted_patterns
```

All launchers run the same extraction (`backbone_extraction_main.py`): three
cycles per drift level, and the envelope keeps the largest force at each level.
The yield point is where the storey force first falls 5 % below `kUnload·d` on
the first-loading path.

| Backbone set (`--set` / `backboneSet`) | Storeys calibrated from |
| --- | --- |
| `input_data` (default) | Storeys 1-3 height pattern, 4-5 storey modal patterns |
| `storey_targeted_patterns` | Every storey from its own modal pattern, up to 8 % drift (used for the IDA) |
| `height_cyclic_only` | Height pattern only (storey 5 ends near 30 mm) |
| `height_cyclic_story5_pushover_extension` | Height pattern, storey 5 extended by a roof pushover |

## IDA with the FEMA P695 records

1. Download the 42 records from PEER into `ground_motions/` (list and steps in
   [`ground_motions/README.md`](ground_motions/README.md); they cannot be
   redistributed here).
2. Reference IDA of the frame (the slow step; records run in parallel):
   `python intermidiate_fidelity_ID2433_lumped_plasticity/ida_intermediate_fidelity_id2433.py --workers 12`
3. ROM IDA and comparison:
   `python calibration_ROM_IDA/ida_python_rom_id2433.py --set storey_targeted_patterns`
4. Refresh the summary: `python key_results/collect_key_results.py`

Records are scaled to Sa(T1 = 1.84 s, 5 %) from 0.05 g to 2.00 g. The frame is
taken as collapsed at the first non-converged run or MIDR of at least 10 %; the
ROM stops when a storey reaches the end of its calibrated backbone.

## Modelling assumptions and limits

- The ROM solves `M ẍ + C ẋ + Tsᵀ F(Ts x) = -M r a_g`. All restoring force comes
  from the storey springs; the elastic stiffness `Ks` only forms Rayleigh damping.
- Storey springs are uncoupled: each depends only on its own drift. Mode 1
  matches the frame without tuning; modes 2 and 3 come out softer.
- Hysteresis is peak-oriented and non-degrading: no cyclic strength loss or pinching.
- Storey force includes the leaning-column (P-Delta) force. Drifts are measured
  from the gravity equilibrium state.
- The ROM cannot predict collapse past the end of its calibrated backbones.

## What is not in this repository

- Analysis results (several GB). Every result folder is rebuilt by the scripts;
  only `key_results/` is tracked.
- The FEMA P695 records (PEER copyright). El Centro is included.
- Development-only check, diagnosis and test scripts.

## License and citation

The code is released under the [MIT License](LICENSE). If you use it, please
cite it with [`CITATION.cff`](CITATION.cff) ("Cite this repository" on GitHub).

The IF model is adapted from the research group's Excel-VBA/Tcl frame modelling
tool. Building data: Badal and Sinha (2019), *Archetypical SMRF Buildings*. Ground
motions: PEER NGA-West2 database. Hinge parameters: Haselton et al. These
remain the property of their original authors.
