# Shared intermediate-fidelity model

`model_builder.py` is the single source for the ID2433 structural model. Its
public entry point is:

```python
from model_builder import build_intermediate_fidelity_model

model_info = build_intermediate_fidelity_model(gravity_results_dir)
```

Each call rebuilds the OpenSees domain, defines geometry, materials, hinges,
elements, supports, gravity loads, masses and damping, and runs gravity analysis.
It holds gravity loads constant at time zero and clears the analysis objects,
leaving the loaded domain ready for the next analysis. Call the builder once
before configuring lateral loads or earthquake excitation, since calling it
again resets the domain.

The returned dictionary includes gravity status and displacement, reactions,
column axial forces, eigenvalues, frequencies, periods, the first-mode shape,
roof-normalized first-mode horizontal displacements, floor horizontal masses
and the gravity-results directory.

## Analysis entry points

| Script | Analysis-specific work after the shared build |
| --- | --- |
| `cyclic_pushover_original.py` | First-mode floor forces proportional to mass times mode shape; cyclic roof displacement. |
| `cyclic_pushover_ID2433_1_modularchanges.py` | Height-proportional floor forces; cyclic roof displacement. |
| `backbone_extraction_main.py` | The one backbone-extraction engine: applies a load pattern, runs the cyclic protocol, extracts story backbones and the global response curve, and writes `backbone_extraction_results/<pattern>/`. `python backbone_extraction_main.py compare` overlays the finished patterns. |
| `backbone_height_pattern.py`, `backbone_modal_pattern.py`, `backbone_story4_modal_pattern.py`, `backbone_story5_modal_pattern.py` | Launchers of the four original backbone methods (height pattern with the Story 5 post-failure extension; first-mode pattern; Story 4 (to 6 %) and Story 5 (to 8 %) SRSS modal patterns with story-drift targets). Each only names its pattern. |
| `backbone_story1_modal_pattern.py`, `backbone_story2_modal_pattern.py`, `backbone_story3_modal_pattern.py`, `backbone_story4_modal_pattern_extended.py` | Story-targeted SRSS modal patterns for Stories 1-3 and Story 4 again, each with an isolation pair (+P at the target story's top floor, -P at its bottom floor) so the target story reaches its strength first; story drift to 8 %. With `backbone_story5_modal_pattern.py` these five runs make the Simulink `storey_targeted_patterns` backbone set. |
| `nltha_intermediate_fidelity_id2433.py` | Transient analysis under any PEER AT2 record and scale (`--record`, `--scale`, `--out`, `--top-node`, `--no-plots`, or `run_nltha(record=..., scale_factor=...)`); El Centro at scale 1 by default. Every run writes `nltha_results/<record>_scale_<s>/` (`_node<N>` added off node line 306). `--all` runs El Centro plus each AT2 in `ground_motions/` that has no completed folder yet, so a new record only needs to be dropped into `ground_motions/`. |
| `compute_frame_modal_patterns.py` | SRSS storey-targeted force patterns (Stories 1-5) from the shared frame's masses and eigenvectors; the only source of modal patterns (the earlier shear-model patterns were removed on 2026-10-14). Rerun after any `model_builder.py` change; a unit test checks `STORY_MODAL_PATTERN_SETS` against its output. |
| `plot_mode_shapes.py` | Build the shared model and plot the first three mode shapes. |
| `nltha.py` | Starter that builds the gravity-loaded model; does not yet run transient analysis. |

Model changes belong in `model_builder.py`. Analysis loading patterns, protocols,
ground-motion settings and post-processing remain in their respective scripts.

## Backbone extraction

All four backbone methods share `backbone_extraction_main.py`; the pattern
definitions, protocols and settings are in its `PATTERN_SETTINGS` table. Run a
launcher, e.g. `python backbone_height_pattern.py`. Each pattern writes one
folder in `backbone_extraction_results/` with the same layout:
`global_response/` (base shear vs roof drift), `backbone_data/` and
`backbone_curves/` (the backbones, reversal points, yield points),
`story_force_displacement/`, full accepted histories, `analysis_summary.json`
and a README. `python tests/validate_backbone_results.py` checks every
finished folder.

The scripts this replaced are in `archive/old_backbone_extraction_scripts/`.
Their result folders (`backbone_extraction_labeled/`,
`results/backbone_story*`) stay where they are because the Simulink ROM input
manifests point at them.

## Shared imports

All model and hinge imports should come directly from `model_builder.py`.
`build_model` and `create_intermediate_fidelity_model` remain aliases of the
same function within that file.

`functionsandvariables_ID2433.py` is also available for legacy imports of the
material constants and hinge helpers. It re-exports the shared helper functions
without defining another structural model.

For the core code repository, include `model_builder.py`, the desired analysis
scripts and their post-processing helpers. There are no separate model-builder
compatibility files to include.
