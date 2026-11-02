# model_and_hysteresis_simulink: how the ID2433 Simulink model works

This folder holds the reduced-order model (ROM) of Building ID2433. It runs a
nonlinear time-history analysis (NLTHA) in Simulink.

The building is idealised as a **five-storey shear (stick) model**: one lumped
mass per floor and one nonlinear spring per storey. Each storey spring follows a
**peak-oriented hysteresis law**. That law is built on a backbone (the storey
force-drift envelope) taken from cyclic pushover analyses of the
intermediate-fidelity OpenSees frame model.

**Units everywhere:** displacement mm, force kN, time s, acceleration mm/s²,
mass kN·s²/mm (1 kN·s²/mm = 1000 t).

1. [Quick start](#1-quick-start)
2. [The model in one equation](#2-the-model-in-one-equation)
3. [Inputs: where they come from](#3-inputs-where-they-come-from)
4. [What each file does](#4-what-each-file-does)
5. [Which file feeds which](#5-which-file-feeds-which)
6. [The hysteresis law](#6-the-hysteresis-law-peak_oriented_step_id2433m)
7. [Errors you may see](#7-errors-you-may-see)
8. [Rules to keep](#8-rules-to-keep)

---

## 1. Quick start

In MATLAB, with `model_and_hysteresis_simulink` as the current folder:

```matlab
% Optional choices. Each one stays in the workspace until you clear it.
backboneSet       = 'input_data';   % default; or a folder name from input_data_sets/
groundMotionFile  = fullfile(pwd, 'ground_motions', 'RSN900_LANDERS_YER270.AT2');  % default: elCentro.at2
groundMotionScale = 1.0;            % multiplier on the record

workspace_ID2433                    % matrices, backbone, initial hysteresis states
excitation_ID2433                   % ground motion -> ag_input, groundMotionEndTime
open_system('simulink_ID2433')      % then click Run
% or without the GUI:   out = sim('simulink_ID2433');
```

- Leave out the three optional lines to get the defaults: the active hybrid
  backbone and El Centro N-S at scale 1.
- To return to the defaults after setting them, run
  `clear backboneSet groundMotionFile groundMotionScale`.
- The model has no `InitFcn` callback, so it loads nothing by itself. Run both
  scripts before you click **Run**. Rerun `workspace_ID2433` after changing
  `backboneSet`, and `excitation_ID2433` after changing the record or scale.
- **The record is fixed to El Centro N-S at scale 1.** To run another record,
  either set `groundMotionFile` / `groundMotionScale` in the Command Window as
  above, or open `excitation_ID2433.m` and uncomment one of its record lines
  (lines 8-11: Landers YER270 / YER360, Northridge MUL009 / MUL279, all in
  `ground_motions/`) and, for another intensity, the `groundMotionScale` line.
  Comment them out again to go back to El Centro.
- Any PEER `.AT2` file in g works. Write the full path to it, or build it with
  `fullfile` as above. A `...` in a path is not a folder name.

The results are stored in `out.response` (see [2.3](#23-what-the-model-records)).

---

## 2. The model in one equation

### 2.1 Equation of motion

```
Ms·ẍ + Cs·ẋ + Ts'·Fstory(δ, history) = −Ms·Rs·üg        with   δ = Ts·x
```

| Symbol | Size | Meaning | Units |
| --- | --- | --- | --- |
| `x`, `ẋ`, `ẍ` | 5×1 | floor displacement, velocity and acceleration relative to the ground (floor 1 is the first floor above ground) | mm, mm/s, mm/s² |
| `δ = Ts·x` | 5×1 | interstorey drift: δ1 = x1, δi = xi − x(i−1) | mm |
| `Fstory` | 5×1 | shear force of each hysteretic storey spring | kN |
| `Ts'·Fstory` | 5×1 | floor forces produced by the storey shears | kN |
| `Ms` | 5×5 | diagonal floor-mass matrix | kN·s²/mm |
| `Cs` | 5×5 | Rayleigh damping matrix | kN·s/mm |
| `Rs` | 5×1 | ones: every floor sees the same ground acceleration | – |
| `üg` | scalar | ground acceleration, `ag_input` | mm/s² |

The storey springs provide **all** of the stiffness. There is no separate linear
`Ks·x` term; `Ks` is used only to build the damping matrix.

### 2.2 How `simulink_ID2433.slx` builds it

```
ag_input ─► [Ms*Rs] ─► Subtract (−,−) ─► [Ms^-1] ─► ẍ ─► ∫ ─► ẋ ─► ∫ ─► x ─► [Ts] ─► δ
                           ▲                                  │                      │
                           │                                 [Cs]                    ▼
                          Add ◄──────────────────────── Cs·ẋ ─┘           Story Restoring Forces
                           ▲                                              (S-function, 5 storeys)
                           │                                                         │
                           └────────────────────────────────────── [Ts'] ◄── Fstory ◄┘
```

1. **From Workspace** reads `ag_input` = [time, üg].
2. **Gain `Ms*Rs`** gives the inertia load Ms·Rs·üg.
3. **Subtract**, with both inputs negative, gives −Ms·Rs·üg − (Cs·ẋ + Ts'·Fstory).
4. **Gain `Ms^-1`** gives ẍ.
5. **Integrator** gives ẋ and **Integrator1** gives x. Both start at zero.
6. **Gain `Cs`** on ẋ gives the damping force. **Gain `Ts`** on x gives δ.
7. The **Story Restoring Forces** subsystem turns δ into Fstory. It contains
   only the S-function `story_restoring_forces_sfun_ID2433`.
8. **Gain `Ts'`** turns Fstory into floor forces. **Add** sums Cs·ẋ + Ts'·Fstory
   and feeds step 3.
9. **Gain `Rs`** and **Add1** give üg + ẍ, the absolute floor acceleration.
10. **Mux** collects four 5-signal groups and sends them to **To Workspace**
    (`response`) and **Out1**.

Solver settings: `ode45` (variable step), maximum step 0.002 s, relative
tolerance 1e-6, start time 0, stop time `groundMotionEndTime`. The model's
`PostLoadFcn` adds this folder to the MATLAB path when the model opens.

### 2.3 What the model records

`out.response` is a timeseries with 20 columns:

| Columns | Signal | Units |
| --- | --- | --- |
| 1-5 | absolute floor acceleration üg + ẍ, floors 1-5 | mm/s² |
| 6-10 | floor acceleration relative to the ground, ẍ | mm/s² |
| 11-15 | interstorey drift δ, storeys 1-5 | mm |
| 16-20 | storey restoring force Fstory, storeys 1-5 | kN |

`../replay_and_tests/show_latest_simulink_results_ID2433.m` plots and saves
`out.response` after a Run-button run.

---

## 3. Inputs: where they come from

There are three kinds of input: structural properties typed into a script, the
backbone files, and the ground-motion record.

### 3.1 Structural properties, typed into `workspace_ID2433.m`

| Quantity | Value | Source |
| --- | --- | --- |
| Floor masses, floors 1-5 | 0.2600, 0.2584, 0.2584, 0.2568, 0.2568 kN·s²/mm (about 257-260 t per floor) | high-fidelity model |
| First-mode shape φ, floors 1-5 | 0.287, 0.597, 0.874, 1.109, 1.245 | high-fidelity model |
| First-mode frequency ω1 | 3.421 rad/s (T1 = 1.837 s) | high-fidelity model |
| Damping | 5 % in modes 1 and 2 | modelling choice |

From these the script calculates:

- **Kl**, the linear storey stiffnesses (kN/mm). They are chosen so that the
  shear model reproduces the high-fidelity first mode exactly:

  ```
  Kl(i) = ω1² · Σ(j = i..5) m_j·φ_j  /  (φ_i − φ_(i−1))
  ```

  The numerator is the storey-i shear in mode 1 and the denominator is the
  mode-1 drift of storey i. Result: 43.15, 37.20, 35.10, 30.08, 27.54 kN/mm.
- **Ks** = Ts'·diag(Kl)·Ts, the reference linear stiffness matrix. It is used
  only for damping. Its periods are 1.837, 0.665, 0.422, 0.333 and 0.283 s.
- **Cs** = αM·Ms + βK·Ks, with αM = 0.2511 1/s and βK = 0.007774 s. This gives
  damping ratios of 5.0, 5.0, 6.6, 8.0 and 9.2 % in modes 1-5.

The script also prints a check. The backbone initial stiffnesses (`kUnload`)
give ω1 = 3.384 rad/s (T1 = 1.856 s), against 3.421 rad/s from Kl. This is a
diagnostic only and does not enter the model.

### 3.2 Backbone, in `input_data/`

The backbone of each storey spring comes from cyclic pushover analyses of the
intermediate-fidelity OpenSees frame model (`../../intermidiate_fidelity_ID2433_lumped_plasticity`).
The active set is a hybrid:

- **Stories 1-3:** the height-pattern cyclic pushover envelope, with points at
  roof drifts of 0.05, 0.1, 0.5, 1.0, 1.5 … 4.0 %.
- **Stories 4-5:** cyclic pushovers under SRSS modal load patterns of the frame
  model aimed at that storey, on an 8 % story-drift protocol
  (`backbone_extraction_results/story4_modal_pattern_extended`, with an
  isolation pair, and `backbone_extraction_results/story5_modal_pattern` in the
  intermediate-fidelity folder). These are the same runs, and so the same rows,
  as Stories 4-5 of `storey_targeted_patterns` (since 14 October).

`../python_scripts/build_hybrid_backbone_ID2433.py` builds these files.

| File | Read by | Contents |
| --- | --- | --- |
| `envelope_points_all_roof_drifts.csv` | `load_backbone_ID2433` | 125 envelope points, 11-14 per storey and direction. Columns used: `story`, `direction` (positive or negative), `interstory_disp_rel_gravity_mm` (drift measured from the state after gravity loading), `story_restoring_force` (kN) and `target_abs_drift` (to find the small-drift points). The other columns record where each point came from. |
| `yield_points.csv` | `load_backbone_ID2433` | One yield displacement `dy_mm` per storey and direction, plus the `kUnload_kN_per_mm` it was derived with. Rule: the first point on the first-loading path where F ≤ 0.95·kUnload·d. |
| `hybrid_backbone_manifest.json` | nothing (a record only) | The source file and SHA-256 hash of every input, and the yield rule. |
| `elCentro.at2` | `load_ground_motion_ID2433` | The default record (see [3.4](#34-ground-motion)). |

An old interval stiffness table, `stiffness_at_every_interval.csv`, was moved
to `../archive/removed_20261013/` on 13 October because nothing read it and it
no longer matched the backbone. Do not run `../python_scripts/fit_backbone_segments.py`
to rebuild it: that script also overwrites `envelope_points_all_roof_drifts.csv`
with a height-pattern-only envelope.

The active backbone at a glance, as loaded by `load_backbone_ID2433`:

| Storey | kUnload (kN/mm) | Yield drift + / − (mm) | Calibrated range (mm) | Load pattern |
| --- | --- | --- | --- | --- |
| 1 | 42.15 | +43.2 / −44.4 | −294.6 to +335.3 | height |
| 2 | 36.20 | +44.4 / −47.0 | −230.4 to +227.8 | height |
| 3 | 34.05 | +40.8 / −43.2 | −180.6 to +165.5 | height |
| 4 | 30.91 | +41.5 / −44.2 | −312.0 to +312.0 | frame modal, storey-targeted + isolation pair |
| 5 | 27.76 | +25.9 / −19.4 | −234.0 to +234.0 | frame modal, storey-targeted |

If any storey drift leaves its calibrated range, the simulation stops with an
error. The model never extrapolates the backbone.

### 3.3 Other backbone sets, in `input_data_sets/`

Set `backboneSet` to one of these names before running `workspace_ID2433`.
Each folder has its own envelope, `yield_points.csv` and `manifest.json`.

| `backboneSet` | Backbone |
| --- | --- |
| `'input_data'` (default) | The active hybrid in [3.2](#32-backbone-in-input_data). It lives in `input_data/`, not in `input_data_sets/`. |
| `'height_cyclic_story5_pushover_extension'` | Height pattern; Story 5 extended to ±120 mm by a roof-load pushover (19 September). |
| `'height_cyclic_only'` | Height pattern only. Story 5 ends at −31.4/+26.9 mm, so El Centro stops near 2.2 s. |
| `'storey_targeted_patterns'` | Every storey from its own frame-model SRSS modal pattern on an 8 % story-drift protocol (rebuilt 14 October). Stories 1, 3 and 4 reach 7-8 %; Story 2 stops at 5 % and Story 5 at 6 % where the analysis stops converging. Stories 4-5 are identical to `input_data`. |

### 3.4 Ground motion

- **Default:** `input_data/elCentro.at2`, El Centro 1940 N-S, 1559 samples at
  0.02 s (31.18 s), in g.
- **Other records:** `../../calibration_ROM_IDA/ground_motions/` holds
  `RSN900_LANDERS_YER270.AT2`, `RSN900_LANDERS_YER360.AT2`,
  `RSN953_NORTHR_MUL009.AT2` and `RSN953_NORTHR_MUL279.AT2`. The same four
  files are in `../../intermidiate_fidelity_ID2433_lumped_plasticity/ground_motions/`.
- **Accepted format:** a PEER `.AT2` file with values in g. The header must
  contain `NPTS= …, DT= …`, and an earlier line must contain `(g)` or
  `UNITS OF G`. Any other file stops `load_ground_motion_ID2433` with an error.
- **Conversion:** acceleration in mm/s² = value in g × 9810 × `groundMotionScale`.
  A zero sample is placed at t = 0 and the record's first sample at t = DT.
  This matches the `UniformExcitation` input of the intermediate-fidelity
  OpenSees model.

---

## 4. What each file does

| File | Kind | Job |
| --- | --- | --- |
| `workspace_ID2433.m` | script | Builds Ts, Rs, Ms, Kl, Ks and Cs; loads the backbone; creates the initial hysteresis states |
| `excitation_ID2433.m` | script | Chooses the record and scale; creates `ag_input` and `groundMotionEndTime` |
| `load_ground_motion_ID2433.m` | function | Reads a PEER `.AT2` file and converts it to [time, mm/s²] |
| `load_backbone_ID2433.m` | function | Reads the backbone CSV files into five storey structures |
| `backbone_force_ID2433.m` | function | Force on the backbone at a given drift (linear interpolation) |
| `peak_oriented_initial_state_ID2433.m` | function | An empty hysteresis history for one storey |
| `peak_oriented_step_ID2433.m` | function | **The hysteresis law**: force and new state of one storey at a trial drift |
| `story_restoring_forces_ID2433.m` | function | Runs the hysteresis law for all five storeys |
| `story_restoring_forces_sfun_ID2433.m` | Level-2 MATLAB S-function | The Simulink block; stores the committed history |
| `simulink_ID2433.slx` | Simulink model | **The active NLTHA model** |
| `story_restoring_forces_library_ID2433.slx` | Simulink library | A copy of the S-function subsystem; the active model does not link to it |
| `build_story_restoring_forces_library_ID2433.m` | function | Rebuilds that library |

### `workspace_ID2433.m` (script)

1. Builds `Ts`, the 5×5 matrix that turns floor displacements into drifts, and
   `Rs = ones(5,1)`.
2. Takes the masses, mode shape and ω1, and calculates `Kl`, `Ks` and the
   Rayleigh matrix `Cs` (see [3.1](#31-structural-properties-typed-into-workspace_id2433m)).
   It then clears the intermediate variables.
3. Picks the backbone folder from `backboneSet` (default `input_data`) and calls
   `load_backbone_ID2433(folder)`, which returns `backbone`.
4. Prints ω1 from the backbone `kUnload` values next to ω1 from Kl. This is a
   check only.
5. Creates `hysteresisInitialStates`: five copies of
   `peak_oriented_initial_state_ID2433()`, one per storey.
6. Prints a table of backbone points for each storey. When the MATLAB desktop is
   running, it opens `allBackbonePoints` in the Variables editor.

It leaves `Ts`, `Rs`, `Ms`, `Cs`, `backbone` and `hysteresisInitialStates` in
the base workspace for the model. `Kl`, `Ks` and the tables stay there too.

### `excitation_ID2433.m` (script)

Uses `groundMotionFile` and `groundMotionScale` if they exist. Otherwise it uses
`ground_motions/elCentro.at2` and 1.0. Commented record lines near the top
select the other four records in `ground_motions/` when uncommented. It calls `load_ground_motion_ID2433` and
leaves three variables:

- `groundMotion`: a structure with the record path, name, SHA-256 hash, time
  step, sample count, unscaled PGA (g), scale factor and run tag. Result scripts
  use it to confirm that the ROM and the reference saw the same input.
- `ag_input`: [time in s, üg in mm/s²], read by the From Workspace block.
- `groundMotionEndTime`: the last time, used as the model's stop time.

It then prints a one-line summary of the record.

### `load_ground_motion_ID2433.m` (function)

`gm = load_ground_motion_ID2433(recordFile, scale)`

1. Checks that the file exists.
2. Finds `NPTS` and `DT` in the header and checks that the units are g.
3. Reads exactly `NPTS` values, stopping at `*** End Data` if present.
4. Builds time = (0:NPTS)·DT and acceleration = [0; a_g]·9810·scale.
5. Calculates the SHA-256 hash of the file and a run tag such as
   `RSN900_LANDERS_YER270_scale_1p5`. The tag matches the folder names of
   `../python_scripts/run_matched_reference_ID2433.py`.

### `load_backbone_ID2433.m` (function)

`backbone = load_backbone_ID2433(folder)`. With no argument, it reads `input_data`.
It returns one structure per storey, s = 1-5:

| Field | Meaning |
| --- | --- |
| `dPos`, `FPos` | Positive branch: the origin, then the positive points in increasing drift (mm, kN) |
| `dNeg`, `FNeg` | Negative branch: the negative points in increasing drift, then the origin |
| `kUnload` | Initial stiffness (kN/mm). A least-squares line through the origin, fitted to the three smallest-drift points (0.05, 0.1 and 0.5 % roof drift) of both directions: k = Σ d·F / Σ d². It is the elastic unloading slope. |
| `dyPos`, `FyPos`, `dyNeg`, `FyNeg` | Yield point in each direction. `dy` comes from `yield_points.csv`; `Fy` is interpolated on this backbone, so the yield target lies exactly on the envelope. |

It stops with an error if `yield_points.csv` does not have exactly one row per
storey and direction, if the file's `kUnload` differs from the calculated one
(relative 1e-8), or if a yield drift lies outside the backbone. A folder without
`yield_points.csv` falls back to an older rule: yield is the point with the
largest drop in segment slope up to 1.5 % roof drift.

### `backbone_force_ID2433.m` (function)

`F = backbone_force_ID2433(delta, storey, backbone)` interpolates linearly on
the positive branch when `delta ≥ 0` and on the negative branch otherwise. It
stops with an error outside the backbone range.

### `peak_oriented_initial_state_ID2433.m` (function)

Returns the hysteresis state of one storey before any loading (state version 2):

| Field | Meaning |
| --- | --- |
| `stateVersion` | 2. States saved with an older layout are rejected. |
| `initialized` | 0 until the first evaluation |
| `dPrev`, `FPrev` | Last committed drift and force |
| `lastIncrementDirection` | +1, −1 or 0: sign of the last drift increment, used to detect reversals |
| `mode` | 0 envelope, 1 unload, 2 reload, 3 return (see [6.2](#62-the-four-modes)) |
| `dPeakPos`, `FAtPeakPos`, `dPeakNeg`, `FAtPeakNeg` | Largest drift reached on the envelope in each direction, and its force |
| `hasYieldedPos`, `hasYieldedNeg` | 1 once the envelope has passed the yield drift in that direction |
| `dAnchor`, `FAnchor`, `kPath` | The current straight branch: F = FAnchor + kPath·(d − dAnchor) |
| `dForceZero` | Where the current unloading line reaches F = 0 |
| `dTarget`, `FTarget`, `targetKind`, `targetDirection`, `targetReturnIndex` | The point the current branch is heading for. Kind 1 is a yield point, 2 an envelope peak, 3 a saved reversal. |
| `numberOfReversals`, `reversalHistory` (128×12) | A stack of interrupted branches, one row per open reversal |

### `peak_oriented_step_ID2433.m` (function)

The hysteresis law. See [section 6](#6-the-hysteresis-law-peak_oriented_step_id2433m).

### `story_restoring_forces_ID2433.m` (function)

`[Fstory, newStates] = story_restoring_forces_ID2433(delta, oldStates, backbone)`

1. Checks that there are five drifts and five states.
2. For each storey, checks that the drift lies inside the calibrated range
   (tolerance max(1e-6 mm, 1e-8 × the largest value)). Only round-off at an end
   point is clipped.
3. Calls `peak_oriented_step_ID2433` for each storey.

It never commits the states. The caller decides whether to keep `newStates`.

### `story_restoring_forces_sfun_ID2433.m` (Level-2 MATLAB S-function)

This is the block "Committed peak-oriented hysteresis" inside the subsystem
"Story Restoring Forces".

- **Input:** δ, 5 values in mm, with direct feedthrough. **Output:** Fstory,
  5 values in kN. **Sample time:** continuous.
- **Dialog parameters:** `backbone, hysteresisInitialStates`. Simulink reads
  them from the base workspace when the run starts.
- **CheckParameters:** requires five structures in each parameter, and makes a
  trial call at zero drift to reject an outdated state layout.
- **DWork `committedHysteresisHistory`:** the five storey states packed into
  one vector of (22 scalars + 128×12 history) × 5 = 7790 numbers.
- **Outputs** (every solver evaluation, including minor steps): unpacks the
  committed states, calls `story_restoring_forces_ID2433` and outputs Fstory.
  The stored history is not changed.
- **Update** (once per accepted major step): repeats the evaluation and packs
  the new states into DWork. This is the commit.
- **Why this split:** `ode45` evaluates several trial points in each step and
  can reject a step. If those trials wrote the history, they would record
  reversals that never happened. Committing only at accepted steps keeps the
  history correct.
- A range error is reported again with the simulation time at which it
  happened.

### `simulink_ID2433.slx` (Simulink model)

The active model. See [section 2.2](#22-how-simulink_id2433slx-builds-it).

### `story_restoring_forces_library_ID2433.slx` and `build_story_restoring_forces_library_ID2433.m`

A library containing the same subsystem: Inport → S-function → Outport. The
active model has its own copy and does not link to the library. The build
function refuses to overwrite an existing `.slx`, so delete the file first. If
`backbone` or `hysteresisInitialStates` are missing, it creates them in the base
workspace for the build and removes them afterwards.

---

## 5. Which file feeds which

```
YOU (optional, in the Command Window)
  backboneSet, groundMotionFile, groundMotionScale
        │
        ▼
workspace_ID2433.m
  ├─ Ts, Rs, Ms, Kl → Ks → Cs
  ├─ load_backbone_ID2433(folder)
  │     reads input_data/envelope_points_all_roof_drifts.csv
  │     reads input_data/yield_points.csv
  │     → backbone(1..5)
  └─ peak_oriented_initial_state_ID2433() × 5 → hysteresisInitialStates
        │
        │   (all left in the MATLAB base workspace)
        ▼
excitation_ID2433.m
  └─ load_ground_motion_ID2433(file, scale)
        reads input_data/elCentro.at2 (or your .AT2 file)
        → groundMotion, ag_input, groundMotionEndTime
        │
        ▼
simulink_ID2433.slx   (click Run)
  From Workspace(ag_input) → equation of motion → δ = Ts·x
     └─ subsystem "Story Restoring Forces"
          └─ S-function story_restoring_forces_sfun_ID2433
             (parameters: backbone, hysteresisInitialStates)
               └─ story_restoring_forces_ID2433(δ, committedStates, backbone)
                    └─ peak_oriented_step_ID2433(δ_s, state_s, s, backbone)   for s = 1..5
                         └─ backbone_force_ID2433   (when on the envelope)
  Fstory → Ts'·Fstory → back into the equation of motion
  → out.response (20 channels)
```

Which variable goes where:

| Variable | Made by | Used in `simulink_ID2433.slx` by | Units |
| --- | --- | --- | --- |
| `Ts` | `workspace_ID2433` | Gain `Ts` (x → δ) and Gain `Ts'` (Fstory → floor forces) | – |
| `Rs` | `workspace_ID2433` | Gain `Rs` and Gain `Ms*Rs` | – |
| `Ms` | `workspace_ID2433` | Gain `Ms*Rs` and Gain `Ms^-1` | kN·s²/mm |
| `Cs` | `workspace_ID2433` | Gain `Cs` | kN·s/mm |
| `backbone` | `workspace_ID2433` via `load_backbone_ID2433` | S-function parameter 1 | mm, kN, kN/mm |
| `hysteresisInitialStates` | `workspace_ID2433` via `peak_oriented_initial_state_ID2433` | S-function parameter 2 | – |
| `ag_input` | `excitation_ID2433` via `load_ground_motion_ID2433` | From Workspace block | [s, mm/s²] |
| `groundMotionEndTime` | `excitation_ID2433` | Model stop time | s |
| `groundMotion` | `excitation_ID2433` | Not used by the model; result scripts record which input was used | – |

---

## 6. The hysteresis law (`peak_oriented_step_ID2433.m`)

`[F, newState] = peak_oriented_step_ID2433(delta, oldState, storey, backbone)`
takes one storey from its last committed point to the trial drift `delta` and
returns the force there with the matching trial state.

### 6.1 What kind of model it is

Each storey spring follows a **peak-oriented (Clough-type) hysteresis** built on
its backbone:

- Loading beyond all earlier drifts follows the backbone.
- Unloading is elastic, with a constant slope `kUnload` (the initial backbone
  stiffness).
- After unloading to zero force, reloading heads in a straight line towards the
  largest earlier peak in that direction. If that direction has not yielded yet,
  it heads towards the yield point instead.
- Smaller inner loops are remembered on a stack. When an inner loop closes, the
  response goes back to the branch that the loop interrupted.

There is no strength or stiffness degradation and no pinching: the backbone and
`kUnload` never change during a run. Until either direction yields, the spring
moves back and forth along the backbone without forming loops, so all energy
dissipation before yield comes from Rayleigh damping.

### 6.2 The four modes

| `mode` | Name | Force | Leaves this mode when |
| --- | --- | --- | --- |
| 0 | ENVELOPE | F = backbone(δ) | the drift reverses after a yield (→ UNLOAD) |
| 1 | UNLOAD | straight line through the reversal point with slope `kUnload` | F reaches 0 (→ RELOAD), or the drift reverses (→ RETURN) |
| 2 | RELOAD | straight line from the zero-force point to the target | the target is reached (→ ENVELOPE, or the interrupted branch is restored), or the drift reverses (→ a new nested UNLOAD) |
| 3 | RETURN | the same `kUnload` line, travelled back | the saved reversal point is reached (→ the branch it interrupted is restored), or the drift reverses (→ UNLOAD) |

### 6.3 The rules

1. **First call:** the force comes from the backbone and the mode is ENVELOPE.
2. **Tiny moves:** a drift change smaller than max(1e-6 mm, 1e-8 × |d|) is
   ignored. The last force is returned and the history does not change.
3. **Reversal on the envelope:**
   - If neither direction has yielded, nothing special happens. The spring
     retraces the backbone (nonlinear elastic).
   - If either direction has yielded, the current point is saved on the stack
     and UNLOAD starts with slope `kUnload`. The zero-force point is
     d0 = d_rev − F_rev / kUnload.
4. **Zero force reached during UNLOAD → RELOAD.** The target depends on n, the
   number of open reversals on the stack:
   - **n = 1 (main loop):** the envelope peak in the new direction
     (`dPeakPos`, `FAtPeakPos` or the negative pair) if that direction has
     yielded. Otherwise, its yield point (`dy`, `Fy`).
   - **n ≥ 2 (nested loop):** the previous saved reversal (stack row n − 1).
     Reaching it closes the inner loop.

   The reload slope is FTarget / (dTarget − d0).
5. **Reversal during RELOAD:** exactly at zero force, the spring retraces the
   unloading line (RETURN). Anywhere else, the reload branch is saved on the
   stack and a new UNLOAD starts. This is a nested loop.
6. **Reversal during UNLOAD → RETURN:** the spring goes back up the same line
   towards the reversal point on top of the stack. A reversal during RETURN goes
   back to UNLOAD on the same line.
7. **Target reached:**
   - An envelope peak or a yield point → ENVELOPE, and the stack is cleared.
   - A saved reversal point → the branch saved in that stack row is restored
     (ENVELOPE, RELOAD, …). That row and every row above it are deleted.
8. **Peaks and yield flags:** `dPeakPos` and `dPeakNeg` change only on the
   envelope. `hasYieldedPos` or `hasYieldedNeg` switches on when the envelope
   drift passes `dyPos` or `dyNeg`.
9. **Several events in one call:** one large solver step can reach zero force,
   close two nested loops and arrive on the envelope. The function works through
   them in order, up to 4·128 + 16 events per call.
10. **Trial, then commit:** the function never changes the state it receives. It
    returns a trial state, and the S-function's Update keeps it only when the
    solver accepts the step.

### 6.4 Worked example: Storey 1

Storey 1 has `kUnload` = 42.15 kN/mm, yield points at +43.2 mm / +1717 kN and
−44.4 mm / −1773 kN, and an envelope plateau of about 1955 kN between 74 and
114 mm. The table follows the drift path below. The values were calculated with
the code in this folder, committing every 0.5 mm.

Path: 0 → 30 → 80 → 20 → −60 → −20 → 30, then either
(a) → 10 → 25 → 50 → 80, or (b) → 0 → −70.

| Drift (mm) | F (kN) | Mode after | What happened |
| --- | --- | --- | --- |
| 0 → 30 | 1227 | ENVELOPE | Below yield, on the backbone |
| 80 | 1956 | ENVELOPE | Passed dy+ = 43.2 mm, so `hasYieldedPos` = 1; peak+ = 80 mm |
| 20 | −309 | RELOAD | Reversal at 80 → UNLOAD with slope 42.15. F = 0 at 80 − 1955.5/42.15 = 33.6 mm. The negative side has not yielded, so RELOAD heads for the negative yield point (−44.4, −1773) with slope 1773 / (33.6 + 44.4) = 22.7 kN/mm |
| −60 | −1876 | ENVELOPE | Reached the yield target at −44.4 mm → ENVELOPE; peak− = −60 mm |
| −20 | −190 | UNLOAD | Reversal at −60: −1875.6 + 42.15 × 40 |
| 30 | 932 | RELOAD | F = 0 at −15.5 mm; RELOAD heads for peak+ (80, 1956) with slope 20.5 kN/mm |
| (a) 10 | 89 | UNLOAD, stack 2 | A reversal during RELOAD opens a nested loop: 931.7 − 42.15 × 20 |
| (a) 25 | 721 | RETURN | A reversal during UNLOAD: back up the same line towards (30, 932) |
| (a) 50 | 1341 | RELOAD, stack 1 | Passed 30 mm → inner loop closed → the earlier reload branch is restored, still aimed at (80, 1956) |
| (a) 80 | 1956 | ENVELOPE | Reached peak+ → ENVELOPE; stack cleared |
| (b) 0 | −218 | RELOAD, stack 2 | The nested unload from (30, 932) reaches F = 0 at 7.9 mm. With two open reversals, the target is the older one, (−60, −1876); slope 27.6 kN/mm |
| (b) −70 | −1934 | ENVELOPE | Reached (−60, −1876) → its saved branch (the envelope) is restored, and the spring continues along the backbone |

Path (a) shows the loop memory: the inner loop between 10 and 30 mm does not
change where the main reload branch is heading.

### 6.5 Tolerances and limits

- **Displacement tolerance:** max(1e-6 mm, 1e-8 × the largest |value|
  compared).
- **Reversal stack:** 128 open reversals per storey. More than that stops the
  run with `ID2433:HistoryOverflow`. To allow more, enlarge `reversalHistory` in
  `peak_oriented_initial_state_ID2433.m` and rerun `workspace_ID2433`.
- **Backbone range:** a drift outside the calibrated range stops the run with
  `ID2433:BackboneRange`.

---

## 7. Errors you may see

| Error | Cause | What to do |
| --- | --- | --- |
| `ID2433:BackboneRange` | A storey drift went beyond its calibrated backbone. The message gives the storey, the drift and the time. | Lower the scale, or use a backbone set with a longer envelope. The model does not extrapolate. |
| `ID2433:YieldPoints` | `yield_points.csv` does not match the envelope: `kUnload` differs, a row is missing, or a yield drift lies outside the backbone. | Rerun `../python_scripts/build_hybrid_backbone_ID2433.py`, or the builder of that set. |
| `ID2433:StateVersion`, `ID2433:SfunInitialStates`, `ID2433:SfunHistorySize` | `hysteresisInitialStates` is missing or uses an old layout. | Rerun `workspace_ID2433`. |
| `ID2433:RecordFile`, `ID2433:RecordHeader`, `ID2433:RecordUnits`, `ID2433:RecordData` | The record path is wrong, the header has no `NPTS`/`DT`, the units are not g, or the sample count is wrong. | Check the full path and the file format ([3.4](#34-ground-motion)). |
| `ID2433:HistoryOverflow` | More than 128 open nested reversals in one storey. | Enlarge the stack ([6.5](#65-tolerances-and-limits)). |
| Simulink cannot find `ag_input`, `Ms`, `backbone`, `groundMotionEndTime`, … | The scripts were not run before **Run**. | Run `workspace_ID2433` and `excitation_ID2433`. |

---

## 8. Rules to keep

- **Do not add `Ks·x` as a parallel spring.** The storey springs already supply
  all of the stiffness through `Ts'·Fstory`. `Kl` and `Ks` only set the damping.
- **Keep the trial/commit split.** If you call the hysteresis functions from your
  own code, evaluate every trial from the committed state and keep `newState`
  only for accepted steps.
- **Backbone and yield files belong together.** After changing an envelope,
  regenerate `yield_points.csv`.
- **Workspace variables persist.** Clear `backboneSet`, `groundMotionFile` and
  `groundMotionScale` to return to the defaults.
- **Rerun the scripts after changing an input.** Simulink reads the parameter
  values when the run starts.

### Related files outside this folder

- `../replay_and_tests/run_nltha_my_run_ID2433.m`: one command that runs the
  model for a record and scale and compares it with the intermediate-fidelity
  reference.
- `../replay_and_tests/show_latest_simulink_results_ID2433.m`: plots and saves
  `out.response` after a Run-button run.
- `../replay_and_tests/test_peak_oriented_ID2433.m`: tests of the hysteresis law.
- `../python_scripts/build_hybrid_backbone_ID2433.py`,
  `build_input_data_sets_ID2433.py` and `build_storey_targeted_backbone_ID2433.py`:
  build the backbone folders.
- `../README.md`: project-level history and results.
