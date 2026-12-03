# Peak-oriented storey force update

This implements the direct-envelope, non-degrading rules agreed for ID2433.
It remains one aggregate spring per storey. It is not a newly calibrated
three-spring reproduction of the paper, and it adds no cumulative cyclic
strength loss, stiffness damage or pinching.

## Loading rules

1. First loading follows the supplied positive or negative backbone.
2. Before either existing yield threshold is reached, reversal retraces that
   backbone. The supplied near-linear points are preserved, so this is a
   reversible piecewise curve rather than a refitted single elastic line.
3. After yielding, reversal unloads with `backbone(s).kUnload` from the actual
   reversal `(dR, FR)`. Force zero occurs at `dZero = dR - FR/kUnload`.
4. Reversing before force zero retraces that same elastic line to `(dR, FR)`.
   Reversing again before reaching `(dR, FR)` travels back down the same line.
5. At force zero, reloading begins at `(dZero, 0)`. An existing unresolved
   interior reversal has priority as the return target. Otherwise, the target
   is the directional envelope displacement peak, with the existing yield
   point as fallback for a side that has not yet yielded.
6. Reversal on a reload branch starts new elastic unloading and saves the
   interrupted branch. Closing an inner loop restores that branch, including
   its slope and target. It does not falsely jump to the backbone.
7. Reaching an envelope target resumes the backbone, including its existing
   plateau and post-capping softening. Interior points never overwrite global
   envelope peaks. Large increments process all crossed branch events.

Modes are 0 envelope, 1 unloading, 2 reloading and 3 elastic return. A fixed
128-row stack retains interrupted branches. Completed loops are removed.
Stack exhaustion raises `ID2433:HistoryOverflow`; history is never discarded
silently. To enlarge it, change the fixed size in the initializer and reset
all states. Movement below `max(1e-6, 1e-8*displacementScale)` mm is held against
the last accepted displacement to avoid spurious numerical reversals.

## MATLAB use

Run `workspace_ID2433` from the `model_and_hysteresis` folder (or add that folder to the MATLAB path). It now creates
`hysteresisInitialStates` as well as the original mass, damping and backbone
parameters. Reset history at the beginning of every new independent record.
Old saved states cannot be reused with the new state schema.

```matlab
workspace_ID2433
states = hysteresisInitialStates;
% x is a column of floor displacements relative to ground, in mm.
delta = Ts*x;
[Fstory, trialStates] = story_restoring_forces_ID2433(delta, states, backbone);
Ffloor = Ts'*Fstory;  % kN
% After the integration step is accepted:
states = trialStates;
```

The original single-storey interface is unchanged:

```matlab
[F, trialState] = peak_oriented_step_ID2433(delta, state, storey, backbone);
```

State is passed explicitly; there are no persistent variables or shared
storey histories. For iterative or variable-step NLTHA, evaluate every trial
from the same last committed state and commit only the accepted step. Do not
commit inside continuous-solver trial evaluations. With discrete Simulink
execution, use explicit state updated at the chosen sample time; check time
step convergence. Fixed history storage alone is not verification of MATLAB
Function block compilation, bus setup or complete model integration.

The subsequent single-cycle loading update populates `simulink_ID2433.slx`
with a quasi-static roof-controlled five-story model. See
`results/single_cycle_comparison/README.md` for its comparison and convergence
limits. It does not build or validate an earthquake-response model.

## Checks

```matlab
addpath('../model_and_hysteresis','../replay_and_tests') % when Current Folder is docs
results = runtests('test_peak_oriented_ID2433.m');
assertSuccess(results)
```

Tests cover both loading signs, pre-yield retracing, exact-zero reversals,
elastic returns, nested reload reversals, return to interior parents,
stored peaks, large increments, all five story backbones, irregular histories,
time subdivision, force continuity, loop work, separate story states,
repeatable trial evaluations, calibration range and explicit stack overflow.

The existing calibrated range is retained; 115 mm is not a displacement cap.
For Story 1 it extends to +335.258 mm and -294.630 mm. No extrapolation or
clipping is introduced. These checks establish behavior of the specified
constitutive rules; agreement with the high-fidelity cyclic histories and
full NLTHA still requires calibration/response validation.
