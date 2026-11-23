"""Coupled-storey test version of the ID2433 Python ROM (copy of python_rom/rom_id2433.py).

TEST FOLDER. python_rom/ (the validated port of the Simulink model) is not
changed. This copy adds storey coupling from the frame's condensed lateral
stiffness K_c (frame_condensed_K.csv, condense_frame_stiffness_ID2433.py),
following Patsialis & Taflanidis (2020), Eng. Struct. 209:110135.

--coupling none      the original ROM, unchanged (regression check)
--coupling resrom    "modified Res-ROM", paper Eq. (B.4):
                         R(x) = K_c Ts^-1 e,   e_i = F_i(delta_i) / k0_i
                     e_i is the storey's "equivalent drift": its peak-oriented
                     spring force divided by its initial stiffness k0_i. While
                     every storey is elastic e = delta and R = K_c x, so the
                     linear response equals the frame's (all five periods).
                     When storey i yields, e_i < delta_i and every force that
                     storey i feeds into (including the coupling to other floors)
                     softens with it, so the storey strength is not counted twice.
                     With K_c replaced by Ts' diag(k0) Ts it reduces exactly
                     to the original ROM.
--coupling additive  the earlier quick test: R = Ts' F + (K_c - Ts' diag(k0) Ts) x,
                     coupling kept elastic forever (over-strong at large drift)

With coupling, damping is Rayleigh 5 % on modes 1 and 2 of K_c (the same rule
the ROM applies to its own Kl), and response.csv's story force columns hold
the storey shear V = Ts^-T R (kN), not the spring force.

Original description follows.

The model is the one simulink_ID2433.slx solves:

    Ms * x'' + Cs * x' + Ts' * Fstory(Ts * x) = -Ms * Rs * ag(t)

x      floor displacements relative to the ground (mm), floor 1 ... roof
Ts     storey transformation, delta = Ts * x = interstorey displacements (mm)
Fstory five independent peak-oriented hysteretic storey springs (kN), each on
       its own backbone (load_backbone_ID2433.m + peak_oriented_step_ID2433.m)
Ms, Cs floor masses (kN s^2/mm) and Rayleigh damping (5 % on modes 1 and 2 of
       the reference stiffness Kl), exactly as workspace_ID2433.m builds them
ag     ground acceleration (mm/s^2), linearly interpolated between the record
       samples, zero at t = 0 (load_ground_motion_ID2433.m)

Every MATLAB routine is ported one to one (same branches, same tolerances,
same errors). The one deliberate difference is the time integrator: Simulink
uses ode45 (variable step, RelTol 1e-6, MaxStep 2 ms) and commits the
hysteresis history at every accepted major step; this file uses the explicit
central-difference method with a fixed step (default 2 ms, the Simulink
maximum step) and commits the history at every step. The restoring force is
explicit in that method, so no tangent stiffness or Newton iteration is
needed. validate_python_rom_ID2433.py measures the difference against the
stored Simulink runs.

Typical use:

    from rom_id2433 import load_backbone, read_ground_motion, simulate, write_run
    backbone = load_backbone("input_data")
    gm = read_ground_motion("RSN953_NORTHR_MUL009.AT2", scale=1.0)
    result = simulate(backbone, gm)
    folder = write_run(run_folder_name(gm, "input_data"), result, gm, "input_data")
    compare_with_reference(folder, gm, "input_data")

or from the command line (see main()):

    python python_rom_coupled/rom_id2433_coupled.py --record RSN953_NORTHR_MUL009.AT2
        --set storey_targeted_patterns --coupling resrom

Results: results/python/<record>_scale_<s>/rom_<set>_coupled_<mode>/
(rom_hybrid_coupled_<mode> for 'input_data'; 'none' too, so python_rom's own
runs are never overwritten), each with comparison/ against the OpenSees reference in
results/simulink/<record>_scale_<s>/reference_opensees/.

Units: mm, kN, s; kN s^2/mm for mass; mm/s^2 for acceleration.
"""

import argparse
import bisect
import hashlib
import json
import math
import re
import subprocess
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]          # reduced_order_model_ID2433
MODEL_DIR = ROOT / "model_and_hysteresis_simulink"
GROUND_MOTION_DIR = ROOT.parent / "ground_motions"   # shared record folder of the project
RESULTS = ROOT / "results" / "python"               # Python ROM runs, one folder per record
SIMULINK_RESULTS = ROOT / "results" / "simulink"    # Simulink runs and OpenSees references
COMPARE_SCRIPT = ROOT / "python_scripts" / "compare_workspace_nltha_to_intermediate_ID2433.py"

# ---- Structural constants, copied from workspace_ID2433.m ----------------------
# First-mode floor displacements of the frame (floor 1 ... roof) and its
# fundamental circular frequency; Kl is derived from them (reference_stiffness).
MODE_DISPLACEMENT = (0.28719683044215755, 0.5968428503937552, 0.873590202676474,
                     1.1087369305572676, 1.2445449715120325)
OMEGA_HF1 = 3.421                                    # rad/s
FLOOR_MASS = (0.259954968, 0.258357112, 0.258357112, 0.256791744, 0.256791744)
DAMPING_RATIOS = (0.05, 0.05)                        # modes 1 and 2
G_MM_S2 = 9810.0                                     # g in mm/s^2 (the MATLAB reader)
NUMBER_OF_STOREYS = 5
# Reversal-stack capacity of one storey (peak_oriented_initial_state_ID2433.m).
HISTORY_CAPACITY = 128
# Column names of the envelope CSV.
DISPLACEMENT = "interstory_disp_rel_gravity_mm"
FORCE = "story_restoring_force"
# Condensed frame stiffness (condense_frame_stiffness_ID2433.py) and coupling modes.
CONDENSED_K_FILE = Path(__file__).resolve().parent / "frame_condensed_K.csv"
# Backbone sets that exist only in this test folder (calibrate_resrom_backbones_ID2433.py).
TEST_BACKBONE_DIR = Path(__file__).resolve().parent / "backbone_sets"
COUPLING_MODES = ("none", "resrom", "additive")


class BackboneRangeError(RuntimeError):
    """A storey trial displacement left its calibrated backbone (ID2433:BackboneRange)."""

    def __init__(self, storey, trial_mm, lower_mm, upper_mm):
        """Store which storey left which range.

        PURPOSE:     Carry the failure details to the integrator.
        INPUTS:      storey - int 1-5; trial_mm, lower_mm, upper_mm - float, mm.
        PROCESS:     Formats the same text as story_restoring_forces_ID2433.m.
        OUTPUTS:     the exception object (attributes storey, trial_mm, ...).
        ASSUMPTIONS: none.
        """
        super().__init__(f"Storey {storey} trial displacement {trial_mm:.17g} mm is outside "
                         f"the calibrated range [{lower_mm:.17g}, {upper_mm:.17g}] mm.")
        self.storey, self.trial_mm = storey, trial_mm
        self.lower_mm, self.upper_mm = lower_mm, upper_mm


class HysteresisError(RuntimeError):
    """Any other inconsistency the MATLAB hysteresis routine would raise."""


# =============================================================================
# BACKBONE (load_backbone_ID2433.m, backbone_force_ID2433.m)
# =============================================================================

@dataclass
class Backbone:
    """One storey's monotonic backbone, unloading stiffness and yield points.

    d_pos/f_pos start at (0, 0) and rise to the positive end; d_neg/f_neg rise
    from the negative end to (0, 0) (mm, kN). k_unload in kN/mm; dy/fy are
    the first-yield points used as the first reload target on a side.
    """
    d_pos: list
    f_pos: list
    d_neg: list
    f_neg: list
    k_unload: float
    dy_pos: float
    fy_pos: float
    dy_neg: float
    fy_neg: float

    def force(self, delta):
        """Backbone force at displacement delta (backbone_force_ID2433.m).

        PURPOSE:     Piecewise-linear monotonic envelope force.
        INPUTS:      delta - float, interstorey displacement (mm).
        PROCESS:     Positive branch for delta >= 0, negative otherwise; linear
                     interpolation between the two bracketing points (bisect).
        OUTPUTS:     float, restoring force (kN).
        ASSUMPTIONS: Raises HysteresisError outside the branch (the caller
                     checks the calibrated range first).
        """
        if delta >= 0.0:
            d, f = self.d_pos, self.f_pos
        else:
            d, f = self.d_neg, self.f_neg
        if delta < d[0] or delta > d[-1]:
            raise HysteresisError("Displacement is outside the calibrated backbone range.")
        i = min(max(bisect.bisect_right(d, delta) - 1, 0), len(d) - 2)
        return f[i] + (f[i + 1] - f[i]) * (delta - d[i]) / (d[i + 1] - d[i])


def backbone_folder(backbone_set):
    """Folder of a backbone set, as workspace_ID2433.m resolves it.

    PURPOSE:     Map a set name to its folder.
    INPUTS:      backbone_set - str, 'input_data', a folder in input_data_sets/,
                 or a test set in python_rom_coupled/backbone_sets/.
    PROCESS:     'input_data' -> model_and_hysteresis_simulink/input_data; a name found
                 in TEST_BACKBONE_DIR -> that folder (test sets of this copy,
                 e.g. the resrom-calibrated ones); otherwise
                 model_and_hysteresis_simulink/input_data_sets/<set>.
    OUTPUTS:     Path.
    ASSUMPTIONS: Raises FileNotFoundError if the envelope CSV is missing.
    """
    if (TEST_BACKBONE_DIR / backbone_set).is_dir():
        folder = TEST_BACKBONE_DIR / backbone_set
    else:
        folder = MODEL_DIR / "input_data" if backbone_set == "input_data" else \
            MODEL_DIR / "input_data_sets" / backbone_set
    if not (folder / "envelope_points_all_roof_drifts.csv").is_file():
        raise FileNotFoundError(f"Backbone set not found: {folder}")
    return folder


def initial_stiffness(positive, negative):
    """One initial stiffness per storey through the origin (initialBackboneStiffness).

    PURPOSE:     kUnload, the elastic unloading stiffness of the storey.
    INPUTS:      positive, negative - DataFrames of one storey's envelope rows.
    PROCESS:     First three rows of each branch by target_abs_drift (stable
                 sort); least-squares line through the origin,
                 k = sum(d F) / sum(d^2).
    OUTPUTS:     float, kN/mm.
    ASSUMPTIONS: Each branch has at least three rows.
    """
    p = positive.sort_values("target_abs_drift", kind="stable").head(3)
    n = negative.sort_values("target_abs_drift", kind="stable").head(3)
    d = np.r_[p[DISPLACEMENT].to_numpy(), n[DISPLACEMENT].to_numpy()]
    f = np.r_[p[FORCE].to_numpy(), n[FORCE].to_numpy()]
    # INPUT:      d (mm), f (kN), six points
    # OPERATION:  vectorised sums of d*f and d*d
    # OUTPUT:     scalar stiffness
    # STOPS WHEN: all six points are summed
    return float(np.sum(d * f) / np.sum(d * d))  # main update: kUnload


def slope_drop_yield(branch, direction_sign):
    """Yield point at the largest stiffness drop through 1.5 % (backboneYieldPoint).

    PURPOSE:     Fallback yield rule for folders without yield_points.csv.
    INPUTS:      branch - DataFrame of one storey/direction; direction_sign - +1/-1.
    PROCESS:     Rows up to target_abs_drift 0.015, |d| and |F| with the origin,
                 segment stiffnesses, first largest reduction between
                 consecutive segments; the shared point is the yield point.
    OUTPUTS:     (dy, Fy) floats, signed (mm, kN).
    ASSUMPTIONS: Needs at least five levels; raises HysteresisError otherwise.
    """
    b = branch.sort_values("target_abs_drift", kind="stable")
    b = b[b.target_abs_drift <= 0.015]
    if len(b) < 5:
        raise HysteresisError("At least five envelope levels through 1.5% are required.")
    d = np.r_[0.0, np.abs(b[DISPLACEMENT].to_numpy())]
    f = np.r_[0.0, np.abs(b[FORCE].to_numpy())]
    # INPUT:      d, f - magnitudes with the origin
    # OPERATION:  vectorised segment slopes and their consecutive reductions
    # OUTPUT:     reduction - one value per interior point
    # STOPS WHEN: every segment pair is compared
    slope = np.diff(f) / np.diff(d)
    reduction = slope[:-1] - slope[1:]  # main update: stiffness drops
    i = int(np.argmax(reduction))
    if reduction[i] <= 0:
        raise HysteresisError("No initial stiffness-reduction point was found.")
    return direction_sign * d[i + 1], direction_sign * f[i + 1]


def load_backbone(backbone_set="input_data"):
    """Five storey backbones of a set (load_backbone_ID2433.m).

    PURPOSE:     Read the envelope and yield points into Backbone objects.
    INPUTS:      backbone_set - str, set name (see backbone_folder) or a Path.
    PROCESS:     Per storey: kUnload from the three smallest levels of each
                 branch; branches sorted by displacement with (0, 0) added;
                 yield points from yield_points.csv (kUnload must match within
                 1e-8, dy inside the branch, Fy read from the branch) or the
                 slope-drop rule when the file is absent.
    OUTPUTS:     list of 5 Backbone, storey 1 first.
    ASSUMPTIONS: Raises HysteresisError on a stale or inconsistent yield file.
    """
    folder = Path(backbone_set) if isinstance(backbone_set, Path) else backbone_folder(backbone_set)
    envelope = pd.read_csv(folder / "envelope_points_all_roof_drifts.csv")
    yield_file = folder / "yield_points.csv"
    yields = pd.read_csv(yield_file) if yield_file.is_file() else None
    direction = envelope.direction.astype(str).str.lower()
    storeys = []
    # INPUT:      envelope rows of storeys 1-5
    # OPERATION:  build one storey's Backbone
    # OUTPUT:     storeys - list of Backbone
    # STOPS WHEN: storey 5 is built
    for s in range(1, NUMBER_OF_STOREYS + 1):
        pos = envelope[(envelope.story == s) & (direction == "positive")]
        neg = envelope[(envelope.story == s) & (direction == "negative")]
        k = initial_stiffness(pos, neg)
        pos_sorted = pos.sort_values(DISPLACEMENT, kind="stable")
        neg_sorted = neg.sort_values(DISPLACEMENT, kind="stable")
        d_pos = [0.0] + pos_sorted[DISPLACEMENT].tolist()
        f_pos = [0.0] + pos_sorted[FORCE].tolist()
        d_neg = neg_sorted[DISPLACEMENT].tolist() + [0.0]
        f_neg = neg_sorted[FORCE].tolist() + [0.0]
        if yields is None:
            dy_p, fy_p = slope_drop_yield(pos, 1.0)
            dy_n, fy_n = slope_drop_yield(neg, -1.0)
        else:
            dy_p, fy_p = explicit_yield(yields, s, "positive", k, d_pos, f_pos)
            dy_n, fy_n = explicit_yield(yields, s, "negative", k, d_neg, f_neg)
        storeys.append(Backbone(d_pos, f_pos, d_neg, f_neg, k, dy_p, fy_p, dy_n, fy_n))  # main update
    return storeys


def explicit_yield(yields, storey, direction, k_unload, d, f):
    """Yield point of one storey/direction from yield_points.csv (explicitYieldPoint).

    PURPOSE:     First-yield displacement; force read from the branch so the
                 yield target lies exactly on the envelope.
    INPUTS:      yields - DataFrame of yield_points.csv; storey - int;
                 direction - 'positive'/'negative'; k_unload - kN/mm;
                 d, f - the branch (lists, mm and kN, ascending d).
    PROCESS:     Exactly one row; its kUnload equal to k_unload within 1e-8
                 relative; dy strictly inside the branch; Fy = interp(d, f, dy).
    OUTPUTS:     (dy, Fy) floats.
    ASSUMPTIONS: Raises HysteresisError on any violation.
    """
    row = yields[(yields.story == storey) &
                 (yields.direction.astype(str).str.lower() == direction)]
    if len(row) != 1:
        raise HysteresisError(f"yield_points.csv needs exactly one {direction} row for Story {storey}.")
    row = row.iloc[0]
    if abs(row.kUnload_kN_per_mm - k_unload) > 1e-8 * k_unload:
        raise HysteresisError(f"Story {storey} yield points were derived with kUnload = "
                              f"{row.kUnload_kN_per_mm:.10g} but the envelope gives {k_unload:.10g}.")
    dy = float(row.dy_mm)
    inside = (0 < dy < d[-1]) if direction == "positive" else (d[0] < dy < 0)
    if not inside:
        raise HysteresisError(f"Story {storey} {direction} yield {dy:.6g} mm lies outside its backbone.")
    return dy, float(np.interp(dy, d, f))


# =============================================================================
# PEAK-ORIENTED HYSTERESIS (peak_oriented_step_ID2433.m)
# =============================================================================

def _tol(a, b):
    """Displacement comparison tolerance (displacementTolerance).

    PURPOSE:     Stable equality tests at small and large displacements.
    INPUTS:      a, b - float, displacements (mm).
    PROCESS:     max(1e-6 mm, 1e-8 * max(1, |a|, |b|)).
    OUTPUTS:     float, mm.
    ASSUMPTIONS: none.
    """
    return max(1e-6, 1e-8 * max(1.0, abs(a), abs(b)))


def _sign(value):
    """MATLAB sign() of a scalar.

    PURPOSE:     Direction of an increment or displacement.
    INPUTS:      value - float.
    PROCESS:     (value > 0) - (value < 0).
    OUTPUTS:     int, -1, 0 or +1.
    ASSUMPTIONS: NaN gives 0.
    """
    return (value > 0) - (value < 0)


class PeakOrientedStorey:
    """History of one storey spring (state schema version 2), advanced in place.

    Modes: 0 envelope, 1 elastic unloading, 2 peak-oriented reloading,
    3 elastic return to the reversal that started unloading.
    target_kind: 0 none, 1 yield fallback, 2 envelope peak, 3 inner return.
    history: stack of 12-tuples, the interrupted branch at each reversal:
    (d, F, mode, d_anchor, F_anchor, k_path, d_force_zero, d_target, F_target,
     target_direction, target_kind, target_return_index); indices are 1-based
    like the MATLAB rows.

    advance(delta) is peak_oriented_step_ID2433 followed by a commit. An
    integrator that needs trial evaluations (several per step) must call
    copy() and advance the copy.
    """
    __slots__ = ("b", "initialized", "d_prev", "f_prev", "last_dir", "mode",
                 "d_peak_pos", "f_peak_pos", "d_peak_neg", "f_peak_neg",
                 "yielded_pos", "yielded_neg", "d_anchor", "f_anchor", "k_path",
                 "d_force_zero", "d_target", "f_target", "target_dir",
                 "target_kind", "target_return_index", "history")

    def __init__(self, backbone):
        """Fresh, unloaded history (peak_oriented_initial_state_ID2433.m).

        PURPOSE:     Start a storey from the undamaged state.
        INPUTS:      backbone - Backbone of this storey.
        PROCESS:     All scalars zero/NaN, empty reversal stack.
        OUTPUTS:     the object.
        ASSUMPTIONS: none.
        """
        self.b = backbone
        self.initialized = False
        self.d_prev = self.f_prev = 0.0
        self.last_dir = 0
        self.mode = 0
        self.d_peak_pos = self.f_peak_pos = self.d_peak_neg = self.f_peak_neg = 0.0
        self.yielded_pos = self.yielded_neg = False
        self.d_anchor = self.f_anchor = self.k_path = 0.0
        self.d_force_zero = self.d_target = self.f_target = math.nan
        self.target_dir = self.target_kind = self.target_return_index = 0
        self.history = []

    def copy(self):
        """Independent copy (for trial evaluations that must not commit).

        PURPOSE:     Trial/commit support for multi-stage integrators.
        INPUTS:      none.
        PROCESS:     Copies every slot; the history list is copied (its tuples
                     are immutable); the backbone is shared.
        OUTPUTS:     PeakOrientedStorey.
        ASSUMPTIONS: none.
        """
        twin = PeakOrientedStorey.__new__(PeakOrientedStorey)
        # INPUT:      __slots__ - attribute names
        # OPERATION:  copy one attribute
        # OUTPUT:     twin with the same state
        # STOPS WHEN: every slot is copied
        for name in self.__slots__:
            setattr(twin, name, getattr(self, name))  # main update: one slot
        twin.history = list(self.history)
        return twin

    def advance(self, delta):
        """Move the storey to delta along the hysteresis rules and commit.

        PURPOSE:     Restoring force at the new displacement.
        INPUTS:      delta - float, interstorey displacement (mm), inside the
                     calibrated range (the caller checks and snaps it).
        PROCESS:     peak_oriented_step_ID2433.m: initialise on the envelope;
                     ignore increments within tolerance; detect one external
                     reversal and switch branch; then march through every
                     internal event (force zero, nested-loop closure, envelope
                     target) until delta lies on the active branch.
        OUTPUTS:     float, restoring force (kN).
        ASSUMPTIONS: Raises HysteresisError where the MATLAB routine errors.
        """
        b = self.b
        if not math.isfinite(delta):
            raise HysteresisError("delta must be finite, real and scalar.")
        if delta < b.d_neg[0] or delta > b.d_pos[-1]:
            raise HysteresisError("Displacement is outside the calibrated backbone range.")
        if not self.initialized:
            force = b.force(delta)
            self._enter_envelope(delta, force, _sign(delta))
            return force
        increment = delta - self.d_prev
        if abs(increment) <= _tol(delta, self.d_prev):
            return self.f_prev          # accumulate tiny moves; no new reversal
        direction = 1 if increment > 0 else -1

        if self.last_dir != 0 and direction != self.last_dir:
            if self.mode == 0:
                if self.yielded_pos or self.yielded_neg:
                    self._start_unloading(direction)
            elif self.mode == 1:
                self._start_elastic_return(direction)
            elif self.mode == 2:
                if abs(self.f_prev) <= b.k_unload * _tol(self.d_prev, self.d_anchor):
                    self._start_elastic_return(direction)
                else:
                    self._start_unloading(direction)
            elif self.mode == 3:
                self.mode = 1
                self.d_target = self.f_target = math.nan
                self.target_kind = self.target_return_index = self.target_dir = 0
            else:
                raise HysteresisError("Unknown state.mode.")
        self.last_dir = direction

        # INPUT:      the active branch and its next event; delta (mm)
        # OPERATION:  either finish on the active branch, or pass one event
        #             (force zero, loop closure, envelope target) and continue
        # OUTPUT:     the force at delta, with the state committed there
        # STOPS WHEN: delta lies on the active branch, or the event budget
        #             (4 * capacity + 16) is used up (an error)
        for _ in range(4 * HISTORY_CAPACITY + 16):
            if self.mode == 0:
                force = b.force(delta)
                self._enter_envelope(delta, force, direction)
                return force
            if self.mode == 1:
                d_event = self.d_force_zero
                if self._event_reached(self.d_prev, delta, d_event, direction):
                    self._start_reload_at_zero(direction)
                    if abs(delta - d_event) <= _tol(delta, d_event):
                        return 0.0
                else:
                    force = self.f_anchor + self.k_path * (delta - self.d_anchor)
                    self.d_prev, self.f_prev, self.last_dir = delta, force, direction  # main update
                    return force
            elif self.mode in (2, 3):
                d_event = self.d_target
                if self._event_reached(self.d_prev, delta, d_event, direction):
                    force = self.f_target
                    if self.target_kind == 3:
                        self._restore_parent(self.target_return_index, direction)
                    else:
                        self._enter_envelope(d_event, force, direction)
                    if abs(delta - d_event) <= _tol(delta, d_event):
                        return force
                else:
                    force = self.f_anchor + self.k_path * (delta - self.d_anchor)
                    self.d_prev, self.f_prev, self.last_dir = delta, force, direction  # main update
                    return force
            else:
                raise HysteresisError("Unknown state.mode.")
        raise HysteresisError("Internal event limit exceeded; check history.")

    def _start_unloading(self, direction):
        """Save the interrupted branch and start an elastic unloading line (startUnloading).

        PURPOSE:     Begin unloading at a reversal.
        INPUTS:      direction - int, +1/-1, the new increment direction.
        PROCESS:     The new direction must move the force toward zero; push
                     the branch onto the stack; mode 1 with slope kUnload
                     through (d_prev, f_prev); its force-zero point is next.
        OUTPUTS:     None (state updated).
        ASSUMPTIONS: Raises on a wrong direction or a full stack.
        """
        b = self.b
        if direction * self.f_prev > b.k_unload * _tol(self.d_prev, self.d_prev):
            raise HysteresisError("New unloading must move the current force toward zero.")
        if len(self.history) >= HISTORY_CAPACITY:
            raise HysteresisError("Reversal stack is full.")
        self.history.append((self.d_prev, self.f_prev, self.mode, self.d_anchor,
                             self.f_anchor, self.k_path, self.d_force_zero,
                             self.d_target, self.f_target, self.target_dir,
                             self.target_kind, self.target_return_index))
        self.mode = 1
        self.d_anchor, self.f_anchor = self.d_prev, self.f_prev
        self.k_path = b.k_unload
        self.d_force_zero = self.d_anchor - self.f_anchor / b.k_unload
        self.d_target = self.f_target = math.nan
        self.target_dir = self.target_kind = self.target_return_index = 0
        self.last_dir = direction

    def _start_elastic_return(self, direction):
        """Retrace the unloading line toward the last saved reversal (startElasticReturn).

        PURPOSE:     Mode 3 after a reversal during unloading.
        INPUTS:      direction - int, +1/-1.
        PROCESS:     Anchor and target = top of the stack; slope kUnload;
                     target kind 3 with the stack index.
        OUTPUTS:     None (state updated).
        ASSUMPTIONS: Raises if the stack is empty or the target lies behind.
        """
        n = len(self.history)
        if n < 1:
            raise HysteresisError("Elastic return has no saved reversal.")
        d_rev, f_rev = self.history[n - 1][0], self.history[n - 1][1]
        self.mode = 3
        self.d_anchor, self.f_anchor = d_rev, f_rev
        self.k_path = self.b.k_unload
        self.d_force_zero = d_rev - f_rev / self.b.k_unload
        self.d_target, self.f_target = d_rev, f_rev
        self.target_dir, self.target_kind, self.target_return_index = direction, 3, n
        self.last_dir = direction
        self._assert_target_ahead(direction)

    def _start_reload_at_zero(self, direction):
        """Accept the force-zero event and start the reloading line (startReloadAtZero).

        PURPOSE:     Mode 2 from the zero-force point.
        INPUTS:      direction - int, +1/-1.
        PROCESS:     Commit (d_force_zero, 0); with >= 2 saved reversals the
                     target is the previous one (nested loop, kind 3),
                     otherwise the directional envelope peak or the first-yield
                     point; slope = F_target / (d_target - d_anchor).
        OUTPUTS:     None (state updated).
        ASSUMPTIONS: Raises if the target is behind, has the wrong sign or
                     gives a non-positive slope.
        """
        self.d_prev, self.f_prev = self.d_force_zero, 0.0
        self.d_anchor, self.f_anchor = self.d_prev, 0.0
        self.last_dir = direction
        n = len(self.history)
        if n >= 2:
            self.target_return_index = n - 1
            self.d_target, self.f_target = self.history[n - 2][0], self.history[n - 2][1]
            self.target_kind = 3
        else:
            self.d_target, self.f_target, self.target_kind = self._directional_target(direction)
            self.target_return_index = 0
        self.target_dir = direction
        self._assert_target_ahead(direction)
        if direction * self.f_target <= 0:
            raise HysteresisError("Reload target must have the loading force sign.")
        self.k_path = self.f_target / (self.d_target - self.d_anchor)
        if not (math.isfinite(self.k_path) and self.k_path > 0):
            raise HysteresisError("Reload stiffness must be finite and positive.")
        self.mode = 2

    def _directional_target(self, direction):
        """Major-loop reload target (selectDirectionalTarget).

        PURPOSE:     Peak-oriented target of a reload toward one side.
        INPUTS:      direction - int, +1/-1.
        PROCESS:     The stored envelope peak of that side if it has yielded
                     (kind 2), otherwise its first-yield point (kind 1).
        OUTPUTS:     (d_target mm, F_target kN, kind int).
        ASSUMPTIONS: none.
        """
        b = self.b
        if direction > 0:
            if self.yielded_pos and self.f_peak_pos > 0:
                return self.d_peak_pos, self.f_peak_pos, 2
            return b.dy_pos, b.fy_pos, 1
        if self.yielded_neg and self.f_peak_neg < 0:
            return self.d_peak_neg, self.f_peak_neg, 2
        return b.dy_neg, b.fy_neg, 1

    def _restore_parent(self, index, direction):
        """Close a nested loop and restore the interrupted branch (restoreParent).

        PURPOSE:     Continue as if the closed child loop had not happened.
        INPUTS:      index - int, 1-based stack row; direction - int, +1/-1.
        PROCESS:     Copy row `index` back into the state and drop that row
                     and every later one; global peaks are kept.
        OUTPUTS:     None (state updated).
        ASSUMPTIONS: Raises if index is outside the active stack.
        """
        if index < 1 or index > len(self.history):
            raise HysteresisError("Saved return point is outside active history.")
        (self.d_prev, self.f_prev, mode, self.d_anchor, self.f_anchor, self.k_path,
         self.d_force_zero, self.d_target, self.f_target, self.target_dir,
         self.target_kind, self.target_return_index) = self.history[index - 1]
        self.mode = int(mode)
        self.last_dir = direction
        del self.history[index - 1:]

    def _enter_envelope(self, delta, force, direction):
        """Accept a backbone point, clear loops, update peaks and yield flags (enterEnvelope).

        PURPOSE:     Mode 0 at (delta, force).
        INPUTS:      delta - mm; force - kN; direction - int, -1/0/+1.
        PROCESS:     Commit the point; clear the stack; a new displacement
                     extreme updates that side's peak; reaching dy sets the
                     side's yield flag.
        OUTPUTS:     None (state updated).
        ASSUMPTIONS: none.
        """
        b = self.b
        self.initialized = True
        self.d_prev, self.f_prev, self.last_dir = delta, force, direction
        self.mode = 0
        self.d_anchor, self.f_anchor, self.k_path = delta, force, 0.0
        self.d_force_zero = self.d_target = self.f_target = math.nan
        self.target_dir = self.target_kind = self.target_return_index = 0
        self.history.clear()
        if delta > self.d_peak_pos:
            self.d_peak_pos, self.f_peak_pos = delta, force
        if delta < self.d_peak_neg:
            self.d_peak_neg, self.f_peak_neg = delta, force
        if delta >= b.dy_pos:
            self.yielded_pos = True
        if delta <= b.dy_neg:
            self.yielded_neg = True

    @staticmethod
    def _event_reached(d_start, d_end, d_event, direction):
        """True if the move d_start -> d_end reaches d_event (eventReached).

        PURPOSE:     Detect an internal event inside one increment.
        INPUTS:      d_start, d_end, d_event - mm; direction - int, +1/-1.
        PROCESS:     Error if the event is behind the start by more than the
                     tolerance; reached if direction*(d_end - d_event) >= -tol.
        OUTPUTS:     bool.
        ASSUMPTIONS: none.
        """
        tol = _tol(d_start, d_end)
        if direction * (d_event - d_start) < -tol:
            raise HysteresisError("Active branch event is behind the current motion.")
        return direction * (d_end - d_event) >= -tol

    def _assert_target_ahead(self, direction):
        """Check that the reload/return target lies ahead (assertTargetAhead).

        PURPOSE:     Reject a target behind the current point.
        INPUTS:      direction - int, +1/-1.
        PROCESS:     direction * (d_target - d_prev) must exceed the tolerance.
        OUTPUTS:     None.
        ASSUMPTIONS: Raises HysteresisError otherwise.
        """
        if direction * (self.d_target - self.d_prev) <= _tol(self.d_prev, self.d_target):
            raise HysteresisError("The return/reload target must lie ahead.")


def storey_forces(delta, storeys, out):
    """Advance all five storeys to delta (story_restoring_forces_ID2433.m).

    PURPOSE:     Restoring force of every storey at one committed displacement.
    INPUTS:      delta - sequence of 5 floats (mm); storeys - list of
                 PeakOrientedStorey; out - preallocated float array (5,).
    PROCESS:     Range check with tolerance max(1e-6, 1e-8 max(1, |d|, |lo|,
                 |hi|)); snap floating-point noise to the end; advance.
    OUTPUTS:     None; out holds the forces (kN).
    ASSUMPTIONS: Raises BackboneRangeError (storey 1-based) beyond a range.
    """
    # INPUT:      delta (mm, 5), storeys
    # OPERATION:  range-check and advance one storey
    # OUTPUT:     out[s] (kN)
    # STOPS WHEN: storey 5, or a range exit
    for s in range(NUMBER_OF_STOREYS):
        st = storeys[s]
        lower, upper = st.b.d_neg[0], st.b.d_pos[-1]
        d = float(delta[s])
        tol = max(1e-6, 1e-8 * max(1.0, abs(d), abs(lower), abs(upper)))
        if d < lower - tol or d > upper + tol:
            raise BackboneRangeError(s + 1, d, lower, upper)
        out[s] = st.advance(min(max(d, lower), upper))  # main update: storey force


# =============================================================================
# STRUCTURAL MATRICES (workspace_ID2433.m)
# =============================================================================

@dataclass
class RomMatrices:
    """Ts, M, C and the reference stiffness of the 5-storey ROM (mm, kN, s)."""
    Ts: np.ndarray
    M: np.ndarray
    C: np.ndarray
    Kl: np.ndarray
    omega: np.ndarray = field(repr=False)


def rom_matrices():
    """Build Ts, Ms, Kl, Ks and Cs exactly as workspace_ID2433.m.

    PURPOSE:     Linear part of the ROM.
    INPUTS:      none (module constants).
    PROCESS:     Kl(i) = w1^2 sum_{j>=i} m_j phi_j / (phi_i - phi_{i-1});
                 Ks = Ts' diag(Kl) Ts; omegas from eig(Ks, Ms); Rayleigh
                 alpha = 2 w1 w2 (z1 w2 - z2 w1)/(w2^2 - w1^2),
                 beta = 2 (z2 w2 - z1 w1)/(w2^2 - w1^2); Cs = alpha Ms + beta Ks.
    OUTPUTS:     RomMatrices.
    ASSUMPTIONS: Ks is used for damping only; the restoring force comes from
                 the storey springs (never add Ks x).
    """
    phi = np.array(MODE_DISPLACEMENT)
    m = np.array(FLOOR_MASS)
    below = np.r_[0.0, phi[:-1]]
    # INPUT:      phi, m, OMEGA_HF1
    # OPERATION:  storey i stiffness from first-mode equilibrium
    # OUTPUT:     Kl (kN/mm, 5)
    # STOPS WHEN: storey 5
    Kl = np.array([OMEGA_HF1 ** 2 * np.sum(m[i:] * phi[i:]) / (phi[i] - below[i])
                   for i in range(NUMBER_OF_STOREYS)])  # main update: Kl
    Ts = np.eye(NUMBER_OF_STOREYS) - np.eye(NUMBER_OF_STOREYS, k=-1)
    M = np.diag(m)
    Ks = Ts.T @ np.diag(Kl) @ Ts
    s = np.diag(1.0 / np.sqrt(m))
    omega = np.sqrt(np.sort(np.linalg.eigvalsh(s @ Ks @ s)))
    w1, w2 = omega[0], omega[1]
    z1, z2 = DAMPING_RATIOS
    alpha = 2 * w1 * w2 * (z1 * w2 - z2 * w1) / (w2 ** 2 - w1 ** 2)
    beta = 2 * (z2 * w2 - z1 * w1) / (w2 ** 2 - w1 ** 2)
    return RomMatrices(Ts=Ts, M=M, C=alpha * M + beta * Ks, Kl=Kl, omega=omega)


@dataclass
class Coupling:
    """How the storey spring forces become floor forces (see the module docstring).

    mode      'none' | 'resrom' | 'additive'
    S         5 x 5 storey-shear map: storey shears V = S @ F (spring forces F)
    K_add     5 x 5 extra linear stiffness on the floor DOFs (kN/mm)
    C         5 x 5 damping matrix to use (kN s/mm)
    Kc        5 x 5 condensed frame stiffness (kN/mm), or None for 'none'
    """
    mode: str
    S: np.ndarray
    K_add: np.ndarray
    C: np.ndarray
    Kc: np.ndarray = None


def load_condensed_stiffness(path=CONDENSED_K_FILE):
    """Read the frame's condensed lateral stiffness K_c.

    PURPOSE:     Linear stiffness of the coupled ROM.
    INPUTS:      path - CSV written by condense_frame_stiffness_ID2433.py.
    PROCESS:     5 x 5 table, rows/columns floor_1 ... floor_5.
    OUTPUTS:     np.ndarray 5 x 5, kN/mm, symmetric.
    ASSUMPTIONS: Raises HysteresisError if missing or not 5 x 5 symmetric.
    """
    if not Path(path).is_file():
        raise HysteresisError(f"{path} is missing; run condense_frame_stiffness_ID2433.py.")
    K = pd.read_csv(path, index_col=0).to_numpy(dtype=float)
    if K.shape != (NUMBER_OF_STOREYS, NUMBER_OF_STOREYS) or not np.allclose(K, K.T):
        raise HysteresisError(f"{path} must hold a symmetric 5 x 5 matrix.")
    return K


def rayleigh_damping(M, K, ratios=DAMPING_RATIOS):
    """Rayleigh damping with the given ratios on modes 1 and 2 of (K, M).

    PURPOSE:     Same damping rule as rom_matrices, for any stiffness.
    INPUTS:      M - mass 5 x 5 (kN s^2/mm); K - stiffness 5 x 5 (kN/mm);
                 ratios - (zeta_1, zeta_2).
    PROCESS:     w1, w2 from eig(K, M); alpha = 2 w1 w2 (z1 w2 - z2 w1)/(w2^2 - w1^2),
                 beta = 2 (z2 w2 - z1 w1)/(w2^2 - w1^2); C = alpha M + beta K.
    OUTPUTS:     C, kN s/mm, 5 x 5.
    ASSUMPTIONS: M diagonal positive, K symmetric positive definite.
    """
    s = np.diag(1.0 / np.sqrt(np.diag(M)))
    w1, w2 = np.sqrt(np.sort(np.linalg.eigvalsh(s @ K @ s)))[:2]
    z1, z2 = ratios
    alpha = 2 * w1 * w2 * (z1 * w2 - z2 * w1) / (w2 ** 2 - w1 ** 2)
    beta = 2 * (z2 * w2 - z1 * w1) / (w2 ** 2 - w1 ** 2)
    return alpha * M + beta * K


def build_coupling(mode, backbone, matrices=None, Kc=None):
    """Matrices that turn spring forces into floor forces for one coupling mode.

    PURPOSE:     One place that defines 'none', 'resrom' and 'additive'.
    INPUTS:      mode - str in COUPLING_MODES; backbone - list of 5 Backbone
                 (k_unload = k0_i, kN/mm); matrices - RomMatrices or None;
                 Kc - 5 x 5 kN/mm or None (read from CONDENSED_K_FILE).
    PROCESS:     k0 = backbone initial stiffnesses, Ts = storey transformation.
                 none:     S = I, K_add = 0, C = ROM Rayleigh (original model).
                 resrom:   storey-space stiffness K_d = Ts^-T K_c Ts^-1;
                           V = K_d e with e = F / k0, so S = K_d diag(1/k0);
                           floor force Ts' V = K_c Ts^-1 e (paper Eq. B.4);
                           K_add = 0; C = Rayleigh 5 % on modes 1-2 of K_c.
                 additive: S = I, K_add = K_c - Ts' diag(k0) Ts,
                           C = Rayleigh 5 % on modes 1-2 of K_c.
    OUTPUTS:     Coupling.
    ASSUMPTIONS: 'resrom' with K_c = Ts' diag(k0) Ts gives S = I (checked in
                 the tests); the linear stiffness of both coupled modes is K_c.
    """
    if mode not in COUPLING_MODES:
        raise ValueError(f"coupling must be one of {COUPLING_MODES}")
    mats = matrices or rom_matrices()
    n = NUMBER_OF_STOREYS
    if mode == "none":
        return Coupling(mode, np.eye(n), np.zeros((n, n)), mats.C)
    Kc = load_condensed_stiffness() if Kc is None else np.asarray(Kc, dtype=float)
    k0 = np.array([b.k_unload for b in backbone])
    C = rayleigh_damping(mats.M, Kc)
    if mode == "resrom":
        Ts_inv = np.linalg.inv(mats.Ts)
        K_d = Ts_inv.T @ Kc @ Ts_inv
        return Coupling(mode, K_d @ np.diag(1.0 / k0), np.zeros((n, n)), C, Kc)
    return Coupling(mode, np.eye(n), Kc - mats.Ts.T @ np.diag(k0) @ mats.Ts, C, Kc)


# =============================================================================
# GROUND MOTION (load_ground_motion_ID2433.m)
# =============================================================================

@dataclass
class GroundMotion:
    """A PEER AT2 record in mm/s^2 with a zero inserted at t = 0."""
    record: str
    record_name: str
    record_sha256: str
    run_tag: str
    scale_factor: float
    record_dt_s: float
    record_npts: int
    record_pga_g: float
    time_s: np.ndarray
    acceleration_mm_s2: np.ndarray

    @property
    def end_time_s(self):
        """Duration of the record input.

        PURPOSE:     Simulation end time.
        INPUTS:      none.
        PROCESS:     Last entry of time_s (npts * dt).
        OUTPUTS:     float, s.
        ASSUMPTIONS: none.
        """
        return float(self.time_s[-1])

    def metadata(self):
        """Record fields for summary.json.

        PURPOSE:     Let a comparison confirm both models saw the same input.
        INPUTS:      none.
        PROCESS:     The fields load_ground_motion_ID2433 copies into the
                     Simulink summary (all but the samples).
        OUTPUTS:     dict (record path, name, SHA-256, run tag, scale, dt,
                     npts, unscaled PGA in g).
        ASSUMPTIONS: none.
        """
        return {"record": self.record, "record_name": self.record_name,
                "record_sha256": self.record_sha256, "run_tag": self.run_tag,
                "scale_factor": self.scale_factor, "record_dt_s": self.record_dt_s,
                "record_npts": self.record_npts, "record_pga_g": self.record_pga_g}


def read_ground_motion(record, scale=1.0):
    """Read a PEER AT2 record in g (load_ground_motion_ID2433.m).

    PURPOSE:     Ground acceleration input of the ROM.
    INPUTS:      record - str/Path, an AT2 file, or a file name in
                 the shared Building ID2433/ground_motions; scale - float > 0.
    PROCESS:     Header 'NPTS = n, DT = dt' (NGA-West2 and the El Centro file);
                 units must be g; samples after the header line, up to an
                 optional '*** End Data'; time = (0..npts) dt; acceleration =
                 [0, a_g] * 9810 * scale; SHA-256 of the file bytes; run tag
                 <name>_scale_<s> ('.' -> 'p').
    OUTPUTS:     GroundMotion.
    ASSUMPTIONS: Raises ValueError on a malformed file.
    """
    path = Path(record)
    if not path.is_file():
        path = GROUND_MOTION_DIR / record
    if not path.is_file():
        raise FileNotFoundError(f"Ground-motion record not found: {record}")
    if not (math.isfinite(scale) and scale > 0):
        raise ValueError("scale must be finite and positive.")
    raw = path.read_bytes()
    text = raw.decode("latin-1")
    header = re.search(r"NPTS\s*=\s*(\d+)\s*,?\s*DT\s*=\s*([\d.Ee+-]+)", text, re.IGNORECASE)
    if header is None:
        raise ValueError(f"{path.stem}: the header must contain NPTS and DT.")
    if not re.search(r"\(g\)|units\s+of\s+g\b", text[:header.start()], re.IGNORECASE):
        raise ValueError(f"{path.stem}: expected acceleration values in g.")
    npts, dt = int(header.group(1)), float(header.group(2))
    line_end = text.find("\n", header.end())
    if line_end < 0:
        raise ValueError(f"{path.stem}: no samples.")
    data = text[line_end + 1:]
    end_marker = re.search(r"\*\*\*\s*End Data", data, re.IGNORECASE)
    if end_marker:
        data = data[:end_marker.start()]
    samples = np.array(data.split(), dtype=float)
    if len(samples) != npts or not np.all(np.isfinite(samples)) or npts < 2 or dt <= 0:
        raise ValueError(f"{path.stem}: sample count or values are invalid.")
    tag = re.sub(r"[^A-Za-z0-9_-]", "_", f"{path.stem}_scale_" + f"{scale:g}".replace(".", "p"))
    return GroundMotion(
        record=str(path.resolve()), record_name=path.stem,
        record_sha256=hashlib.sha256(raw).hexdigest(), run_tag=tag,
        scale_factor=float(scale), record_dt_s=dt, record_npts=npts,
        record_pga_g=float(np.max(np.abs(samples))),
        time_s=np.arange(npts + 1) * dt,
        acceleration_mm_s2=np.r_[0.0, samples] * G_MM_S2 * scale)


# =============================================================================
# TIME INTEGRATION
# =============================================================================

def integration_grid(gm, dt_max=0.002):
    """Integration times and ground input that land on every record sample.

    PURPOSE:     Choose the integration time step so that every sample of the
                 ground-motion record is an integration point, then build the
                 ground acceleration at every integration time.
    INPUTS:      gm - GroundMotion (read_ground_motion): time_s (s, shape
                 (npts + 1,), uniform spacing record_dt_s, starting at 0) and
                 acceleration_mm_s2 (mm/s^2, same shape);
                 dt_max - float > 0, largest allowed time step (s).
    PROCESS:     1) m = ceil(record_dt / dt_max) sub-steps per record interval
                    (1e-9 tolerance so 0.01 / 0.002 gives exactly 5);
                 2) dt = record_dt / m, the largest step <= dt_max that divides
                    the record step exactly;
                 3) step j lies in record interval i = j // m at sub-step
                    r = j % m; time t = i * record_dt + r * dt;
                 4) ag = (1 - r/m) a[i] + (r/m) a[i+1] (linear interpolation,
                    as the From Workspace block), so at r = 0 ag is the record
                    sample itself, with no round-off from searching the times.
    OUTPUTS:     (t, ag, dt): t - integration times (s), shape (npts * m + 1,),
                 ending exactly at gm.end_time_s; ag - ground acceleration
                 (mm/s^2), same shape; dt - integration step (s), float.
    ASSUMPTIONS: uniform record sampling (true for PEER AT2 files). Records
                 sampled at 0.01 s or 0.02 s give dt = 0.002 s exactly, the
                 same grid as before this function existed; 0.005 s records
                 give dt = 0.005/3 s and 0.0039 s records 0.00195 s.
                 Simulink keeps its own MaxStep of 2 ms, so for 0.005 s and
                 0.0039 s records this grid is not the Simulink one.
                 Same function as rom_id2433.integration_grid.
    """
    rec_dt = gm.record_dt_s
    a = gm.acceleration_mm_s2
    m = int(math.ceil(rec_dt / dt_max - 1e-9))
    dt = rec_dt / m
    n_steps = (a.size - 1) * m
    i, r = np.divmod(np.arange(n_steps + 1), m)   # record interval, sub-step
    frac = r / m                                  # position inside the interval, 0..1
    i_next = np.minimum(i + 1, a.size - 1)        # last point (r = 0) uses a[-1] only
    t = i * rec_dt + r * dt
    # INPUT:      a - record samples (mm/s^2), shape (npts + 1,); i, i_next, frac
    # OPERATION:  linear interpolation at every integration time (vectorised
    #             over all n_steps + 1 times, replaces an explicit loop)
    # OUTPUT:     ag - mm/s^2, shape (n_steps + 1,)
    # STOPS WHEN: every integration time is filled
    ag = (1.0 - frac) * a[i] + frac * a[i_next]  # main update: ground input
    return t, ag, dt


def simulate(backbone, gm, dt_max=0.002, matrices=None, coupling=None):
    """Nonlinear time history of the ROM under one record (central difference).

    PURPOSE:     The Simulink model's response, without Simulink, optionally
                 with storey coupling from the condensed frame stiffness.
    INPUTS:      backbone - list of 5 Backbone (load_backbone);
                 gm - GroundMotion (read_ground_motion);
                 dt_max - float, largest time step (s); the step is
                 record_dt / ceil(record_dt / dt_max), so every record sample
                 is an integration point and the run ends exactly at the
                 record end (integration_grid); default 2 ms = Simulink's
                 MaxStep;
                 matrices - RomMatrices or None (rom_matrices());
                 coupling - Coupling (build_coupling) or None (= 'none').
    PROCESS:     Explicit central difference for
                 M x'' + C x' + Ts' S F + K_add x = -M 1 ag:
                 (M/dt^2 + C/(2dt)) x[n+1] = -M 1 ag[n] - Ts' S F[n] - K_add x[n]
                     + (2M/dt^2) x[n] - (M/dt^2 - C/(2dt)) x[n-1],
                 with S, K_add and C from the coupling (S = I, K_add = 0 and
                 the ROM's C reproduce the original model exactly),
                 started from rest with x[-1] = dt^2/2 a[0]. After each step the
                 five springs advance to Ts x[n+1] and commit (the same
                 history semantics as the S-function Update). ag is linearly
                 interpolated (From Workspace). Velocity and acceleration at n
                 are the central differences; absolute acceleration = relative
                 + ag. A storey leaving its backbone stops the run at the last
                 committed step, like the Simulink S-function error.
    OUTPUTS:     dict with time_s (n,), absolute_acceleration, relative_acceleration
                 (mm/s^2, n x 5), interstory_displacement (mm, n x 5),
                 story_force (kN, n x 5: storey shear V = S F, equal to the
                 spring force when uncoupled), spring_force (kN, n x 5),
                 roof_displacement (mm, n), status
                 ('completed' | 'backbone_end' | 'error'), failure details,
                 coupling mode, dt_s and elapsed_s.
    ASSUMPTIONS: Conditionally stable: dt < 2 / omega_max. With kUnload the
                 highest ROM frequency is about 26 rad/s (T ~ 0.24 s); with
                 K_c about 37 rad/s (T5 = 0.17 s). Even a reload branch several
                 times stiffer keeps 2 ms far below the limit.
    """
    started = time.perf_counter()
    mats = matrices or rom_matrices()
    coupling = coupling or build_coupling("none", backbone, mats)
    M, C, Ts = mats.M, coupling.C, mats.Ts
    S, K_add = coupling.S, coupling.K_add
    t, ag, dt = integration_grid(gm, dt_max)
    n_steps = t.size - 1

    m_dt2 = M / dt ** 2
    c_2dt = C / (2.0 * dt)
    solve = np.linalg.inv(m_dt2 + c_2dt)       # 5 x 5, built once
    b_now = 2.0 * m_dt2
    b_old = m_dt2 - c_2dt
    mass_col = M @ np.ones(NUMBER_OF_STOREYS)   # M * Rs
    TsT = Ts.T

    storeys = [PeakOrientedStorey(b) for b in backbone]
    force = np.zeros(NUMBER_OF_STOREYS)
    x = np.zeros(NUMBER_OF_STOREYS)
    storey_forces(Ts @ x, storeys, force)        # initialise on the envelope at 0
    a0 = -ag[0] * np.ones(NUMBER_OF_STOREYS)     # at rest: M a0 = -M 1 ag0
    x_old = x + 0.5 * dt ** 2 * a0

    rel_acc = np.empty((n_steps + 1, NUMBER_OF_STOREYS))
    disp = np.empty_like(rel_acc)
    forces = np.empty_like(rel_acc)
    spring = np.empty_like(rel_acc)
    status, failure, last = "completed", {}, n_steps
    next_force = np.zeros(NUMBER_OF_STOREYS)
    # INPUT:      x[n], x[n-1] (mm), F[n] (kN), ag[n] (mm/s^2)
    # OPERATION:  solve for x[n+1], record step n, advance the springs to
    #             Ts x[n+1] and commit
    # OUTPUT:     rel_acc, disp, forces (storey shear), spring rows 0..n_steps
    # STOPS WHEN: the record end is reached, or a storey leaves its backbone
    for n in range(n_steps + 1):
        shear = S @ force                        # storey shears V (kN)
        x_new = solve @ (b_now @ x - b_old @ x_old - mass_col * ag[n]
                         - TsT @ shear - K_add @ x)
        rel_acc[n] = (x_new - 2.0 * x + x_old) / dt ** 2
        disp[n] = Ts @ x
        forces[n] = shear
        spring[n] = force
        if n == n_steps:
            break
        try:
            storey_forces(Ts @ x_new, storeys, next_force)
        except BackboneRangeError as exc:
            status, last = "backbone_end", n
            failure = {"storey": exc.storey, "side": "positive" if exc.trial_mm > 0 else "negative",
                       "time_s": float(t[n + 1]), "trial_mm": exc.trial_mm,
                       "message": f"At t = {t[n + 1]:.17g} s: {exc}"}
            break
        except HysteresisError as exc:
            status, last = "error", n
            failure = {"time_s": float(t[n + 1]), "message": str(exc)}
            break
        x_old, x = x, x_new
        force, next_force = next_force, force   # main update: commit step n+1

    keep = slice(0, last + 1)
    return {"time_s": t[keep], "relative_acceleration": rel_acc[keep],
            "absolute_acceleration": rel_acc[keep] + ag[keep, None],
            "interstory_displacement": disp[keep], "story_force": forces[keep],
            "spring_force": spring[keep],
            "roof_displacement": disp[keep].sum(axis=1), "status": status,
            "failure": failure, "dt_s": dt, "backbone": backbone,
            "coupling": coupling.mode, "elapsed_s": time.perf_counter() - started}


# =============================================================================
# OUTPUT FILES (same layout as run_workspace_extended_nltha_ID2433.m)
# =============================================================================

def write_run(out_name, result, gm, backbone_set):
    """Write response.csv and summary.json like the Simulink runner.

    PURPOSE:     Results that compare_workspace_nltha_to_intermediate_ID2433.py
                 and the five-record summary can read unchanged.
    INPUTS:      out_name - str, '/'-separated folder under results/python/
                 (run_folder_name gives the standard one); result - dict from
                 simulate; gm - GroundMotion; backbone_set - str.
    PROCESS:     response.csv: time, 5 absolute and 5 relative floor
                 accelerations, 5 storey displacements, 5 storey forces, roof
                 displacement (Simulink column names); summary.json: the
                 Simulink summary fields plus solver and step information.
    OUTPUTS:     Path of the folder.
    ASSUMPTIONS: Overwrites existing files in that folder.
    """
    folder = RESULTS / out_name
    folder.mkdir(parents=True, exist_ok=True)
    cols = {"time_s": result["time_s"]}
    groups = (("floor_{}_absolute_acceleration_mm_s2", "absolute_acceleration"),
              ("floor_{}_relative_acceleration_mm_s2", "relative_acceleration"),
              ("story_{}_displacement_mm", "interstory_displacement"),
              ("story_{}_restoring_force_kN", "story_force"))
    # INPUT:      groups - (column pattern, result key)
    # OPERATION:  one column per storey/floor of one group
    # OUTPUT:     cols - ordered column dict
    # STOPS WHEN: every group and storey is added
    for pattern, key in groups:
        # INPUT:      result[key] - n x 5 array
        # OPERATION:  copy storey/floor s into its named column
        # OUTPUT:     cols entries
        # STOPS WHEN: s = 4
        for s in range(NUMBER_OF_STOREYS):
            cols[pattern.format(s + 1)] = result[key][:, s]  # main update: one column
    cols["roof_displacement_mm"] = result["roof_displacement"]
    pd.DataFrame(cols).to_csv(folder / "response.csv", index=False)

    disp, force = result["interstory_displacement"], result["story_force"]
    # The .max/.min(axis=0) calls below are vectorised loops:
    # INPUT:      disp (mm), force (kN), accelerations (mm/s^2), n x 5
    # OPERATION:  per storey/floor extreme over all time steps
    # OUTPUT:     five-value lists in summary
    # STOPS WHEN: every column is reduced
    source = Path(backbone_set) if isinstance(backbone_set, Path) else backbone_folder(backbone_set)
    summary = {
        "status": result["status"], "backbone_set": str(backbone_set),
        "backbone_source": str(source / "envelope_points_all_roof_drifts.csv"),
        "solver": "python central difference (python_rom_coupled/rom_id2433_coupled.py)",
        "coupling": result.get("coupling", "none"),
        "time_step_s": result["dt_s"],
        "end_time_s": float(result["time_s"][-1]), "samples": int(len(result["time_s"])),
        "elapsed_s": result["elapsed_s"],
        "peak_abs_interstory_displacement_mm": np.abs(disp).max(axis=0).tolist(),
        "peak_abs_roof_displacement_mm": float(np.abs(result["roof_displacement"]).max()),
        "peak_abs_story_force_kN": np.abs(force).max(axis=0).tolist(),
        "peak_abs_floor_acceleration_mm_s2":
            np.abs(result["absolute_acceleration"]).max(axis=0).tolist(),
        "story_minimum_displacement_mm": disp.min(axis=0).tolist(),
        "story_maximum_displacement_mm": disp.max(axis=0).tolist(),
        "backbone_minimum_mm": [b.d_neg[0] for b in result["backbone"]],
        "backbone_maximum_mm": [b.d_pos[-1] for b in result["backbone"]],
        "failure": result["failure"],
        **gm.metadata(),
    }
    (folder / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return folder


def rom_folder_name(backbone_set, coupling="none"):
    """Subfolder of a coupled-test ROM run inside its earthquake folder.

    PURPOSE:     Keep the test runs apart from python_rom's runs.
    INPUTS:      backbone_set - str; coupling - str in COUPLING_MODES.
    PROCESS:     'rom_hybrid' for 'input_data', else 'rom_<set>'; then
                 '_coupled_<mode>' appended for every mode, including 'none'.
    OUTPUTS:     str.
    ASSUMPTIONS: input_data is the hybrid backbone.
    """
    base = "rom_hybrid" if backbone_set == "input_data" else f"rom_{backbone_set}"
    return f"{base}_coupled_{coupling}"


def run_folder_name(gm, backbone_set, coupling="none"):
    """Standard results/python/ folder of one run: <record>_scale_<s>/rom_<set>_coupled_<mode>.

    PURPOSE:     One folder per earthquake record, one subfolder per set and coupling.
    INPUTS:      gm - GroundMotion; backbone_set - str; coupling - str.
    PROCESS:     '<run tag>/<rom_folder_name(set, coupling)>'.
    OUTPUTS:     str, '/'-separated path under results/python/.
    ASSUMPTIONS: none.
    """
    return f"{gm.run_tag}/{rom_folder_name(backbone_set, coupling)}"


def compare_with_reference(folder, gm, backbone_set):
    """Write <folder>/comparison/ against the OpenSees reference of the same record.

    PURPOSE:     Keep each run's comparison inside its own folder.
    INPUTS:      folder - Path of a run written by write_run; gm - GroundMotion;
                 backbone_set - str (legend label only).
    PROCESS:     Calls compare_workspace_nltha_to_intermediate_ID2433.py with
                 --sim-folder <folder>, --reference-folder
                 simulink/<run tag>/reference_opensees, --out <folder>/comparison
                 (absolute paths, so results/python/ works with the script's
                 results/ root).
    OUTPUTS:     bool, True if the comparison was written; False (with a
                 printed note) if the reference is missing or the script fails.
    ASSUMPTIONS: The reference was made by run_matched_reference_ID2433.py.
    """
    reference = SIMULINK_RESULTS / gm.run_tag / "reference_opensees"
    if not (reference / "interstorey_displacement_from_gravity.csv").is_file():
        print(f"No reference at {reference}; comparison skipped.")
        return False
    command = [sys.executable, str(COMPARE_SCRIPT), "--sim-folder", str(folder),
               "--reference-folder", str(reference), "--out", str(folder / "comparison"),
               "--label", f"Python ROM ({backbone_set.replace('_', ' ')})"]
    done = subprocess.run(command, capture_output=True, text=True)
    if done.returncode != 0:
        print(f"Comparison failed for {folder}:\n{done.stderr[-2000:]}")
        return False
    return True


def main():
    """Command line: run one record and write its results folder.

    PURPOSE:     Python counterpart of run_nltha_my_run_ID2433.
    INPUTS:      --record (AT2 file or name in ground_motions/, default
                 elCentro.at2), --scale (1), --set (input_data), --dt (0.002 s),
                 --coupling (none | resrom | additive, default resrom),
                 --out (default <record>_scale_<s>/rom_<set>_coupled_<mode>,
                 under results/python/), --no-compare (skip the reference comparison).
    PROCESS:     load_backbone -> build_coupling -> read_ground_motion ->
                 simulate -> write_run -> compare_with_reference.
    OUTPUTS:     None; prints status, peaks and run time.
    ASSUMPTIONS: none.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--record", default="elCentro.at2")
    parser.add_argument("--scale", type=float, default=1.0)
    parser.add_argument("--set", default="input_data", dest="backbone_set")
    parser.add_argument("--dt", type=float, default=0.002)
    parser.add_argument("--out", default=None)
    parser.add_argument("--coupling", default="resrom", choices=COUPLING_MODES)
    parser.add_argument("--no-compare", action="store_true")
    args = parser.parse_args()
    gm = read_ground_motion(args.record, args.scale)
    backbone = load_backbone(args.backbone_set)
    coupling = build_coupling(args.coupling, backbone)
    result = simulate(backbone, gm, dt_max=args.dt, coupling=coupling)
    out = args.out or run_folder_name(gm, args.backbone_set, args.coupling)
    folder = write_run(out, result, gm, args.backbone_set)
    if not args.no_compare:
        compare_with_reference(folder, gm, f"{args.backbone_set} coupled {args.coupling}")
    peaks = np.abs(result["interstory_displacement"]).max(axis=0)
    print(f"{gm.record_name} x{gm.scale_factor:g}, set {args.backbone_set}, "
          f"coupling {args.coupling}: {result['status']} "
          f"at {result['time_s'][-1]:.2f} s, dt {result['dt_s']:.4g} s, "
          f"{result['elapsed_s']:.2f} s run time")
    print("peak |storey drift| (mm): " + " ".join(f"{v:.1f}" for v in peaks))
    if result["failure"]:
        print(result["failure"]["message"])
    print(f"Saved to {folder}")


if __name__ == "__main__":
    main()
