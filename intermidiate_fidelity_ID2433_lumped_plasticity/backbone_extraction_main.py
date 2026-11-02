# -*- coding: utf-8 -*-
"""Backbone extraction for building ID2433 - the ONE main file.

All backbone-extraction methods run through this file. Each method has a
small launcher that only names its load pattern:

    launcher                          load pattern (floor forces)       results folder
    backbone_height_pattern.py        F_i ~ floor height h_i            backbone_extraction_results/height_pattern
    backbone_modal_pattern.py         F_i ~ m_i * phi_i1 (first mode)   backbone_extraction_results/modal_pattern
    backbone_story1_modal_pattern.py  SRSS modal pattern for Story 1    backbone_extraction_results/story1_modal_pattern
    backbone_story2_modal_pattern.py  SRSS modal pattern for Story 2    backbone_extraction_results/story2_modal_pattern
    backbone_story3_modal_pattern.py  SRSS modal pattern for Story 3    backbone_extraction_results/story3_modal_pattern
    backbone_story4_modal_pattern.py  SRSS modal pattern for Story 4    backbone_extraction_results/story4_modal_pattern
    backbone_story5_modal_pattern.py  SRSS modal pattern for Story 5    backbone_extraction_results/story5_modal_pattern
    backbone_story4_modal_pattern_extended.py
                                      Story 4 pattern, to 8 % drift     backbone_extraction_results/story4_modal_pattern_extended

The Story 1-3 and extended Story 4 patterns add an isolation pair (+P at the
target story's top floor, -P at its bottom floor) so that the target story,
not a neighbour, reaches its strength first; see STORY_MODAL_PATTERN_SETS.

For the selected pattern, run_backbone_extraction() does every step:
    1. build the gravity-loaded OpenSees frame (model_builder.py);
    2. apply the pattern's horizontal floor forces (OpenSees pattern 100);
    3. run the cyclic pushover: three cycles at each drift level, with
       displacement control of roof node 306. The height and first-mode
       patterns target roof drift; the Story 4/5 patterns target the drift of
       their own story;
    4. keep a converged step only if, at every story, the column shear equals
       the applied floor forces above that story (within 0.001 kN);
    5. build each story's backbone from the completed load-reversal points
       (largest |story force| among the repeated cycles at each drift level);
    6. save the global response curve (base shear vs roof drift), the story
       hysteresis curves, backbone points and plots, yield points, the
       first-loading path, every accepted step, a summary and a README.

When two or more patterns have finished,
    python backbone_extraction_main.py compare
overlays their global responses and story backbones in
backbone_extraction_results/comparison/.

Units: mm, kN, s. Drift values are fractions (0.01 = 1 %) except in plot
labels, which show percent.

Sections, in reading order:
    SETTINGS                  frame geometry, solver, protocols, the four patterns
    PATTERNS AND PROTOCOL     floor-force weights and drift targets
    SOLVER AND MEASUREMENTS   one roof increment; story shear and displacement
    CyclicBackboneAnalysis    the cyclic protocol and its recorded history
    EXPORTS                   CSV files, backbones, yield points, summary, README
    PLOTS                     figures written by the exports
    ENTRY POINTS              run_backbone_extraction() and compare_patterns()
"""

import hashlib
import json
import math
import sys
import traceback
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path

from matplotlib.figure import Figure
from matplotlib.lines import Line2D
import numpy as np
import openseespy.opensees as op
import pandas as pd

from model_builder import build_intermediate_fidelity_model


# =============================================================================
# SETTINGS
# =============================================================================

PROJECT_DIR = Path(__file__).resolve().parent
# Every run writes into RESULTS_ROOT / <run name>, e.g. .../height_pattern.
RESULTS_ROOT = PROJECT_DIR / "backbone_extraction_results"

# ---- Frame geometry (node and element tags come from model_builder.py) -----
# Displacement control moves node 306, the roof node of the leaning column.
CONTROL_NODE = 306
# DOF 1 is horizontal translation in this two-dimensional model.
CONTROL_DOF = 1
# Roof node of the primary frame; its gravity displacement is zero roof drift.
GRAVITY_REFERENCE_NODE = 206043
# Total building height; converts roof displacement into roof drift.
ROOF_HEIGHT_MM = 20100.0
# Nodes that receive the lateral floor forces, Floor 1 (lowest) to roof, and
# their heights above the base.
FLOOR_NODES = (202043, 203043, 204043, 205043, 206043)
FLOOR_HEIGHTS_MM = (4500.0, 8400.0, 12300.0, 16200.0, 20100.0)
STORIES = (1, 2, 3, 4, 5)
STORY_HEIGHTS_MM = {1: 4500.0, 2: 3900.0, 3: 3900.0, 4: 3900.0, 5: 3900.0}
# Primary-frame nodes at the top and bottom of each story.
STORY_TOP_NODES = {1: 202043, 2: 203043, 3: 204043, 4: 205043, 5: 206043}
STORY_BOTTOM_NODES = {1: 201043, 2: 202043, 3: 203043, 4: 204043, 5: 205043}
# Column elements cut by each story. Story shear = the four primary-frame
# columns + the leaning (P-delta) column, which also carries lateral force.
PRIMARY_STORY_COLUMNS = {
    1: (30101, 30102, 30103, 30104),
    2: (30201, 30202, 30203, 30204),
    3: (30301, 30302, 30303, 30304),
    4: (30401, 30402, 30403, 30404),
    5: (30501, 30502, 30503, 30504),
}
LEANING_STORY_COLUMNS = {1: (5011,), 2: (5021,), 3: (5031,), 4: (5041,), 5: (5051,)}

# OpenSees tags of the cyclic floor-force pattern (and its Linear time series)
# and of the Story 5 probe pattern added after a cyclic failure.
LATERAL_PATTERN_TAG = 100
EXTENSION_PATTERN_TAG = 101

# ---- Solver -------------------------------------------------------------------
TEST_TYPE = "NormDispIncr"
# Nonlinear algorithms, tried in this order for every increment size.
ALGORITHMS = (
    ("Newton",),
    ("KrylovNewton",),
    ("NewtonLineSearch", "-type", "Bisection"),
)
# Retry levels: (label, increment divisor, tolerance, maximum iterations).
# A failed roof increment is retried as dU / divisor; failures add no rows.
TRY_LEVELS = (
    ("L0", 1.0, 1.0e-7, 80),
    ("L1", 5.0, 1.0e-7, 100),
    ("L2", 10.0, 1.0e-7, 150),
    ("L3", 20.0, 1.0e-7, 150),
    ("L4", 100.0, 1.0e-7, 150),
)
# A converged step is kept only if, at every story, the column shear equals
# the sum of the applied floor forces above that story within this tolerance.
EQUILIBRIUM_TOLERANCE_KN = 1.0e-3
# A load factor larger than this is treated as numerical runaway.
MAX_LOAD_FACTOR = 1.0e5

# ---- Cyclic protocols -----------------------------------------------------------
# Peak drift levels (fractions). Each level is visited +peak then -peak,
# CYCLES_PER_LEVEL times, before the protocol moves to the next level.
ROOF_DRIFT_PEAKS = (0.0005, 0.0010, 0.0050, 0.0100, 0.0150, 0.0200, 0.0250,
                    0.0300, 0.0350, 0.0400, 0.0450)
STORY_DRIFT_PEAKS = (0.0010, 0.0025, 0.0050, 0.0075, 0.0100, 0.0150, 0.0200,
                     0.0300, 0.0400, 0.0500, 0.0600)
CYCLES_PER_LEVEL = 3
# Roof displacement increment: finer up to 1 % target drift.
SMALL_DRIFT_LIMIT = 0.01
SMALL_DRIFT_ROOF_STEP_MM = 0.25
LARGE_DRIFT_ROOF_STEP_MM = 0.5
# Story-drift targets (Story 4/5 patterns): a target counts as reached within
# this tolerance; a leg stops after this many roof steps, after this many
# consecutive steps that do not approach the target, or beyond this roof drift.
STORY_TARGET_TOLERANCE_MM = 0.02
STORY_TARGET_MAX_STEPS_PER_LEG = 120000
STORY_TARGET_MAX_AWAY_STEPS = 5
STORY_TARGET_ROOF_DRIFT_LIMIT = 0.15

# ---- Post-failure Story 5 extension (height pattern) --------------------------
# When a roof-drift target cannot converge, Story 5 is pushed further from the
# last converged states: Story 5 shear rises by dF while Stories 1-4 each lose
# dF (floor forces: roof +dF, Floor 4 -2 dF). Each direction stops at 120 mm.
STORY5_EXTENSION_LIMIT_MM = 120.0
STORY5_EXTENSION_FORCE_INCREMENT_KN = 0.05
STORY5_EXTENSION_MAX_STORY_STEP_MM = 1.0
STORY5_EXTENSION_MAX_STEPS = 60000
STORY5_EXTENSION_FLOOR_WEIGHTS = (0.0, 0.0, 0.0, -2.0, 1.0)
EXTENSION_STAGE = "post_failure_story5_extension"

# ---- Exports --------------------------------------------------------------------
# Compact CSV curves keep every 1-mm displacement crossing plus every reversal;
# the roof grid passes through 3 mm, the story grids through 0 mm.
RECORDER_INTERVAL_MM = 1.0
ROOF_RECORD_GRID_ORIGIN_MM = 3.0
STORY_RECORD_GRID_ORIGIN_MM = 0.0
# Points outside these limits are left out of the global plot (not the data).
PLOT_MAX_BASE_SHEAR_KN = 1.0e5
PLOT_MAX_ROOF_DRIFT = 0.06
# full_resolution_from_3pct_protocol/ keeps all steps of targets >= 3 % drift.
FULL_RESOLUTION_MIN_TARGET_DRIFT = 0.03
# Yield points are searched among the envelope levels up to 1.5 % drift.
YIELD_DRIFT_LIMIT = 0.015
# Column names of the story response used throughout the exports.
DISPLACEMENT = "interstory_disp_rel_gravity_mm"
FORCE = "story_restoring_force"

# ---- Story modal patterns ---------------------------------------------------
# Floor-force weights, Floor 1 to roof, roof force = 1: SRSS-conditioned
# modal combinations with the generic spectrum Sa = min(1, 0.6 / T):
#     a_n  = Gamma_n * Sa(T_n) * m * phi_n            (floor forces of mode n)
#     V_sn = sum of a_n over the floors above story s
#     w_n  = V_sn / sqrt(sum_n V_sn^2)
#     F    = sum_n w_n * a_n, scaled so the roof value is 1
# "frame" is the only source: the OpenSees frame's own modes and nodal masses
# (compute_frame_modal_patterns.py, recomputed 2026-10-14 from the current
# model_builder.py; results/modal_patterns_from_frame_model/story_patterns.csv).
# Every story's backbone is extracted with this one rule.
STORY_MODAL_PATTERN_SETS = {
    "frame": {
        1: (0.762, 1.230, 1.301, 1.144, 1.000),
        2: (0.354, 0.828, 1.063, 1.066, 1.000),
        3: (0.042, 0.239, 0.637, 0.908, 1.000),
        4: (-0.076, -0.067, 0.157, 0.676, 1.000),
        5: (-0.089, -0.142, -0.052, 0.338, 1.000),
    },
}
# Isolation pair (story patterns only): +P at the target story's top floor and
# -P at its bottom floor (no bottom force for Story 1, whose bottom is the
# base). It raises the target story's shear by P (roof-force units) and leaves
# every other story's shear unchanged. Under a fixed pattern every story shear
# is a fixed share of the base shear, so without the pair the target story is
# capped wherever another story gives way first. P is the smallest value that
# keeps the other stories below about 85 % of their strength when the target
# story reaches its own, estimated from the frame's dynamic peak story shears
# (calibration_ROM_IDA/results_storey_diagnosis).
# Story-drift peaks to 8 % for the runs that must cover the post-peak range the
# frame reaches before collapse (6-8 % story drift in the reference IDA).
EXTENDED_STORY_DRIFT_PEAKS = STORY_DRIFT_PEAKS + (0.0700, 0.0800)

# ---- The extraction methods ---------------------------------------------------
# load_pattern: "height", "first_mode" or "story_modal" (see PATTERNS below).
# control: "roof_drift" targets roof drift; "story_drift" targets the drift
#          of target_story while the roof is still moved by displacement control.
PATTERN_SETTINGS = {
    "height_pattern": {
        "title": "Height pattern",
        "launcher": "backbone_height_pattern.py",
        "load_pattern": "height",
        "description": "floor force proportional to floor height, F_i = h_i / sum(h)",
        "control": "roof_drift",
        "target_story": None,
        "drift_peaks": ROOF_DRIFT_PEAKS,
        "cycles_per_level": CYCLES_PER_LEVEL,
        "modal_pattern_source": None,
        "isolation_pair": 0.0,
        "story5_extension_after_failure": True,
    },
    "modal_pattern": {
        "title": "Modal (first-mode) pattern",
        "launcher": "backbone_modal_pattern.py",
        "load_pattern": "first_mode",
        "description": ("floor force proportional to floor mass times first-mode "
                        "displacement, F_i = m_i phi_i1 / sum(m phi_1)"),
        "control": "roof_drift",
        "target_story": None,
        "drift_peaks": ROOF_DRIFT_PEAKS,
        "cycles_per_level": CYCLES_PER_LEVEL,
        "modal_pattern_source": None,
        "isolation_pair": 0.0,
        "story5_extension_after_failure": False,
    },
    "story4_modal_pattern": {
        "title": "Story 4 modal pattern",
        "launcher": "backbone_story4_modal_pattern.py",
        "load_pattern": "story_modal",
        "description": ("SRSS-conditioned combination of the frame's modes for "
                        "Story 4 shear (roof force = 1)"),
        "control": "story_drift",
        "target_story": 4,
        "drift_peaks": STORY_DRIFT_PEAKS,
        "cycles_per_level": CYCLES_PER_LEVEL,
        "modal_pattern_source": "frame",
        "isolation_pair": 0.0,
        "story5_extension_after_failure": False,
    },
    "story5_modal_pattern": {
        "title": "Story 5 modal pattern",
        "launcher": "backbone_story5_modal_pattern.py",
        "load_pattern": "story_modal",
        "description": ("SRSS-conditioned combination of the frame's modes for "
                        "Story 5 shear (roof force = 1)"),
        "control": "story_drift",
        "target_story": 5,
        # To 8 % like Stories 1-4, so all five storey-targeted backbones share
        # one protocol. No isolation pair: Story 5 shear is the roof force.
        "drift_peaks": EXTENDED_STORY_DRIFT_PEAKS,
        "cycles_per_level": CYCLES_PER_LEVEL,
        "modal_pattern_source": "frame",
        "isolation_pair": 0.0,
        "story5_extension_after_failure": False,
    },
    # Stories 1-3 with the same SRSS rule, plus an isolation pair so that the
    # target story, not a neighbour, sets the strength (see the pair comment
    # above). Pair values from the dynamic peak story shears 2536, 2243, 1906,
    # 1465 and 983 kN: target-story shear +15 % (Story 1), +14 % (Story 2) and
    # +16 % (Story 3) over the plain SRSS pattern.
    "story1_modal_pattern": {
        "title": "Story 1 modal pattern",
        "launcher": "backbone_story1_modal_pattern.py",
        "load_pattern": "story_modal",
        "description": ("SRSS-conditioned combination of the frame's modes for "
                        "Story 1 shear (roof force = 1), plus an isolation pair"),
        "control": "story_drift",
        "target_story": 1,
        "drift_peaks": EXTENDED_STORY_DRIFT_PEAKS,
        "cycles_per_level": CYCLES_PER_LEVEL,
        "modal_pattern_source": "frame",
        "isolation_pair": 0.80,
        "story5_extension_after_failure": False,
    },
    "story2_modal_pattern": {
        "title": "Story 2 modal pattern",
        "launcher": "backbone_story2_modal_pattern.py",
        "load_pattern": "story_modal",
        "description": ("SRSS-conditioned combination of the frame's modes for "
                        "Story 2 shear (roof force = 1), plus an isolation pair"),
        "control": "story_drift",
        "target_story": 2,
        "drift_peaks": EXTENDED_STORY_DRIFT_PEAKS,
        "cycles_per_level": CYCLES_PER_LEVEL,
        "modal_pattern_source": "frame",
        "isolation_pair": 0.55,
        "story5_extension_after_failure": False,
    },
    "story3_modal_pattern": {
        "title": "Story 3 modal pattern",
        "launcher": "backbone_story3_modal_pattern.py",
        "load_pattern": "story_modal",
        "description": ("SRSS-conditioned combination of the frame's modes for "
                        "Story 3 shear (roof force = 1), plus an isolation pair"),
        "control": "story_drift",
        "target_story": 3,
        "drift_peaks": EXTENDED_STORY_DRIFT_PEAKS,
        "cycles_per_level": CYCLES_PER_LEVEL,
        "modal_pattern_source": "frame",
        "isolation_pair": 0.40,
        "story5_extension_after_failure": False,
    },
    # Story 4 again, with a pair (Story 4 shear +15 %) so that Story 5 no longer
    # collapses first, and peaks to 8 %: the story4_modal_pattern run stopped
    # at -3.6 % when Story 5 ran away, while the frame reaches -6.4 % in Story 4.
    "story4_modal_pattern_extended": {
        "title": "Story 4 modal pattern, extended",
        "launcher": "backbone_story4_modal_pattern_extended.py",
        "load_pattern": "story_modal",
        "description": ("SRSS-conditioned combination of the frame's modes for "
                        "Story 4 shear (roof force = 1), plus an isolation pair"),
        "control": "story_drift",
        "target_story": 4,
        "drift_peaks": EXTENDED_STORY_DRIFT_PEAKS,
        "cycles_per_level": CYCLES_PER_LEVEL,
        "modal_pattern_source": "frame",
        "isolation_pair": 0.25,
        "story5_extension_after_failure": False,
    },
}
# Settings a launcher may change for one run (e.g. a short test protocol).
OVERRIDABLE_SETTINGS = (
    "drift_peaks",
    "cycles_per_level",
    "modal_pattern_source",
    "isolation_pair",
    "story5_extension_after_failure",
)

# ---- Plot colours ---------------------------------------------------------------
INK = "#1f1f1d"               # text and backbone lines
INK_MUTED = "#5f5e5a"         # secondary text and tick labels
GRID_COLOR = "#e4e3df"        # hairline grid
ZERO_LINE_COLOR = "#9a9995"   # x = 0 and y = 0 reference lines
SPINE_COLOR = "#b8b7b2"       # axis lines
PATH_COLOR = "#2a78d6"        # accepted main cyclic path
PROBE_POSITIVE_COLOR = "#eb6834"  # Story 5 extension, positive probe
PROBE_NEGATIVE_COLOR = "#1baf7a"  # Story 5 extension, negative probe
POSITIVE_COLOR = "#e34948"    # positive loading direction
NEGATIVE_COLOR = "#2a78d6"    # negative loading direction
STOP_COLOR = "#d03b3b"        # last converged step after a cyclic failure
# Each pattern and each story keeps one colour and marker in every figure.
PATTERN_COLORS = {
    "height_pattern": "#2a78d6",
    "modal_pattern": "#eb6834",
    "story4_modal_pattern": "#1baf7a",
    "story5_modal_pattern": "#eda100",
    "story1_modal_pattern": "#e87ba4",
    "story2_modal_pattern": "#008300",
    "story3_modal_pattern": "#4a3aa7",
    "story4_modal_pattern_extended": "#e34948",
}
PATTERN_MARKERS = {
    "height_pattern": "o",
    "modal_pattern": "s",
    "story4_modal_pattern": "^",
    "story5_modal_pattern": "D",
    "story1_modal_pattern": "v",
    "story2_modal_pattern": "P",
    "story3_modal_pattern": "X",
    "story4_modal_pattern_extended": "<",
}
STORY_COLORS = {1: "#2a78d6", 2: "#eb6834", 3: "#1baf7a", 4: "#eda100", 5: "#e87ba4"}
STORY_MARKERS = {1: "o", 2: "s", 3: "^", 4: "D", 5: "v"}


# =============================================================================
# SMALL UTILITIES
# =============================================================================

def sha256_of(path):
    """Return the SHA-256 fingerprint of a file.

    PURPOSE: Identify the exact source version that produced a results folder.
    INPUTS:
        path : str or Path, an existing file.
    PROCESS:
        Read the whole file as bytes and hash it with hashlib.sha256.
    OUTPUTS:
        str, 64-character hexadecimal digest.
    ASSUMPTIONS:
        The file is small enough to read into memory at once.
    """
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def json_default(value):
    """Convert NumPy scalars and arrays so json.dumps can write them.

    PURPOSE: Let run summaries contain NumPy numbers without a TypeError.
    INPUTS:
        value : any object json.dumps could not serialise by itself.
    PROCESS:
        NumPy scalar -> Python scalar (.item()); NumPy array -> list;
        Path -> str; anything else is refused.
    OUTPUTS:
        A JSON-serialisable Python object.
    ASSUMPTIONS:
        Raises TypeError for any other type, as json.dumps itself would.
    """
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, Path):
        return str(value)
    raise TypeError(f"Object of type {type(value).__name__} is not JSON serialisable")


def write_json(data, path):
    """Write a dictionary as indented UTF-8 JSON, creating the folder if needed.

    PURPOSE: Save run summaries in a readable, reloadable form.
    INPUTS:
        data : dict of JSON-compatible values (NumPy values allowed).
        path : str or Path of the .json file to (over)write.
    PROCESS:
        Create the parent folder, then json.dumps with indent=2 and
        json_default for NumPy values.
    OUTPUTS:
        None; the file is written.
    ASSUMPTIONS:
        An existing file at path is replaced.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, default=json_default), encoding="utf-8")


def write_csv(dataframe, path, columns=None):
    """Write a table to CSV at full floating-point precision.

    PURPOSE: Store every exported table the same way, without rounding.
    INPUTS:
        dataframe : pandas.DataFrame to write.
        path : str or Path of the .csv file to (over)write.
        columns : list of str or None; if given, only these columns, in this
            order, are written.
    PROCESS:
        Select the columns, create the parent folder and call
        DataFrame.to_csv without the index.
    OUTPUTS:
        None; the file is written.
    ASSUMPTIONS:
        pandas writes floats with round-trip precision, so values reload
        exactly with pd.read_csv(..., float_precision="round_trip").
    """
    table = dataframe if columns is None else dataframe.loc[:, columns]
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(path, index=False)


class _Tee:
    """File-like object that copies console text to several streams."""

    def __init__(self, *streams):
        """Store the streams that will receive every write.

        PURPOSE: Prepare a stand-in for sys.stdout / sys.stderr.
        INPUTS:
            *streams : file-like objects with write() and flush(); the first
                one is the original console stream.
        PROCESS:
            Keep the streams in a tuple.
        OUTPUTS:
            None.
        ASSUMPTIONS:
            Every stream stays open while the _Tee is in use.
        """
        self.streams = streams

    def write(self, text):
        """Write text to every stream.

        PURPOSE: Show console output on screen and save it in run.log.
        INPUTS:
            text : str to write.
        PROCESS:
            Call write() on each stream in turn.
        OUTPUTS:
            int, number of characters written (as file.write returns).
        ASSUMPTIONS:
            None of the streams raises on write.
        """
        # INPUT:      self.streams - console stream and log file
        # OPERATION:  write the same text to one stream
        # OUTPUT:     text appears on screen and in run.log
        # STOPS WHEN: every stream has received the text
        for stream in self.streams:
            stream.write(text)  # main update: copy the text to this stream
        return len(text)

    def flush(self):
        """Flush every stream.

        PURPOSE: Make progress lines visible immediately (print(flush=True)).
        INPUTS:
            None.
        PROCESS:
            Call flush() on each stream.
        OUTPUTS:
            None.
        ASSUMPTIONS:
            Every stream supports flush().
        """
        # INPUT:      self.streams
        # OPERATION:  flush one stream's buffer
        # OUTPUT:     buffered text is written out
        # STOPS WHEN: every stream is flushed
        for stream in self.streams:
            stream.flush()  # main update: empty this stream's buffer

    def __getattr__(self, name):
        """Forward any other attribute to the original console stream.

        PURPOSE: Behave like the replaced stream for attributes such as
            encoding or isatty that some libraries query.
        INPUTS:
            name : str, attribute name not defined on _Tee.
        PROCESS:
            Look the attribute up on the first stream.
        OUTPUTS:
            The attribute of the original console stream.
        ASSUMPTIONS:
            The first stream is the original sys.stdout or sys.stderr.
        """
        return getattr(self.streams[0], name)


@contextmanager
def console_log(log_path):
    """Copy everything printed during a run into a log file.

    PURPOSE: Keep a run.log beside the results while still printing progress.
    INPUTS:
        log_path : Path of the log file (overwritten).
    PROCESS:
        1. Replace sys.stdout and sys.stderr by _Tee objects that write to
           the console and to the log file.
        2. If the run raises, append the traceback to the log and re-raise.
        3. Always restore the original streams.
    OUTPUTS:
        Yields the open log file object.
    ASSUMPTIONS:
        OpenSees' own C++ messages bypass Python's streams; they are saved
        separately with op.logFile (opensees_messages.log).
    """
    original_stdout, original_stderr = sys.stdout, sys.stderr
    with open(log_path, "w", encoding="utf-8") as log_file:
        sys.stdout = _Tee(original_stdout, log_file)
        sys.stderr = _Tee(original_stderr, log_file)
        try:
            yield log_file
        except BaseException:
            log_file.write(traceback.format_exc())
            raise
        finally:
            sys.stdout, sys.stderr = original_stdout, original_stderr


# =============================================================================
# PATTERNS AND PROTOCOL
# =============================================================================

def resolve_pattern_settings(pattern_name, overrides=None):
    """Return the complete, validated settings of one extraction run.

    PURPOSE: Combine a pattern's entry in PATTERN_SETTINGS with optional
        overrides and check that the result is a runnable protocol.
    INPUTS:
        pattern_name : str, a key of PATTERN_SETTINGS ("height_pattern",
            "modal_pattern", "story1_modal_pattern" ... "story5_modal_pattern",
            "story4_modal_pattern_extended").
        overrides : dict or None. Allowed keys (OVERRIDABLE_SETTINGS):
            drift_peaks - sequence of positive drift fractions;
            cycles_per_level - int >= 1;
            modal_pattern_source - "frame" (story patterns; the only source);
            isolation_pair - float >= 0, roof-force units (story patterns);
            story5_extension_after_failure - bool (roof-drift control only).
    PROCESS:
        1. Copy the registry entry and apply the overrides.
        2. Validate peaks, cycles, the modal source, the isolation pair and
           the extension switch.
        3. Name the run: the pattern name, plus "_pair<P>" when the
           isolation pair differs from the registry value, so such a run
           never overwrites the default results.
    OUTPUTS:
        dict, the settings plus "pattern_name" and "run_name" (both str).
    ASSUMPTIONS:
        Raises ValueError for an unknown pattern, an unknown override or an
        invalid value; nothing is analysed before validation passes.
    """
    if pattern_name not in PATTERN_SETTINGS:
        raise ValueError(f"Unknown pattern {pattern_name!r}; choose one of "
                         f"{', '.join(PATTERN_SETTINGS)}.")
    overrides = dict(overrides or {})
    unknown = sorted(set(overrides) - set(OVERRIDABLE_SETTINGS))
    if unknown:
        raise ValueError(f"These settings cannot be overridden: {unknown}. "
                         f"Allowed: {', '.join(OVERRIDABLE_SETTINGS)}.")
    settings = dict(PATTERN_SETTINGS[pattern_name])
    settings.update(overrides)
    settings["pattern_name"] = pattern_name

    # INPUT:      settings["drift_peaks"] - peak drifts, fractions
    # OPERATION:  convert one peak to a Python float
    # OUTPUT:     tuple of float peaks, same order
    # STOPS WHEN: every peak has been converted
    settings["drift_peaks"] = tuple(float(peak) for peak in settings["drift_peaks"])  # main update: float peaks
    # INPUT:      settings["drift_peaks"]
    # OPERATION:  test whether one peak is finite and positive
    # OUTPUT:     True only if every peak is valid
    # STOPS WHEN: an invalid peak is found or all peaks are checked
    if not settings["drift_peaks"] or not all(
            np.isfinite(peak) and peak > 0.0 for peak in settings["drift_peaks"]):  # main test: valid peak
        raise ValueError("drift_peaks must be a non-empty list of positive drift fractions.")
    if int(settings["cycles_per_level"]) != settings["cycles_per_level"] or settings["cycles_per_level"] < 1:
        raise ValueError("cycles_per_level must be a positive integer.")
    settings["cycles_per_level"] = int(settings["cycles_per_level"])

    if settings["load_pattern"] == "story_modal":
        source = settings["modal_pattern_source"]
        if source not in STORY_MODAL_PATTERN_SETS:
            raise ValueError("modal_pattern_source must be 'frame'.")
        if settings["target_story"] not in STORY_MODAL_PATTERN_SETS[source]:
            raise ValueError(f"No {source} modal pattern for Story {settings['target_story']}.")
    elif settings["modal_pattern_source"] is not None:
        raise ValueError("modal_pattern_source applies only to the story modal patterns.")
    settings["isolation_pair"] = float(settings["isolation_pair"])
    if not np.isfinite(settings["isolation_pair"]) or settings["isolation_pair"] < 0.0:
        raise ValueError("isolation_pair must be a finite value >= 0.")
    if settings["isolation_pair"] > 0.0 and settings["load_pattern"] != "story_modal":
        raise ValueError("isolation_pair applies only to the story modal patterns.")
    if settings["story5_extension_after_failure"] and settings["control"] != "roof_drift":
        raise ValueError("The Story 5 extension follows a roof-drift protocol only.")

    run_name = pattern_name
    if settings["isolation_pair"] != PATTERN_SETTINGS[pattern_name]["isolation_pair"]:
        run_name += "_pair" + f"{settings['isolation_pair']:g}".replace(".", "p")
    settings["run_name"] = run_name
    return settings


def height_pattern_weights():
    """Floor-force weights of the height pattern.

    PURPOSE: Distribute a unit base shear over the floors in proportion to
        their height above the base.
    INPUTS:
        None (uses FLOOR_HEIGHTS_MM, mm, Floor 1 to roof).
    PROCESS:
        F_i = h_i / sum(h).
    OUTPUTS:
        numpy.ndarray, shape (5,), dimensionless, Floor 1 to roof; sums to 1,
        so the OpenSees load factor equals the base shear in kN.
    ASSUMPTIONS:
        All floors are loaded; the base level carries no lateral force.
    """
    heights = np.array(FLOOR_HEIGHTS_MM)
    # INPUT:      heights - floor heights, mm, shape (5,)
    # OPERATION:  divide each height by the sum of all heights (vectorised)
    # OUTPUT:     weights, dimensionless, shape (5,), sum 1
    # STOPS WHEN: all five floors are divided
    return heights / heights.sum()  # main update: normalised height weights


def first_mode_pattern_weights(model_info):
    """Floor-force weights of the first-mode (modal) pattern.

    PURPOSE: Distribute a unit base shear over the floors in proportion to
        floor mass times first-mode displacement (the standard modal pattern).
    INPUTS:
        model_info : dict from build_intermediate_fidelity_model() with
            "first_mode_shape_x_normalized" - {floor node: phi_x}, roof = 1;
            "storey_mass_x" - {floor node: total floor mass, kN s^2/mm}.
    PROCESS:
        F_i = m_i phi_i1 / sum(m phi_1), Floor 1 to roof.
    OUTPUTS:
        numpy.ndarray, shape (5,), dimensionless; sums to 1, so the load
        factor equals the base shear in kN.
    ASSUMPTIONS:
        Mode 1 is the fundamental sway mode with positive roof displacement
        (model_builder orients it so). Raises ValueError if m*phi sums to 0.
    """
    shape = model_info["first_mode_shape_x_normalized"]
    mass = model_info["storey_mass_x"]
    # INPUT:      mass, shape - floor mass (kN s^2/mm) and phi_x per floor node
    # OPERATION:  multiply one floor's mass by its mode-shape ordinate
    # OUTPUT:     products, shape (5,), Floor 1 to roof
    # STOPS WHEN: every floor node in FLOOR_NODES is processed
    products = np.array([mass[node] * shape[node] for node in FLOOR_NODES])  # main update: m_i * phi_i
    total = float(products.sum())
    if abs(total) < 1.0e-12:
        raise ValueError("First-mode lateral load pattern has zero total weight.")
    # INPUT:      products, total
    # OPERATION:  divide each product by the total (vectorised)
    # OUTPUT:     weights, shape (5,), sum 1
    # STOPS WHEN: all five floors are divided
    return products / total  # main update: normalised modal weights


def story_modal_pattern_weights(story, source="frame", isolation_pair=0.0):
    """Floor-force weights of one story's modal pattern, with its isolation pair.

    PURPOSE: Return the SRSS-conditioned modal floor forces for one story,
        optionally with an isolation pair that loads only that story more.
    INPUTS:
        story : int, 1 to 5.
        source : str, "frame" (default and only key; frame-model modes).
        isolation_pair : float >= 0, pair force P in roof-force units
            (default 0, the plain pattern).
    PROCESS:
        1. Look the pattern up in STORY_MODAL_PATTERN_SETS (derivation in the
           comment above that table and in compute_frame_modal_patterns.py).
        2. Add +P at the story's top floor (index story - 1) and -P at its
           bottom floor (index story - 2; none for Story 1, whose bottom is
           the base). Story shear s = sum of the floor forces at and above
           the top of story s, so only the target story's shear changes, by +P.
    OUTPUTS:
        numpy.ndarray, shape (5,), Floor 1 to roof, roof force = 1 (unless the
        target is Story 5, whose top floor is the roof: then roof = 1 + P).
        The sum is not 1, so base shear = load factor * sum(weights).
    ASSUMPTIONS:
        Negative floor forces are part of the pattern, not errors.
    """
    weights = np.array(STORY_MODAL_PATTERN_SETS[source][story], dtype=float)
    weights[story - 1] += isolation_pair      # top floor of the target story
    if story > 1:
        weights[story - 2] -= isolation_pair  # bottom floor of the target story
    return weights


def lateral_floor_weights(settings, model_info):
    """Floor-force weights of the pattern named in the run settings.

    PURPOSE: Pick the weight function that matches settings["load_pattern"].
    INPUTS:
        settings : dict from resolve_pattern_settings().
        model_info : dict from build_intermediate_fidelity_model().
    PROCESS:
        "height" -> height_pattern_weights(); "first_mode" ->
        first_mode_pattern_weights(); "story_modal" ->
        story_modal_pattern_weights(target_story, modal_pattern_source,
        isolation_pair).
    OUTPUTS:
        numpy.ndarray, shape (5,), floor-force weights, Floor 1 to roof.
    ASSUMPTIONS:
        Raises ValueError for an unknown load_pattern.
    """
    load_pattern = settings["load_pattern"]
    if load_pattern == "height":
        return height_pattern_weights()
    if load_pattern == "first_mode":
        return first_mode_pattern_weights(model_info)
    if load_pattern == "story_modal":
        return story_modal_pattern_weights(settings["target_story"],
                                           settings["modal_pattern_source"],
                                           settings["isolation_pair"])
    raise ValueError(f"Unknown load pattern {load_pattern!r}.")


def build_drift_protocol(drift_peaks, cycles_per_level):
    """List the signed drift targets of the cyclic protocol.

    PURPOSE: Turn peak drift levels into the sequence of reversal targets.
    INPUTS:
        drift_peaks : sequence of float, positive peak drifts (fractions).
        cycles_per_level : int >= 1, cycles at each peak.
    PROCESS:
        For every peak, repeat (+peak, -peak) cycles_per_level times.
    OUTPUTS:
        list of float, signed target drifts; length
        2 * cycles_per_level * len(drift_peaks).
    ASSUMPTIONS:
        Peaks are used in the given order (normally increasing).
    """
    # INPUT:      drift_peaks, cycles_per_level
    # OPERATION:  emit +peak then -peak for one cycle of one level
    # OUTPUT:     signed targets, fractions
    # STOPS WHEN: every cycle of every peak is listed
    return [sign * peak  # main update: one signed target
            for peak in drift_peaks
            for _ in range(cycles_per_level)
            for sign in (1, -1)]


def roof_step_for_target(drift):
    """Roof displacement increment used while moving toward one target.

    PURPOSE: Use finer steps at small drift, where the response is nearly
        elastic and the yield point must be resolved.
    INPUTS:
        drift : float, signed target drift (fraction).
    PROCESS:
        0.25 mm up to |drift| = 1 %, otherwise 0.5 mm.
    OUTPUTS:
        float, increment magnitude in mm.
    ASSUMPTIONS:
        The solver may still subdivide a step that fails to converge.
    """
    return SMALL_DRIFT_ROOF_STEP_MM if abs(drift) <= SMALL_DRIFT_LIMIT else LARGE_DRIFT_ROOF_STEP_MM


# =============================================================================
# SOLVER AND MEASUREMENTS
# =============================================================================

def setup_static_analysis(dU, test_type, tol, n_iter, algo):
    """Rebuild OpenSees' static solver for one roof displacement increment.

    PURPOSE: Configure a displacement-controlled static analysis step at the
        control node without touching the model or its material state.
    INPUTS:
        dU : float, signed horizontal increment of node 306, mm.
        test_type : str, OpenSees convergence test (e.g. "NormDispIncr").
        tol : float, convergence tolerance of that test.
        n_iter : int, maximum Newton iterations.
        algo : tuple, OpenSees algorithm command and its options.
    PROCESS:
        wipeAnalysis -> Transformation constraints -> RCM numberer ->
        SparseGeneral (-piv) system -> test -> algorithm ->
        DisplacementControl(306, DOF 1, dU) -> Static analysis.
    OUTPUTS:
        None; the OpenSees analysis objects are replaced.
    ASSUMPTIONS:
        The domain is built and gravity loads are constant.
    """
    op.wipeAnalysis()
    op.constraints("Transformation")
    op.numberer("RCM")
    op.system("SparseGeneral", "-piv")
    op.test(test_type, tol, n_iter, 0)
    op.algorithm(*algo)
    op.integrator("DisplacementControl", CONTROL_NODE, CONTROL_DOF, dU)
    op.analysis("Static")


def try_one_increment(dU):
    """Advance the roof by one increment, retrying with smaller steps if needed.

    PURPOSE: Get one converged static step for a requested roof movement.
    INPUTS:
        dU : float, requested signed increment of node 306, mm.
    PROCESS:
        For each retry level in TRY_LEVELS (dU, dU/5, dU/10, dU/20, dU/100)
        try every algorithm in ALGORITHMS; stop at the first converged
        op.analyze(1).
    OUTPUTS:
        int, 0 on convergence, otherwise the last OpenSees error code.
    ASSUMPTIONS:
        A converged trial is committed by OpenSees; the caller records it.
        A smaller trial moves the roof less than dU; callers re-read the
        displacement instead of assuming dU was applied.
    """
    last_ok = 0
    # INPUT:      TRY_LEVELS - (label, divisor, tolerance, iterations)
    # OPERATION:  try one increment size with every algorithm
    # OUTPUT:     last_ok - 0 at the first convergence
    # STOPS WHEN: a trial converges or every level has failed
    for level_name, divisor, tol, n_iter in TRY_LEVELS:
        dU_try = dU / divisor
        # INPUT:      ALGORITHMS
        # OPERATION:  run one analysis step with one algorithm
        # OUTPUT:     last_ok - OpenSees return code
        # STOPS WHEN: the step converges or all algorithms are tried
        for algo in ALGORITHMS:
            setup_static_analysis(dU_try, TEST_TYPE, tol, n_iter, algo)
            last_ok = op.analyze(1)  # main update: solver return code
            if last_ok == 0:
                if level_name != "L0":
                    print(f"    {level_name}: dU/{divisor:.0f}, tol={tol:.0e}, "
                          f"test={TEST_TYPE}, algo={algo[0]}")
                return 0
    return last_ok


def horizontal_restoring_force(element_tags):
    """Horizontal restoring force carried by a group of columns, kN.

    PURPOSE: Recover story shear from the column end forces.
    INPUTS:
        element_tags : sequence of int, column element tags cut by one story.
    PROCESS:
        Sum Fx at the lower (i) end of each element's 2-D globalForce
        response [Fx_i, Fy_i, M_i, Fx_j, Fy_j, M_j] and change its sign.
    OUTPUTS:
        float, kN; positive when the columns resist positive (rightward)
        story displacement.
    ASSUMPTIONS:
        Element node i is the lower end. Raises RuntimeError if an element
        does not return a 6-component globalForce.
    """
    lower_end_horizontal_force = 0.0
    # INPUT:      element_tags - columns of one story
    # OPERATION:  add one column's lower-end horizontal force
    # OUTPUT:     lower_end_horizontal_force, kN
    # STOPS WHEN: every column is summed
    for element in element_tags:
        forces = op.eleResponse(element, "globalForce")
        if forces is None or len(forces) < 6:
            raise RuntimeError(f"Could not obtain 2D global end forces for element {element}.")
        lower_end_horizontal_force += forces[0]  # main update: sum of Fx_i
    # The internal lower-end force opposes positive lateral displacement.
    return -lower_end_horizontal_force


def story_force_components(story):
    """Frame, leaning-column and total story shear of one story, kN.

    PURPOSE: Measure the restoring force of a story and its two parts.
    INPUTS:
        story : int, 1 to 5.
    PROCESS:
        primary = primary-frame columns; pdelta = leaning column (it carries
        the P-delta shear); total = primary + pdelta.
    OUTPUTS:
        tuple (primary_force, pdelta_force, total_force), floats, kN.
    ASSUMPTIONS:
        The model has converged at the current state.
    """
    primary_force = horizontal_restoring_force(PRIMARY_STORY_COLUMNS[story])
    pdelta_force = horizontal_restoring_force(LEANING_STORY_COLUMNS[story])
    return primary_force, pdelta_force, primary_force + pdelta_force


# =============================================================================
# THE ANALYSIS
# =============================================================================

class CyclicBackboneAnalysis:
    """One cyclic backbone-extraction run: loading, protocol and recorded history.

    PURPOSE: Hold everything that changes during one run - the active lateral
        load pattern, the protocol position and the recorded roof/story
        history - and provide the analysis steps that act on it.
    INPUTS: see __init__.
    PROCESS: __init__ applies the lateral pattern; run_cyclic_protocol() walks
        the drift protocol; run_story5_extension_probes() (height pattern)
        continues Story 5 after a cyclic failure.
    OUTPUTS: the attributes results, story_results, base_reversal_results,
        story_reversal_results, completed_target_drifts, cyclic_failure and
        post_failure_summary, which the export functions read.
    ASSUMPTIONS: The OpenSees domain holds the gravity-loaded ID2433 model and
        no other analysis runs in this Python process at the same time.
    """

    def __init__(self, run_name, settings, model_info, results_dir):
        """Apply the pattern's lateral floor forces and prepare the run records.

        PURPOSE: Set up one run on the gravity-loaded model.
        INPUTS:
            run_name : str, e.g. "height_pattern"; used in file names.
            settings : dict from resolve_pattern_settings().
            model_info : dict from build_intermediate_fidelity_model().
            results_dir : Path of this run's results folder (the Story 5
                extension keeps its solver checkpoints below it).
        PROCESS:
            1. Floor-force weights from lateral_floor_weights(); their sum
               converts the OpenSees load factor into base shear.
            2. Read the gravity displacement of node 206043 (zero roof drift)
               and of every story's top and bottom node (zero story drift).
            3. Build the drift protocol and the history with its gravity row.
            4. Add Linear time series and Plain pattern 100 with one
               horizontal nodal load per floor.
        OUTPUTS:
            None; the domain gains pattern 100 and the object holds the state.
        ASSUMPTIONS:
            model_builder has held gravity constant (loadConst, time 0) and
            wiped the gravity analysis objects.
        """
        self.run_name = run_name
        self.settings = settings
        self.model_info = model_info
        self.results_dir = Path(results_dir)
        self.checkpoint_dir = self.results_dir / "post_failure_story5_extension" / "solver_checkpoints"
        self.roof_control = settings["control"] == "roof_drift"
        self.target_story = settings["target_story"]
        # Column naming kept from the earlier scripts so old and new CSV
        # files have the same layout.
        self.target_column = "target_roof_drift" if self.roof_control else "target_story_drift"
        self.reversal_record_type = ("roof_target_reversal" if self.roof_control
                                     else "story_target_reversal")

        # Floor forces = load factor * weights (+ frozen forces during the
        # Story 5 extension). Base shear = frozen + factor * sum(weights).
        self.cyclic_floor_weights = lateral_floor_weights(settings, model_info)
        self.active_floor_weights = self.cyclic_floor_weights.copy()
        self.frozen_floor_loads = np.zeros(len(FLOOR_NODES))
        self.frozen_base_shear = 0.0
        self.frozen_cyclic_load_factor = 0.0
        self.active_net_lateral_load = float(self.cyclic_floor_weights.sum())
        self.lateral_pattern_tag = LATERAL_PATTERN_TAG

        # Gravity state: every drift is measured from here.
        self.u_grav_roof = op.nodeDisp(GRAVITY_REFERENCE_NODE, CONTROL_DOF)
        # INPUT:      STORY_TOP_NODES - top node of each story
        # OPERATION:  read one node's horizontal gravity displacement, mm
        # OUTPUT:     story_top_u_grav - {story: mm}
        # STOPS WHEN: all five stories are read
        self.story_top_u_grav = {story: op.nodeDisp(node, 1)  # main update: top gravity disp
                                 for story, node in STORY_TOP_NODES.items()}
        # INPUT:      STORY_BOTTOM_NODES - bottom node of each story
        # OPERATION:  read one node's horizontal gravity displacement, mm
        # OUTPUT:     story_bottom_u_grav - {story: mm}
        # STOPS WHEN: all five stories are read
        self.story_bottom_u_grav = {story: op.nodeDisp(node, 1)  # main update: bottom gravity disp
                                    for story, node in STORY_BOTTOM_NODES.items()}

        self.drift_protocol = build_drift_protocol(settings["drift_peaks"],
                                                   settings["cycles_per_level"])
        self.completed_target_drifts = []
        self.cyclic_failure = None
        self.extension_ran = False
        self.post_failure_summary = {"status": "not_run_no_cyclic_failure", "accepted_steps": 0}
        self.directional_anchors = {}

        # Recorded history. The first roof row is the gravity reference; each
        # accepted solver step adds one roof row and five story rows sharing a
        # step_index. Reversal lists hold only targets that were reached.
        self.results = [{
            "step_index": 0,
            "loading_stage": "gravity_reference",
            "target_id": None,
            self.target_column: 0.0,
            "roof_disp_mm": self.u_grav_roof,
            "roof_drift": 0.0,
            "base_shear": 0.0,
            "is_reversal": False,
            "record_type": "initial",
        }]
        self.story_results = []
        self.base_reversal_results = []
        self.story_reversal_results = []
        # Labels copied into every recorded row.
        self.active_loading_stage = "main_cyclic"
        self.active_target_id = None
        self.active_target_drift = np.nan

        self.apply_lateral_pattern()
        print(f"Gravity reference at node {GRAVITY_REFERENCE_NODE} = {self.u_grav_roof:.4f} mm; "
              f"displacement-control node = {CONTROL_NODE}")
        print(f"{run_name}: floor forces, Floor 1 to roof = "
              f"{np.round(self.cyclic_floor_weights, 6).tolist()} "
              f"(base shear = load factor x {self.active_net_lateral_load:.6f})", flush=True)

    # ---- loading and measurement -----------------------------------------

    def apply_lateral_pattern(self):
        """Add the cyclic floor-force pattern to the OpenSees domain.

        PURPOSE: Define the lateral loads whose load factor the displacement-
            controlled analysis will scale.
        INPUTS:
            None (uses self.cyclic_floor_weights and FLOOR_NODES).
        PROCESS:
            timeSeries Linear 100; pattern Plain 100; one horizontal nodal
            load (weight, 0, 0) at each floor node.
        OUTPUTS:
            None; the domain gains time series and load pattern 100.
        ASSUMPTIONS:
            Tag 100 is not already used by another pattern.
        """
        op.timeSeries("Linear", LATERAL_PATTERN_TAG)
        op.pattern("Plain", LATERAL_PATTERN_TAG, LATERAL_PATTERN_TAG)
        # INPUT:      FLOOR_NODES, self.cyclic_floor_weights
        # OPERATION:  add the horizontal reference load of one floor
        # OUTPUT:     nodal loads in pattern 100
        # STOPS WHEN: all five floors are loaded
        for node, weight in zip(FLOOR_NODES, self.cyclic_floor_weights):
            op.load(node, float(weight), 0.0, 0.0)  # main update: floor load

    def story_displacement(self, story):
        """Interstory displacement of one story relative to the gravity state, mm.

        PURPOSE: Measure story drift from zero at gravity equilibrium.
        INPUTS:
            story : int, 1 to 5.
        PROCESS:
            (u_top - u_bottom) now minus (u_top - u_bottom) at gravity.
        OUTPUTS:
            float, mm; positive when the top moves right relative to the bottom.
        ASSUMPTIONS:
            Uses the rightmost primary-frame column line (nodes 20x043).
        """
        top = STORY_TOP_NODES[story]
        bottom = STORY_BOTTOM_NODES[story]
        return ((op.nodeDisp(top, 1) - op.nodeDisp(bottom, 1))
                - (self.story_top_u_grav[story] - self.story_bottom_u_grav[story]))

    def record_step(self, record_type="accepted_solver_step"):
        """Check one converged step and store its roof row and five story rows.

        PURPOSE: Keep only physically valid, equilibrium-checked steps.
        INPUTS:
            record_type : str label stored with the rows.
        PROCESS:
            1. Read roof displacement and load factor; reject NaN/inf or a
               load factor above MAX_LOAD_FACTOR.
            2. Floor loads = frozen + factor * active weights; expected story
               shear = sum of floor loads at and above each story.
            3. For each story measure displacement and column shear; reject
               the step if any value is not finite or the shear differs from
               the expected shear by more than EQUILIBRIUM_TOLERANCE_KN.
            4. Append the roof row and the five story rows together.
        OUTPUTS:
            int, 0 if the step was stored, -1 if it was rejected (nothing is
            stored for a rejected step).
        ASSUMPTIONS:
            The solver has just converged; base shear = frozen base shear +
            load factor * sum(active weights).
        """
        u_roof = op.nodeDisp(CONTROL_NODE, CONTROL_DOF)
        lateral_load_factor = op.getLoadFactor(self.lateral_pattern_tag)
        v_base = self.frozen_base_shear + lateral_load_factor * self.active_net_lateral_load
        if not np.isfinite(u_roof) or not np.isfinite(lateral_load_factor):
            return -1
        if abs(lateral_load_factor) > MAX_LOAD_FACTOR:
            return -1
        roof_drift = (u_roof - self.u_grav_roof) / ROOF_HEIGHT_MM

        floor_loads = self.frozen_floor_loads + lateral_load_factor * self.active_floor_weights
        # INPUT:      floor_loads - applied floor forces, kN, Floor 1 to roof
        # OPERATION:  cumulative sum from the roof downwards (vectorised)
        # OUTPUT:     expected_shears - story shear, kN, Story 1 to 5
        # STOPS WHEN: all five stories are summed
        expected_shears = np.cumsum(floor_loads[::-1])[::-1]  # main update: story shear demand

        step_story_rows = []
        # INPUT:      STORIES, current OpenSees state
        # OPERATION:  measure and check one story; build its row
        # OUTPUT:     step_story_rows - five rows (kept only if all pass)
        # STOPS WHEN: all stories pass, or one fails (return -1)
        for story in STORIES:
            interstory_disp = self.story_displacement(story)
            story_drift = interstory_disp / STORY_HEIGHTS_MM[story]
            primary_force, pdelta_force, story_force = story_force_components(story)
            if not np.isfinite(interstory_disp) or not np.isfinite(story_force):
                return -1
            if abs(story_force - expected_shears[story - 1]) > EQUILIBRIUM_TOLERANCE_KN:
                print(f"Rejected Story {story}: force balance error exceeds "
                      f"{EQUILIBRIUM_TOLERANCE_KN} kN.", flush=True)
                return -1
            step_story_rows.append({  # main update: one validated story row
                "step_index": len(self.results),
                "loading_stage": self.active_loading_stage,
                "target_id": self.active_target_id,
                self.target_column: self.active_target_drift,
                "story": story,
                "roof_disp_mm": u_roof,
                "roof_drift": roof_drift,
                "top_node": STORY_TOP_NODES[story],
                "bottom_node": STORY_BOTTOM_NODES[story],
                DISPLACEMENT: interstory_disp,
                "story_drift": story_drift,
                "primary_frame_restoring_force": primary_force,
                "pdelta_restoring_force": pdelta_force,
                FORCE: story_force,
                "applied_floor_load_kN": floor_loads[story - 1],
                "expected_story_shear_kN": expected_shears[story - 1],
                "equilibrium_error_kN": story_force - expected_shears[story - 1],
                "is_reversal": False,
                "record_type": record_type,
            })

        self.results.append({
            "step_index": len(self.results),
            "loading_stage": self.active_loading_stage,
            "target_id": self.active_target_id,
            self.target_column: self.active_target_drift,
            "roof_disp_mm": u_roof,
            "roof_drift": roof_drift,
            "base_shear": v_base,
            "lateral_load_factor": lateral_load_factor,
            "is_reversal": False,
            "record_type": record_type,
        })
        self.story_results.extend(step_story_rows)
        return 0

    def record_load_reversal(self, target_id, target_drift):
        """Store the building and story state at a reached drift target.

        PURPOSE: Collect the load-reversal points from which backbones are built.
        INPUTS:
            target_id : int, position of the target in the protocol.
            target_drift : float, signed target drift (roof or story), fraction.
        PROCESS:
            1. Append a base row (roof displacement, roof drift, base shear).
            2. Tag the latest roof row as a reversal.
            3. For each story append a reversal row and tag that story's
               latest history row, so compact CSVs keep the exact point.
        OUTPUTS:
            None; base_reversal_results and story_reversal_results grow.
        ASSUMPTIONS:
            Called only after the target was actually reached.
        """
        u_roof = op.nodeDisp(CONTROL_NODE, CONTROL_DOF)
        roof_drift = (u_roof - self.u_grav_roof) / ROOF_HEIGHT_MM
        lateral_load_factor = op.getLoadFactor(self.lateral_pattern_tag)
        base_shear = self.frozen_base_shear + lateral_load_factor * self.active_net_lateral_load
        self.base_reversal_results.append({
            "loading_stage": self.active_loading_stage,
            "target_id": target_id,
            self.target_column: target_drift,
            "roof_disp_mm": u_roof,
            "roof_drift": roof_drift,
            "base_shear": base_shear,
            "lateral_load_factor": lateral_load_factor,
        })
        if self.results:
            self.results[-1]["is_reversal"] = True
            self.results[-1]["record_type"] = self.reversal_record_type

        # INPUT:      STORIES, current OpenSees state
        # OPERATION:  store one story's reversal point; tag its history row
        # OUTPUT:     story_reversal_results grows by five rows
        # STOPS WHEN: all five stories are stored
        for story in STORIES:
            interstory_disp = self.story_displacement(story)
            primary_force, pdelta_force, story_force = story_force_components(story)
            self.story_reversal_results.append({  # main update: one reversal row
                "loading_stage": self.active_loading_stage,
                "target_id": target_id,
                self.target_column: target_drift,
                "story": story,
                DISPLACEMENT: interstory_disp,
                "story_drift": interstory_disp / STORY_HEIGHTS_MM[story],
                "primary_frame_restoring_force": primary_force,
                "pdelta_restoring_force": pdelta_force,
                FORCE: story_force,
            })
            # INPUT:      story_results, newest first
            # OPERATION:  find this story's latest history row
            # OUTPUT:     that row tagged as a reversal
            # STOPS WHEN: the row is found (break) or the history is exhausted
            for history_row in reversed(self.story_results):
                if history_row["story"] == story:
                    history_row["is_reversal"] = True  # main update: tag reversal
                    history_row["record_type"] = self.reversal_record_type
                    break

    # ---- moving to one target ---------------------------------------------

    def run_to_roof_target(self, target_disp, dU_abs):
        """Move the roof to an absolute displacement in small converged steps.

        PURPOSE: Reach one roof-drift target (height and first-mode patterns).
        INPUTS:
            target_disp : float, absolute target displacement of node 306, mm.
            dU_abs : float, nominal increment magnitude, mm.
        PROCESS:
            Repeat: increment = sign(remaining) * min(dU_abs, |remaining|);
            try_one_increment(); record_step(). The last increment is
            clipped so the target is met without overshoot.
        OUTPUTS:
            int, 0 when |remaining| < 1e-6 mm; the solver code if an
            increment cannot converge; -1 if a step is rejected or the step
            limit is exceeded.
        ASSUMPTIONS:
            Step limit = max(estimated steps + 5000, 30000), which allows for
            subdivided retries.
        """
        start_disp = op.nodeDisp(CONTROL_NODE, CONTROL_DOF)
        estimated_steps = int(np.ceil(abs(target_disp - start_disp) / dU_abs))
        max_steps = max(estimated_steps + 5000, 30000)
        # INPUT:      target_disp, dU_abs, current roof displacement
        # OPERATION:  one converged, recorded roof increment toward the target
        # OUTPUT:     results / story_results grow by one step
        # STOPS WHEN: target reached, solver failure, rejected step or max_steps
        for step_count in range(max_steps):
            current = op.nodeDisp(CONTROL_NODE, CONTROL_DOF)
            remaining = target_disp - current
            if abs(remaining) < 1.0e-6:
                return 0
            direction = 1.0 if remaining > 0.0 else -1.0
            dU = direction * min(dU_abs, abs(remaining))
            ok = try_one_increment(dU)
            if ok != 0:
                current_u = op.nodeDisp(CONTROL_NODE, CONTROL_DOF)
                current_drift = (current_u - self.u_grav_roof) / ROOF_HEIGHT_MM
                target_drift = (target_disp - self.u_grav_roof) / ROOF_HEIGHT_MM
                print(f"Failed at U = {current_u:.4f} mm, "
                      f"current drift = {current_drift * 100:.3f}%, "
                      f"target drift = {target_drift * 100:.3f}%")
                return ok
            if self.record_step() != 0:  # main update: store the accepted step
                print("Stopped because response became non-finite or unrealistic.")
                return -1
            if step_count % 200 == 0:
                print(f"    step {step_count}, U = {op.nodeDisp(CONTROL_NODE, CONTROL_DOF):.3f} mm, "
                      f"target = {target_disp:.3f} mm")
        print("Failed: maximum number of pushover increments exceeded.")
        return -1

    def run_to_story_target(self, target_mm, roof_step_mm):
        """Move the roof until the target story reaches a drift target.

        PURPOSE: Reach one story-drift target (Story 4/5 modal patterns).
            OpenSees controls the roof, so the roof step is steered by the
            measured gain d(story displacement) / d(roof displacement).
        INPUTS:
            target_mm : float, target interstory displacement of the target
                story relative to gravity, mm.
            roof_step_mm : float, largest roof increment, mm.
        PROCESS:
            Repeat: without a usable gain, move 0.05 mm (at most roof_step_mm)
            toward the target; with a gain, move the roof by
            remaining / gain (between 0.002 mm and roof_step_mm). Record the
            step and update the gain from the last accepted movement.
        OUTPUTS:
            int, 0 when |remaining| <= STORY_TARGET_TOLERANCE_MM; the solver
            code on failure; -2 rejected step; -3 the story stopped
            approaching the target for STORY_TARGET_MAX_AWAY_STEPS steps;
            -4 roof drift beyond STORY_TARGET_ROOF_DRIFT_LIMIT; -5 step limit.
        ASSUMPTIONS:
            An unreached target is never recorded as a reversal.
        """
        prior_local = self.story_displacement(self.target_story)
        prior_roof = op.nodeDisp(CONTROL_NODE, CONTROL_DOF)
        gain = None
        away_steps = 0
        # INPUT:      target_mm, roof_step_mm, measured gain
        # OPERATION:  one converged, recorded roof increment steered toward
        #             the story target
        # OUTPUT:     results / story_results grow by one step
        # STOPS WHEN: target reached, or one of the stop conditions above
        for step_count in range(STORY_TARGET_MAX_STEPS_PER_LEG):
            current = self.story_displacement(self.target_story)
            remaining = target_mm - current
            if abs(remaining) <= STORY_TARGET_TOLERANCE_MM:
                return 0
            if gain is None or not np.isfinite(gain) or abs(gain) < 1.0e-4:
                # No usable story/roof gain yet: move cautiously toward the target.
                roof_direction = np.sign(remaining)
                magnitude = min(roof_step_mm, 0.05)
            else:
                roof_direction = np.sign(remaining / gain)
                magnitude = min(roof_step_mm, max(0.002, abs(remaining / gain)))
            ok = try_one_increment(float(roof_direction * magnitude))
            if ok != 0:
                print(f"Local target failed: Story {self.target_story} at {current:.4f} mm; "
                      f"requested {target_mm:.4f} mm")
                return ok
            new_local = self.story_displacement(self.target_story)
            new_roof = op.nodeDisp(CONTROL_NODE, CONTROL_DOF)
            if self.record_step() != 0:  # main update: store the accepted step
                return -2
            local_change = new_local - prior_local
            roof_change = new_roof - prior_roof
            if abs(roof_change) > 1.0e-10 and abs(local_change) > 1.0e-8:
                gain = local_change / roof_change
            if abs(target_mm - new_local) >= abs(remaining) - 1.0e-7:
                away_steps += 1
            else:
                away_steps = 0
            if away_steps >= STORY_TARGET_MAX_AWAY_STEPS:
                print(f"Story {self.target_story} drift stopped advancing toward "
                      f"{target_mm:.4f} mm at roof {new_roof:.4f} mm")
                return -3
            if abs((new_roof - self.u_grav_roof) / ROOF_HEIGHT_MM) > STORY_TARGET_ROOF_DRIFT_LIMIT:
                print(f"Roof drift exceeded {STORY_TARGET_ROOF_DRIFT_LIMIT * 100:.0f}% safety stop")
                return -4
            prior_local, prior_roof = new_local, new_roof
            if step_count % 1000 == 0:
                print(f"    step {step_count}: Story {self.target_story} = {new_local:.3f} mm, "
                      f"target = {target_mm:.3f} mm", flush=True)
        print("Local target step limit reached")
        return -5

    # ---- the cyclic protocol --------------------------------------------------

    def run_cyclic_protocol(self):
        """Run every drift target of the protocol until done or a target fails.

        PURPOSE: Perform the cyclic pushover and collect reversal points.
        INPUTS:
            None (uses self.drift_protocol and the settings).
        PROCESS:
            For each target: label new rows with it; move to it
            (run_to_roof_target or run_to_story_target); if reached, record
            the reversal - and, when the Story 5 extension is enabled, save a
            solver checkpoint of the latest positive (tag 11) or negative
            (tag 12) reversal; if not reached, mark the failure and stop.
        OUTPUTS:
            None; fills the history, completed_target_drifts and, on
            failure, cyclic_failure.
        ASSUMPTIONS:
            Every accepted step is kept, including those of the unfinished
            final target; only reached targets become reversal points.
        """
        keep_anchors = self.settings["story5_extension_after_failure"]
        if keep_anchors:
            # File database used only to restore the opposite-direction anchor.
            self.checkpoint_dir.mkdir(parents=True, exist_ok=True)
            op.database("File", str(self.checkpoint_dir / "cyclic_checkpoint"))
        number_of_targets = len(self.drift_protocol)
        # INPUT:      self.drift_protocol - signed target drifts
        # OPERATION:  move to one target and record its reversal
        # OUTPUT:     history rows, reversal rows, completed_target_drifts
        # STOPS WHEN: all targets are completed or one cannot be reached
        for target_id, drift in enumerate(self.drift_protocol):
            self.active_loading_stage = "main_cyclic"
            self.active_target_id = target_id
            self.active_target_drift = drift
            roof_step_mm = roof_step_for_target(drift)
            if self.roof_control:
                target_disp = self.u_grav_roof + drift * ROOF_HEIGHT_MM
                print(f"[{target_id + 1}/{number_of_targets}] target roof drift = "
                      f"{drift * 100:+.3f} % (roof displacement {target_disp:.3f} mm)", flush=True)
                ok = self.run_to_roof_target(target_disp, roof_step_mm)
            else:
                target_mm = drift * STORY_HEIGHTS_MM[self.target_story]
                print(f"[{target_id + 1}/{number_of_targets}] target Story {self.target_story} "
                      f"drift = {drift * 100:+.3f} % ({target_mm:.3f} mm)", flush=True)
                ok = self.run_to_story_target(target_mm, roof_step_mm)
            if ok != 0:
                self.mark_cyclic_failure(target_id, drift, ok)
                break
            self.completed_target_drifts.append(drift)  # main update: target reached
            self.record_load_reversal(target_id, drift)
            if keep_anchors:
                anchor_sign = 1 if drift > 0 else -1
                op.save(11 if anchor_sign > 0 else 12)
                self.directional_anchors[anchor_sign] = {
                    "target_id": target_id,
                    "target_roof_drift": drift,
                    "roof_drift": self.results[-1]["roof_drift"],
                    "source": "completed_cyclic_reversal",
                }

    def mark_cyclic_failure(self, target_id, drift, solver_code):
        """Record where and why the cyclic protocol stopped.

        PURPOSE: Keep the accepted path intact and describe the failed target.
        INPUTS:
            target_id : int, protocol position of the unreached target.
            drift : float, its signed target drift (fraction).
            solver_code : int, non-zero return code of the target leg.
        PROCESS:
            1. Label the last accepted roof row and its five story rows
               "cyclic_failure_boundary".
            2. Store failed target, last accepted drift, accepted step count
               and solver code in self.cyclic_failure.
        OUTPUTS:
            None; sets self.cyclic_failure.
        ASSUMPTIONS:
            No accepted row is deleted; the unreached target is not a reversal.
        """
        print(f"Analysis stopped before completing target drift {drift * 100:.3f}%.")
        if self.completed_target_drifts:
            print(f"Last completed target drift = {self.completed_target_drifts[-1] * 100:.3f}%")
        if len(self.results) > 1:
            self.results[-1]["record_type"] = "cyclic_failure_boundary"
            # INPUT:      the five story rows of the last accepted step
            # OPERATION:  relabel one row
            # OUTPUT:     rows marked as the failure boundary
            # STOPS WHEN: all five rows are relabelled
            for history_row in self.story_results[-len(STORIES):]:
                history_row["record_type"] = "cyclic_failure_boundary"  # main update: boundary label
        failure = {"failed_target_id": target_id}
        if self.roof_control:
            failure["failed_target_roof_drift"] = drift
            failure["last_accepted_roof_drift"] = self.results[-1]["roof_drift"]
        else:
            failure["failed_target_story_drift"] = drift
            failure["last_accepted_target_story_drift"] = (
                self.story_displacement(self.target_story) / STORY_HEIGHTS_MM[self.target_story])
        failure["accepted_cyclic_steps"] = len(self.results) - 1
        failure["solver_code"] = solver_code
        self.cyclic_failure = failure

    # ---- post-failure Story 5 extension (height pattern) ----------------------

    def replace_with_story5_opposite_increment_pattern(self):
        """Freeze the cyclic floor forces and add the Story 5 probe pattern.

        PURPOSE: Continue from the converged cyclic state with loads that
            increase Story 5 shear while unloading Stories 1-4.
        INPUTS:
            None (uses the current load factor of the active pattern).
        PROCESS:
            1. frozen floor loads = current load factor * cyclic weights;
               frozen base shear = load factor * sum(cyclic weights).
            2. loadConst at time 0, then add Linear series / Plain pattern
               101 with floor increments (0, 0, 0, -2, +1): story-shear
               increments (-1, -1, -1, -1, +1); net base-shear weight -1.
        OUTPUTS:
            dict {floor node: increment weight}.
        ASSUMPTIONS:
            Supports, elements, materials and control node are unchanged.
        """
        self.frozen_cyclic_load_factor = op.getLoadFactor(self.lateral_pattern_tag)
        self.frozen_floor_loads = self.frozen_cyclic_load_factor * self.cyclic_floor_weights
        self.active_floor_weights = np.array(STORY5_EXTENSION_FLOOR_WEIGHTS)
        self.frozen_base_shear = self.frozen_cyclic_load_factor * float(self.cyclic_floor_weights.sum())
        op.loadConst("-time", 0.0)
        self.lateral_pattern_tag = EXTENSION_PATTERN_TAG
        op.timeSeries("Linear", EXTENSION_PATTERN_TAG)
        op.pattern("Plain", EXTENSION_PATTERN_TAG, EXTENSION_PATTERN_TAG)
        # INPUT:      FLOOR_NODES, self.active_floor_weights
        # OPERATION:  add one non-zero floor increment load
        # OUTPUT:     nodal loads in pattern 101
        # STOPS WHEN: all five floors are checked
        for node, weight in zip(FLOOR_NODES, self.active_floor_weights):
            if weight:
                op.load(node, float(weight), 0.0, 0.0)  # main update: probe load
        self.active_net_lateral_load = float(self.active_floor_weights.sum())
        return dict(zip(FLOOR_NODES, self.active_floor_weights.tolist()))

    def try_story5_force_increment(self, dforce, max_story_step):
        """Apply one load-controlled Story 5 probe increment.

        PURPOSE: Follow the post-peak Story 5 path, where the roof first moves
            back while Story 5 keeps growing (so roof displacement control
            cannot be used).
        INPUTS:
            dforce : float, signed load-factor increment of pattern 101, kN.
            max_story_step : float, largest accepted Story 5 movement, mm.
        PROCESS:
            For force divisors 1, 5, 10, 20, 100, 1000 and every algorithm:
            LoadControl step with the NormDispAndUnbalance test. A failed
            (uncommitted) solve is retried smaller; a converged step is kept
            only if Story 5 moved by at most max_story_step in the sign of
            dforce and record_step() accepts it.
        OUTPUTS:
            int, 0 accepted; -2 a converged step moved too far or the wrong
            way (it cannot be undone, so the probe stops); -1 no convergence.
        ASSUMPTIONS:
            Material states are never restored from a checkpoint to undo a
            committed trial.
        """
        start = self.story_displacement(5)
        # INPUT:      force divisors
        # OPERATION:  try one probe force size with every algorithm
        # OUTPUT:     0 / -2 at the first converged trial
        # STOPS WHEN: a trial converges or every size has failed
        for divisor in (1.0, 5.0, 10.0, 20.0, 100.0, 1000.0):
            trial_force = dforce / divisor
            # INPUT:      ALGORITHMS
            # OPERATION:  one LoadControl step with one algorithm
            # OUTPUT:     converged or failed trial
            # STOPS WHEN: a trial converges or all algorithms fail
            for algo in ALGORITHMS:
                setup_static_analysis(0.0, "NormDispIncr", 1.0e-7, 150, algo)
                # Displacement corrections and residual forces must both converge.
                op.test("NormDispAndUnbalance", 1.0e-7, 0.01, 150, 0)
                op.integrator("LoadControl", trial_force)
                if op.analyze(1) != 0:
                    continue
                change = self.story_displacement(5) - start
                if (abs(change) <= max_story_step + 1.0e-6
                        and change * dforce >= -1.0e-10
                        and self.record_step("accepted_story5_opposite_increment") == 0):  # main update
                    return 0
                return -2
        return -1

    def run_post_failure_story5_extension(self, direction):
        """Probe one direction of Story 5 from the current converged state.

        PURPOSE: Extend the Story 5 force-displacement response beyond the
            range reached by the failed roof-drift protocol.
        INPUTS:
            direction : +1 (positive Story 5 shear) or -1 (negative).
        PROCESS:
            1. Freeze the cyclic loads and add pattern 101.
            2. Repeat load-controlled increments; the force step is the
               smaller of 0.05 kN and a secant-stiffness estimate for a
               quarter of the remaining (<= 1 mm) movement.
            3. Stop at |Story 5 displacement| = 120 mm, non-convergence or
               STORY5_EXTENSION_MAX_STEPS.
            4. Label the branch end point and summarise the branch.
        OUTPUTS:
            dict, branch summary (status, settings, start/end values).
        ASSUMPTIONS:
            Rows are recorded with loading_stage "post_failure_story5_extension"
            and target_id "story5_positive_probe" / "story5_negative_probe".
        """
        self.active_loading_stage = EXTENSION_STAGE
        self.active_target_id = "story5_positive_probe" if direction > 0 else "story5_negative_probe"
        self.active_target_drift = np.nan
        floor_weights = self.replace_with_story5_opposite_increment_pattern()
        start_result_index = len(self.results)
        start_story5_displacement = self.story_displacement(5)
        # INPUT:      floor_weights - {node: increment weight}
        # OPERATION:  convert one node tag to a JSON key
        # OUTPUT:     {str(node): weight}
        # STOPS WHEN: all five floors are converted
        floor_increment_weights = {str(node): weight  # main update: one JSON entry
                                   for node, weight in floor_weights.items()}
        summary = {
            "status": "running",
            "desired_story5_direction": "positive" if direction > 0.0 else "negative",
            "integrator": "LoadControl",
            "loading_definition": "dV1..4 = -dF; dV5 = +dF",
            "loaded_roof_node": FLOOR_NODES[-1],
            "cyclic_control_and_roof_monitor_node": CONTROL_NODE,
            "gravity_reference_node": GRAVITY_REFERENCE_NODE,
            "story5_limit_mm": STORY5_EXTENSION_LIMIT_MM,
            "nominal_force_increment_kN": STORY5_EXTENSION_FORCE_INCREMENT_KN,
            "maximum_accepted_story5_step_mm": STORY5_EXTENSION_MAX_STORY_STEP_MM,
            "floor_increment_weights": floor_increment_weights,
            "story_shear_increment_weights": [-1.0, -1.0, -1.0, -1.0, 1.0],
            "roof_load_weight": 1.0,
            "net_lateral_load_weight": self.active_net_lateral_load,
            "frozen_cyclic_load_factor_kN": self.frozen_cyclic_load_factor,
            "frozen_base_shear_kN": self.frozen_base_shear,
            "accepted_steps": 0,
            "branch_id": self.active_target_id,
            "story5_displacement_at_cyclic_boundary_mm": start_story5_displacement,
        }

        # |dF / dU5| estimated from accepted steps; limits the next force step.
        secant_stiffness = 1.0
        # INPUT:      direction, current Story 5 displacement
        # OPERATION:  one accepted load-controlled probe step
        # OUTPUT:     history rows of the extension branch
        # STOPS WHEN: 120 mm reached, non-convergence, or the step limit
        for step_index in range(STORY5_EXTENSION_MAX_STEPS):
            remaining = STORY5_EXTENSION_LIMIT_MM - direction * self.story_displacement(5)
            if remaining <= 1.0e-5:
                summary["status"] = "story5_limit_reached"
                break
            next_force = min(STORY5_EXTENSION_FORCE_INCREMENT_KN,
                             .25 * min(remaining, STORY5_EXTENSION_MAX_STORY_STEP_MM) * secant_stiffness)
            previous_displacement = self.story_displacement(5)
            previous_factor = op.getLoadFactor(self.lateral_pattern_tag)
            ok = self.try_story5_force_increment(
                direction * max(next_force, 1.0e-10),
                min(STORY5_EXTENSION_MAX_STORY_STEP_MM, remaining),
            )
            if ok != 0:
                summary["status"] = "nonconvergence"
                summary["failure_roof_drift"] = (
                    op.nodeDisp(CONTROL_NODE, CONTROL_DOF) - self.u_grav_roof) / ROOF_HEIGHT_MM
                break
            summary["accepted_steps"] += 1  # main update: one more accepted probe step
            displacement_change = abs(self.story_displacement(5) - previous_displacement)
            if displacement_change > 1.0e-12:
                secant_stiffness = (abs(op.getLoadFactor(self.lateral_pattern_tag) - previous_factor)
                                    / displacement_change)
            story5_displacement = self.story_results[-1][DISPLACEMENT]
            if step_index % 200 == 0:
                print(f"Story 5 extension step {step_index}: "
                      f"displacement = {story5_displacement:.6f} mm", flush=True)
            if direction * story5_displacement >= STORY5_EXTENSION_LIMIT_MM:
                summary["status"] = "story5_limit_reached"
                break
        else:
            summary["status"] = "step_limit"

        if len(self.results) > start_result_index:
            self.results[-1]["record_type"] = "extension_branch_endpoint"
            # INPUT:      the five story rows of the branch's last step
            # OPERATION:  relabel one row
            # OUTPUT:     rows marked as the branch end point
            # STOPS WHEN: all five rows are relabelled
            for row in self.story_results[-len(STORIES):]:
                row["record_type"] = "extension_branch_endpoint"  # main update: end label

        # Each roof row after the gravity row owns five story rows.
        extension_results = self.results[start_result_index:]
        extension_story_results = self.story_results[(start_result_index - 1) * len(STORIES):]
        if extension_results:
            summary["roof_drift_start"] = extension_results[0]["roof_drift"]
            summary["roof_drift_end"] = extension_results[-1]["roof_drift"]
        # INPUT:      extension_story_results
        # OPERATION:  keep one row if it belongs to Story 5
        # OUTPUT:     story5_points - Story 5 rows of this branch
        # STOPS WHEN: every row is checked
        story5_points = [row for row in extension_story_results if row["story"] == 5]  # main update: filter
        if story5_points:
            summary["story5_displacement_start_mm"] = story5_points[0][DISPLACEMENT]
            summary["story5_displacement_end_mm"] = story5_points[-1][DISPLACEMENT]
        return summary

    def run_story5_extension_probes(self):
        """Run both independent Story 5 probes after a roof-drift failure.

        PURPOSE: Extend Story 5 in the failed direction from the failure
            boundary, and in the opposite direction from the last completed
            reversal of that sign.
        INPUTS:
            None (uses self.cyclic_failure and the saved checkpoints).
        PROCESS:
            1. Save the failure-boundary state (checkpoint tag 13).
            2. Probe the failed direction from the current state.
            3. Remove pattern 101, restore the opposite anchor (tag 11 or 12)
               and probe the opposite direction.
            4. Combine both branch summaries.
        OUTPUTS:
            None; sets post_failure_summary and extension_ran.
        ASSUMPTIONS:
            The two probes are independent continuations, not one cycle.
        """
        failure_direction = 1.0 if self.cyclic_failure["failed_target_roof_drift"] > 0 else -1.0
        op.save(13)
        branch_summaries = {}
        first_branch = self.run_post_failure_story5_extension(failure_direction)
        first_branch["anchor"] = dict(self.cyclic_failure,
                                      source="last_converged_cyclic_failure_boundary")
        branch_summaries["positive" if failure_direction > 0 else "negative"] = first_branch

        opposite_direction = -int(failure_direction)
        opposite_name = "positive" if opposite_direction > 0 else "negative"
        if opposite_direction in self.directional_anchors:
            op.wipeAnalysis()
            op.remove("loadPattern", EXTENSION_PATTERN_TAG)
            op.remove("timeSeries", EXTENSION_PATTERN_TAG)
            op.restore(11 if opposite_direction > 0 else 12)
            self.lateral_pattern_tag = LATERAL_PATTERN_TAG
            second_branch = self.run_post_failure_story5_extension(opposite_direction)
            second_branch["anchor"] = self.directional_anchors[opposite_direction]
            branch_summaries[opposite_name] = second_branch
        else:
            branch_summaries[opposite_name] = {"status": "missing_cyclic_anchor", "accepted_steps": 0}

        # INPUT:      branch_summaries
        # OPERATION:  test one branch's status
        # OUTPUT:     True if every branch reached the 120 mm limit
        # STOPS WHEN: a branch fails the test or all are checked
        both_reached = all(branch["status"] == "story5_limit_reached"  # main test: limit reached
                           for branch in branch_summaries.values())
        # INPUT:      branch_summaries
        # OPERATION:  add one branch's accepted step count
        # OUTPUT:     total accepted extension steps
        # STOPS WHEN: every branch is added
        total_steps = sum(branch["accepted_steps"]  # main update: running total
                          for branch in branch_summaries.values())
        self.post_failure_summary = {
            "status": "both_story5_limits_reached" if both_reached else "incomplete_directional_extension",
            "branch_relationship": ("independent probes from separate converged cyclic "
                                    "states; not one continuous cycle"),
            "branches": branch_summaries,
            "accepted_steps": total_steps,
            "cyclic_failure": self.cyclic_failure,
        }
        self.extension_ran = True


# =============================================================================
# EXPORTS - history compaction
# =============================================================================

def interpolate_record_row(start, end, displacement_column, displacement):
    """Linearly interpolate one display row at a crossed 1-mm grid point.

    PURPOSE: Give compact CSV curves a point exactly on each 1-mm line.
    INPUTS:
        start, end : dict, two consecutive accepted rows.
        displacement_column : str, column that defines the grid.
        displacement : float, grid value between the two rows, mm.
    PROCESS:
        fraction = (displacement - start) / (end - start); every response
        column present in both rows is interpolated with that fraction;
        identifiers are copied from start.
    OUTPUTS:
        dict, the interpolated row with record_type
        "interpolated_1_mm_interval" and is_interpolated = True.
    ASSUMPTIONS:
        start and end differ in displacement_column. Interpolated rows are
        for display only - never solver results or reversal points.
    """
    displacement_range = end[displacement_column] - start[displacement_column]
    fraction = (displacement - start[displacement_column]) / displacement_range
    interpolated = dict(start)
    # INPUT:      response columns of start and end
    # OPERATION:  interpolate one column at the fraction
    # OUTPUT:     interpolated row values
    # STOPS WHEN: every listed column is processed
    for column in (
        "roof_disp_mm", "roof_drift", DISPLACEMENT, "story_drift",
        "primary_frame_restoring_force", "pdelta_restoring_force", FORCE,
        "base_shear", "lateral_load_factor", "applied_floor_load_kN",
        "expected_story_shear_kN", "equilibrium_error_kN",
    ):
        if column in start and column in end:
            interpolated[column] = start[column] + fraction * (end[column] - start[column])  # main update
    interpolated[displacement_column] = displacement
    interpolated["is_reversal"] = False
    interpolated["record_type"] = "interpolated_1_mm_interval"
    interpolated["is_interpolated"] = True
    return interpolated


def compact_history(dataframe, displacement_column, grid_origin):
    """Reduce an accepted history to 1-mm grid crossings and key points.

    PURPOSE: Make readable CSV curves while keeping every point that matters.
    INPUTS:
        dataframe : pandas.DataFrame of accepted rows in time order.
        displacement_column : str, grid variable (roof or story displacement).
        grid_origin : float, mm; grid lines are origin + k * 1 mm.
    PROCESS:
        1. Keep the first row.
        2. For each consecutive pair in the same loading stage (and the same
           probe branch), add an interpolated row at each crossed grid line,
           in travel order.
        3. Keep exact reversals, failure boundaries and branch end points.
        4. Keep the last row. An exact solver row replaces a grid row at the
           same displacement.
    OUTPUTS:
        pandas.DataFrame, the compact curve (with column is_interpolated).
    ASSUMPTIONS:
        Never interpolates across a stage change or between two
        independently restored probe branches.
    """
    if dataframe.empty:
        return dataframe.copy()
    full_rows = dataframe.to_dict("records")
    compact_rows = []

    def append_row(row):
        """Append a row, preferring an exact solver row over a duplicate grid row.

        PURPOSE: Avoid two rows at the same displacement in the compact curve.
        INPUTS:
            row : dict, candidate row.
        PROCESS:
            If the previous row has the same stage and displacement, replace
            it only when the new row is an exact (not interpolated) row.
        OUTPUTS:
            None; compact_rows is updated.
        ASSUMPTIONS:
            Displacements closer than 1e-8 mm are the same point.
        """
        row = dict(row)
        row.setdefault("is_interpolated", False)
        if (compact_rows
                and row.get("loading_stage") == compact_rows[-1].get("loading_stage")
                and abs(row[displacement_column] - compact_rows[-1][displacement_column]) < 1.0e-8):
            if not row.get("is_interpolated", False):
                compact_rows[-1] = row
            return
        compact_rows.append(row)

    append_row(full_rows[0])
    # INPUT:      full_rows - consecutive accepted rows
    # OPERATION:  add grid crossings between one pair, plus its key end point
    # OUTPUT:     compact_rows
    # STOPS WHEN: every consecutive pair is processed
    for start, end in zip(full_rows, full_rows[1:]):
        if (start.get("loading_stage") != end.get("loading_stage")
                or (end.get("loading_stage") == EXTENSION_STAGE
                    and start.get("target_id") != end.get("target_id"))):
            append_row(start)
            append_row(end)
            continue
        start_displacement = start[displacement_column]
        end_displacement = end[displacement_column]
        delta_displacement = end_displacement - start_displacement
        if abs(delta_displacement) > 1.0e-12:
            lower, upper = sorted((start_displacement, end_displacement))
            first_index = math.ceil((lower - grid_origin - 1.0e-10) / RECORDER_INTERVAL_MM)
            last_index = math.floor((upper - grid_origin + 1.0e-10) / RECORDER_INTERVAL_MM)
            # INPUT:      first_index, last_index
            # OPERATION:  convert one grid index to its displacement
            # OUTPUT:     grid_points, mm
            # STOPS WHEN: every crossed index is converted
            grid_points = [grid_origin + index * RECORDER_INTERVAL_MM  # main update: grid value
                           for index in range(first_index, last_index + 1)]
            if delta_displacement < 0.0:
                grid_points.reverse()
            # INPUT:      grid_points in travel order
            # OPERATION:  interpolate a row at one grid point
            # OUTPUT:     compact_rows grows
            # STOPS WHEN: every grid point is added
            for grid_point in grid_points:
                if lower - 1.0e-10 <= grid_point <= upper + 1.0e-10:
                    append_row(interpolate_record_row(  # main update: grid row
                        start, end, displacement_column, grid_point))
        if end.get("is_reversal", False) or end.get("record_type") in (
                "cyclic_failure_boundary", "extension_branch_endpoint"):
            append_row(end)  # main update: keep the exact key point
    append_row(full_rows[-1])
    return pd.DataFrame(compact_rows)


def clean_story_curve(df_story):
    """Remove invalid values and isolated force spikes from a story plot copy.

    PURPOSE: Prepare a story hysteresis for plotting and compact CSV export.
    INPUTS:
        df_story : pandas.DataFrame, accepted rows of one story.
    PROCESS:
        1. Drop rows with NaN/inf in the plotted columns.
        2. Drop |force| >= 1e4 kN and |story drift| > 8 %.
        3. Drop a point whose force jumps > 1500 kN at < 1e-4 mm movement.
    OUTPUTS:
        pandas.DataFrame, cleaned copy with a fresh index.
    ASSUMPTIONS:
        Presentation filter only; all_accepted_stories.csv keeps every row.
    """
    df_story = df_story.replace([np.inf, -np.inf], np.nan).dropna(
        subset=["roof_disp_mm", "roof_drift", DISPLACEMENT, "story_drift", FORCE]).copy()
    # INPUT:      df_story rows
    # OPERATION:  keep a row if force and drift are within plot limits (vectorised)
    # OUTPUT:     filtered df_story
    # STOPS WHEN: every row is tested
    df_story = df_story[abs(df_story[FORCE]) < 1.0e4]  # main update: force filter
    df_story = df_story[abs(df_story["story_drift"]) <= 0.08]
    # INPUT:      consecutive rows
    # OPERATION:  displacement and force change from the previous row (vectorised)
    # OUTPUT:     dx, dy, spike_mask
    # STOPS WHEN: every row is compared
    dx = df_story[DISPLACEMENT].diff().abs()
    dy = df_story[FORCE].diff().abs()
    spike_mask = (dx < 1.0e-4) & (dy > 1500.0)  # main update: spike test
    return df_story[~spike_mask].copy().reset_index(drop=True)


# =============================================================================
# EXPORTS - backbones, yield points, first-loading path
# =============================================================================

def branch_envelope(df_story, sign, target_column):
    """Envelope points of one loading direction of one story.

    PURPOSE: Select the backbone points of one direction.
    INPUTS:
        df_story : pandas.DataFrame, completed reversal rows of one story.
        sign : +1.0 (positive targets) or -1.0 (negative targets).
        target_column : str, "target_roof_drift" or "target_story_drift".
    PROCESS:
        Keep targets of that sign; for each target amplitude keep the row
        with the largest |story force| (repeated cycles differ).
    OUTPUTS:
        pandas.DataFrame, one row per amplitude, sorted by amplitude, with
        column target_abs_drift.
    ASSUMPTIONS:
        df_story contains reached targets only.
    """
    # INPUT:      df_story rows
    # OPERATION:  keep a row if its target has the requested sign (vectorised)
    # OUTPUT:     branch
    # STOPS WHEN: every row is tested
    branch = df_story[df_story[target_column] * sign > 0.0].copy()  # main update: sign filter
    if len(branch) == 0:
        return branch
    branch["target_abs_drift"] = abs(branch[target_column])
    keep_indices = []
    # INPUT:      branch grouped by target amplitude
    # OPERATION:  index of the largest |force| among one level's cycles
    # OUTPUT:     keep_indices
    # STOPS WHEN: every amplitude is processed
    for _, group in branch.groupby("target_abs_drift"):
        keep_indices.append(group[FORCE].abs().idxmax())  # main update: strongest cycle
    return branch.loc[keep_indices].copy().sort_values("target_abs_drift")


def pattern_backbone_points(story_reversal_df, backbone_stories, run_name):
    """Backbone points of the stories this pattern is meant to calibrate.

    PURPOSE: Produce <run>_backbone_points.csv - the backbone table.
    INPUTS:
        story_reversal_df : pandas.DataFrame, completed reversal rows with
            columns story, direction, target_abs_drift and the force.
        backbone_stories : tuple of int; all stories for roof-drift patterns,
            the target story for the Story 4/5 patterns.
        run_name : str, written in column source_pattern.
    PROCESS:
        For each story, direction and target amplitude keep the reversal
        with the largest |story force|; sort by story, direction, amplitude.
    OUTPUTS:
        pandas.DataFrame, columns source_pattern + the reversal columns.
    ASSUMPTIONS:
        The same envelope rule as the per-story backbone plots.
    """
    # INPUT:      story_reversal_df rows
    # OPERATION:  keep a row if its story is a backbone story (vectorised)
    # OUTPUT:     rows of the backbone stories
    # STOPS WHEN: every row is tested
    rows = story_reversal_df[story_reversal_df["story"].isin(backbone_stories)]  # main update: story filter
    if rows.empty:
        backbone = rows.copy()
    else:
        # INPUT:      rows grouped by story, direction and amplitude
        # OPERATION:  index of the largest |force| in one group
        # OUTPUT:     selected row labels
        # STOPS WHEN: every group is processed
        selected = rows.groupby(["story", "direction", "target_abs_drift"], sort=True)[FORCE].apply(
            lambda forces: forces.abs().idxmax())  # main update: strongest cycle per level
        backbone = rows.loc[selected.to_numpy()].sort_values(
            ["story", "direction", "target_abs_drift"]).reset_index(drop=True)
    backbone.insert(0, "source_pattern", run_name)
    return backbone


def calculate_yield_points(reversal_points, pattern_name, drift_reference):
    """Signed yield point of every story and direction from the envelopes.

    PURPOSE: Estimate yield (the envelope knee) for the ROM fallback rule.
    INPUTS:
        reversal_points : pandas.DataFrame with columns story, direction,
            target_abs_drift, interstory_disp_rel_gravity_mm,
            story_restoring_force (optional loading_stage, target_id, cycle).
        pattern_name : str, stored in each row.
        drift_reference : str, "roof" or "story_N", stored in each row.
    PROCESS:
        For each story (1-5) and direction:
        1. Envelope = largest |force| at each target level; keep levels
           <= YIELD_DRIFT_LIMIT (1.5 %).
        2. With at least 5 levels, add the origin, compute secant stiffness
           of consecutive segments, and pick the point shared by the two
           segments with the largest stiffness reduction.
    OUTPUTS:
        pandas.DataFrame, 10 rows (5 stories x 2 directions); failed rows
        keep NaN values and a status explaining why.
    ASSUMPTIONS:
        Matches backboneYieldPoint in the ROM loader. Only main-cyclic
        reversals are used; displacement must increase along the envelope.
    """
    if "loading_stage" in reversal_points:
        reversal_points = reversal_points[reversal_points["loading_stage"] == "main_cyclic"]
    rows = []
    # INPUT:      STORIES
    # OPERATION:  compute both directions of one story
    # OUTPUT:     rows - yield rows
    # STOPS WHEN: every story is processed
    for story in STORIES:
        story_points = reversal_points[reversal_points["story"] == story]
        # INPUT:      the two loading directions
        # OPERATION:  compute the yield point of one direction
        # OUTPUT:     one row appended to rows
        # STOPS WHEN: both directions are processed
        for direction in ("positive", "negative"):
            branch = story_points[story_points["direction"] == direction].copy()
            branch["target_abs_drift"] = branch["target_abs_drift"].abs()
            if not branch.empty:
                # INPUT:      branch grouped by target level
                # OPERATION:  index of the largest |force| in one level
                # OUTPUT:     envelope row labels
                # STOPS WHEN: every level is processed
                envelope_indices = branch.groupby("target_abs_drift")[FORCE].apply(
                    lambda forces: forces.abs().idxmax())  # main update: envelope choice
                branch = branch.loc[envelope_indices.to_numpy()]
            branch = branch[branch["target_abs_drift"] <= YIELD_DRIFT_LIMIT]
            branch = branch.sort_values("target_abs_drift").reset_index(drop=True)
            row = {
                "pattern_name": pattern_name,
                "story": story,
                "direction": direction,
                "drift_reference": drift_reference,
                "yield_method": "largest_envelope_stiffness_drop_through_1p5pct",
                "yield_displacement_mm": np.nan,
                "yield_restoring_force_kN": np.nan,
                "yield_target_abs_drift": np.nan,
                "source_target_id": np.nan,
                "source_cycle": np.nan,
                "stiffness_reduction_kN_per_mm": np.nan,
                "envelope_levels_through_1p5pct": len(branch),
                "status": "insufficient_envelope_levels",
            }
            if len(branch) < 5:
                rows.append(row)  # main update: report the missing yield point
                continue
            displacement = np.r_[0.0, branch[DISPLACEMENT].abs().to_numpy()]
            force = np.r_[0.0, branch[FORCE].abs().to_numpy()]
            # INPUT:      displacement, force - envelope with origin
            # OPERATION:  consecutive differences (vectorised)
            # OUTPUT:     displacement_steps, stiffness, reduction
            # STOPS WHEN: every segment is processed
            displacement_steps = np.diff(displacement)
            if not np.isfinite(displacement_steps).all() or np.any(displacement_steps <= 0.0):
                row["status"] = "nonincreasing_displacement"
                rows.append(row)
                continue
            stiffness = np.diff(force) / displacement_steps
            reduction = stiffness[:-1] - stiffness[1:]
            if not np.isfinite(reduction).all() or np.max(reduction) <= 0.0:
                row["status"] = "no_positive_stiffness_reduction"
                rows.append(row)
                continue
            # reduction[i] compares segment (i-1 -> i) with (i -> i+1); with the
            # origin prepended their shared point is envelope row i.
            point_index = int(np.argmax(reduction))
            point = branch.iloc[point_index]
            row.update({
                "yield_displacement_mm": float(point[DISPLACEMENT]),
                "yield_restoring_force_kN": float(point[FORCE]),
                "yield_target_abs_drift": float(point["target_abs_drift"]),
                "source_target_id": point.get("target_id", np.nan),
                "source_cycle": point.get("cycle", np.nan),
                "stiffness_reduction_kN_per_mm": float(reduction[point_index]),
                "status": "ok",
            })
            rows.append(row)
    return pd.DataFrame(rows)


def export_yield_points(reversal_points, output_path, pattern_name, drift_reference):
    """Write the ten signed yield points and report any that are missing.

    PURPOSE: Save backbone_data/yield_points.csv.
    INPUTS:
        reversal_points : pandas.DataFrame (see calculate_yield_points).
        output_path : Path of the CSV file.
        pattern_name, drift_reference : str, stored in each row.
    PROCESS:
        calculate_yield_points(), write the CSV, print failed rows.
    OUTPUTS:
        pandas.DataFrame, the yield table.
    ASSUMPTIONS:
        A missing yield point is reported, never invented.
    """
    yield_points = calculate_yield_points(reversal_points, pattern_name, drift_reference)
    write_csv(yield_points, output_path)
    failures = yield_points[yield_points["status"] != "ok"]
    if not failures.empty:
        # INPUT:      failures rows
        # OPERATION:  format one failed story/direction
        # OUTPUT:     text list for the console
        # STOPS WHEN: every failure is formatted
        print(f"Yield points incomplete in {output_path}: "
              + ", ".join(f"story {row.story} {row.direction} ({row.status})"  # main update
                          for row in failures.itertuples()))
    return yield_points


def build_first_loading_path(story_history):
    """Outward first-loading path of every story and direction.

    PURPOSE: Keep the small table the ROM's first-loading yield rule needs.
    INPUTS:
        story_history : pandas.DataFrame of accepted story rows with columns
            step_index, loading_stage, story, displacement and force.
    PROCESS:
        Using main-cyclic rows only, walk each story in step order and keep
        a row whenever it passes its previous extreme displacement in that
        direction (by more than 1e-9 mm).
    OUTPUTS:
        pandas.DataFrame with columns story, direction, step_index,
        interstory_disp_rel_gravity_mm, story_restoring_force (signed).
    ASSUMPTIONS:
        Post-failure probe rows start from a damaged state and are excluded.
    """
    columns = ["story", "direction", "step_index", DISPLACEMENT, FORCE]
    history = story_history
    if "loading_stage" in history:
        history = history[history["loading_stage"] == "main_cyclic"]
    if history.empty:
        return pd.DataFrame(columns=columns)
    rows = []
    # INPUT:      history grouped by story
    # OPERATION:  scan one story's steps in order
    # OUTPUT:     rows - first-loading points
    # STOPS WHEN: every story is scanned
    for story, story_rows in history.groupby("story", sort=True):
        story_rows = story_rows.sort_values("step_index")
        steps = story_rows["step_index"].to_numpy()
        displacement = story_rows[DISPLACEMENT].to_numpy()
        force = story_rows[FORCE].to_numpy()
        # INPUT:      the two directions as (sign, name)
        # OPERATION:  scan the story in one direction
        # OUTPUT:     rows for that direction
        # STOPS WHEN: both directions are scanned
        for sign, direction in ((1.0, "positive"), (-1.0, "negative")):
            reach = 0.0
            # INPUT:      steps, sign * displacement, sign * force
            # OPERATION:  keep a step that passes the previous extreme
            # OUTPUT:     rows grows; reach = new extreme, mm
            # STOPS WHEN: every step of the story is checked
            for step, d, f in zip(steps, sign * displacement, sign * force):
                if d > reach + 1e-9:
                    reach = d
                    rows.append((int(story), direction, int(step), sign * d, sign * f))  # main update
    return pd.DataFrame(rows, columns=columns)


def global_backbone_points(base_reversal_results, target_column):
    """Global backbone: largest |base shear| at each completed target level.

    PURPOSE: Summarise the global (base shear vs roof drift) envelope.
    INPUTS:
        base_reversal_results : list of dict, base rows from
            record_load_reversal().
        target_column : str, "target_roof_drift" or "target_story_drift".
    PROCESS:
        Number the cycles of each level and direction; for each direction
        and level keep the reversal with the largest |base shear|.
    OUTPUTS:
        pandas.DataFrame with columns direction, target_abs_drift, cycle,
        target_id, <target_column>, roof_disp_mm, roof_drift, base_shear;
        sorted by direction and level.
    ASSUMPTIONS:
        Main-cyclic reversals only.
    """
    columns = ["direction", "target_abs_drift", "cycle", "target_id", target_column,
               "roof_disp_mm", "roof_drift", "base_shear"]
    reversals = pd.DataFrame(base_reversal_results)
    if reversals.empty:
        return pd.DataFrame(columns=columns)
    reversals = reversals[reversals["loading_stage"] == "main_cyclic"].copy()
    # INPUT:      reversals rows
    # OPERATION:  amplitude, direction and cycle number of each row (vectorised)
    # OUTPUT:     columns target_abs_drift, direction, cycle
    # STOPS WHEN: every row is labelled
    reversals["target_abs_drift"] = reversals[target_column].abs()
    reversals["direction"] = np.where(reversals[target_column] > 0.0, "positive", "negative")
    reversals["cycle"] = reversals.groupby(["target_abs_drift", "direction"]).cumcount().add(1)
    # INPUT:      reversals grouped by direction and level
    # OPERATION:  index of the largest |base shear| in one group
    # OUTPUT:     selected row labels
    # STOPS WHEN: every group is processed
    selected = reversals.groupby(["direction", "target_abs_drift"], sort=True)["base_shear"].apply(
        lambda shear: shear.abs().idxmax())  # main update: strongest cycle per level
    envelope = reversals.loc[selected.to_numpy(), columns]
    return envelope.sort_values(["direction", "target_abs_drift"]).reset_index(drop=True)


def global_peak_values(curve):
    """Peak base shear and roof drift range of the main cyclic path.

    PURPOSE: Give the README and the comparison table headline numbers.
    INPUTS:
        curve : pandas.DataFrame of accepted roof rows (gravity + main cyclic).
    PROCESS:
        Largest and smallest base shear and their roof drifts; largest
        positive and negative roof drift.
    OUTPUTS:
        dict of floats (kN and drift fractions); empty if no cyclic rows.
    ASSUMPTIONS:
        Peaks are taken along the whole accepted path, not only at reversals.
    """
    main = curve[curve["loading_stage"] == "main_cyclic"]
    if main.empty:
        return {}
    i_max = main["base_shear"].idxmax()
    i_min = main["base_shear"].idxmin()
    return {
        "peak_positive_base_shear_kN": float(main.loc[i_max, "base_shear"]),
        "roof_drift_at_peak_positive_base_shear": float(main.loc[i_max, "roof_drift"]),
        "peak_negative_base_shear_kN": float(main.loc[i_min, "base_shear"]),
        "roof_drift_at_peak_negative_base_shear": float(main.loc[i_min, "roof_drift"]),
        "max_positive_roof_drift": float(main["roof_drift"].max()),
        "max_negative_roof_drift": float(main["roof_drift"].min()),
    }


# =============================================================================
# EXPORTS - result folders
# =============================================================================

def backbone_stories_of(settings):
    """Stories whose backbones this pattern is meant to provide.

    PURPOSE: Decide which stories enter <run>_backbone_points.csv.
    INPUTS:
        settings : dict from resolve_pattern_settings().
    PROCESS:
        Roof-drift control loads the whole building: all stories. Story-drift
        control targets one story: only that story.
    OUTPUTS:
        tuple of int.
    ASSUMPTIONS:
        The other stories of a Story 4/5 run are still exported, for checks.
    """
    return STORIES if settings["control"] == "roof_drift" else (settings["target_story"],)


def drift_label_of(analysis):
    """Words that describe the protocol's target drift in plot labels.

    PURPOSE: Label backbone callouts with the right drift quantity.
    INPUTS:
        analysis : CyclicBackboneAnalysis.
    PROCESS:
        "Roof drift" for roof control, "Story N drift" for story control.
    OUTPUTS:
        str.
    ASSUMPTIONS:
        None.
    """
    return "Roof drift" if analysis.roof_control else f"Story {analysis.target_story} drift"


def write_cyclic_safety_copy(analysis, results_dir):
    """Save the cyclic history before the long Story 5 extension starts.

    PURPOSE: Never lose the cyclic results if the extension or a plot fails.
    INPUTS:
        analysis : CyclicBackboneAnalysis after run_cyclic_protocol().
        results_dir : Path of the run folder.
    PROCESS:
        Write all_accepted_roof.csv, all_accepted_stories.csv and the base and
        story reversal tables; the final export overwrites them.
    OUTPUTS:
        None; files are written.
    ASSUMPTIONS:
        Called only when a cyclic failure triggers the extension.
    """
    write_csv(pd.DataFrame(analysis.results), results_dir / "all_accepted_roof.csv")
    write_csv(pd.DataFrame(analysis.story_results), results_dir / "all_accepted_stories.csv")
    write_csv(pd.DataFrame(analysis.base_reversal_results),
              results_dir / "backbone_data" / "base_load_reversal_points.csv")
    write_csv(pd.DataFrame(analysis.story_reversal_results),
              results_dir / "backbone_data" / "story_load_reversal_points.csv")


def export_accepted_histories(analysis, results_dir):
    """Write every accepted step, the first-loading path and extension files.

    PURPOSE: Save the raw accepted history before any compaction or plotting.
    INPUTS:
        analysis : finished CyclicBackboneAnalysis.
        results_dir : Path of the run folder.
    PROCESS:
        1. all_accepted_roof.csv and all_accepted_stories.csv (all stages).
        2. backbone_data/first_loading_path.csv.
        3. post_failure_story5_extension/ files when the extension ran.
    OUTPUTS:
        tuple (roof_history, story_history), pandas.DataFrames reused by the
        other exports.
    ASSUMPTIONS:
        Full float precision; no row is filtered here.
    """
    roof_history = pd.DataFrame(analysis.results)
    story_history = pd.DataFrame(analysis.story_results)
    write_csv(roof_history, results_dir / "all_accepted_roof.csv")
    write_csv(story_history, results_dir / "all_accepted_stories.csv")
    write_csv(build_first_loading_path(story_history),
              results_dir / "backbone_data" / "first_loading_path.csv")
    if analysis.extension_ran:
        export_story5_extension(analysis, roof_history, story_history,
                                results_dir / "post_failure_story5_extension")
    return roof_history, story_history


def export_story5_extension(analysis, roof_history, story_history, extension_dir):
    """Write the Story 5 post-failure probe tables, plot and summary.

    PURPOSE: Keep the extension separate from the cyclic results.
    INPUTS:
        analysis : CyclicBackboneAnalysis whose extension ran.
        roof_history, story_history : pandas.DataFrames of all accepted rows.
        extension_dir : Path, post_failure_story5_extension/ folder.
    PROCESS:
        Write extension roof/story rows, Story 5 cyclic + extension rows,
        Story 5 extension rows (all, positive, negative), the comparison plot
        and summary.json.
    OUTPUTS:
        None; files are written.
    ASSUMPTIONS:
        The probes are independent branches and are never joined in plots.
    """
    extension_dir.mkdir(parents=True, exist_ok=True)
    # INPUT:      history rows
    # OPERATION:  keep a row if it belongs to the extension stage (vectorised)
    # OUTPUT:     extension_roof, extension_story
    # STOPS WHEN: every row is tested
    extension_roof = roof_history[roof_history["loading_stage"] == EXTENSION_STAGE]  # main update
    extension_story = story_history[story_history["loading_stage"] == EXTENSION_STAGE]
    write_csv(extension_roof, extension_dir / "accepted_roof.csv")
    write_csv(extension_story, extension_dir / "accepted_stories.csv")
    if not story_history.empty:
        story5_combined = story_history[
            (story_history["story"] == 5)
            & story_history["loading_stage"].isin(["main_cyclic", EXTENSION_STAGE])].copy()
        write_csv(story5_combined, extension_dir / "story_5_cyclic_and_extended_points.csv")
        write_csv(extension_story[extension_story["story"] == 5],
                  extension_dir / "story_5_extended_points.csv")
        # INPUT:      the two probe branches
        # OPERATION:  write one branch's Story 5 rows
        # OUTPUT:     story_5_<branch>_extended_points.csv
        # STOPS WHEN: both branches are written
        for branch_name in ("positive", "negative"):
            branch_points = extension_story[
                (extension_story["story"] == 5)
                & (extension_story["target_id"] == f"story5_{branch_name}_probe")]
            write_csv(branch_points,  # main update: one branch file
                      extension_dir / f"story_5_{branch_name}_extended_points.csv")
        plot_story5_extension(story5_combined, extension_dir / "story_5_cyclic_and_extended_points.png")
    write_json(analysis.post_failure_summary, extension_dir / "summary.json")


def export_global_response(analysis, roof_history, results_dir):
    """Write the global response curve (base shear vs roof drift).

    PURPOSE: Produce global_response/ - the building-level cyclic response.
    INPUTS:
        analysis : finished CyclicBackboneAnalysis.
        roof_history : pandas.DataFrame of all accepted roof rows.
        results_dir : Path of the run folder.
    PROCESS:
        1. Keep gravity + main-cyclic rows with finite values (and
           |V| < 1e5 kN, |roof drift| <= 6 % for display).
        2. global_response_curve.csv - 1-mm compact curve with reversals.
        3. global_backbone_points.csv - largest |V| at each completed level.
        4. global_response_curve.png - accepted path + global backbone +
           last converged step when the protocol stopped early.
    OUTPUTS:
        dict, peak base shear and roof drift range (global_peak_values);
        empty if no cyclic step was recorded.
    ASSUMPTIONS:
        The Story 5 extension is a local probe and is not part of the
        global curve.
    """
    global_dir = results_dir / "global_response"
    global_dir.mkdir(parents=True, exist_ok=True)
    if len(roof_history) <= 1:
        print("No cyclic pushover points were recorded.")
        return {}
    # INPUT:      roof_history rows
    # OPERATION:  keep a row if it is gravity/main-cyclic, finite and within
    #             the plot limits (vectorised)
    # OUTPUT:     curve - accepted global path
    # STOPS WHEN: every row is tested
    curve = roof_history[roof_history["loading_stage"].isin(["gravity_reference", "main_cyclic"])].copy()
    curve = curve.replace([np.inf, -np.inf], np.nan).dropna(subset=["roof_disp_mm", "roof_drift", "base_shear"])
    curve = curve[abs(curve["base_shear"]) < PLOT_MAX_BASE_SHEAR_KN]  # main update: shear limit
    curve = curve[abs(curve["roof_drift"]) <= PLOT_MAX_ROOF_DRIFT]
    compact = compact_history(curve, "roof_disp_mm", ROOF_RECORD_GRID_ORIGIN_MM)
    write_csv(compact, global_dir / "global_response_curve.csv",
              columns=["roof_disp_mm", "roof_drift", "base_shear", "record_type"])
    envelope = global_backbone_points(analysis.base_reversal_results, analysis.target_column)
    write_csv(envelope, global_dir / "global_backbone_points.csv")
    stop_rows = curve[curve["record_type"] == "cyclic_failure_boundary"]
    stop_point = stop_rows.iloc[-1] if not stop_rows.empty else None
    plot_global_response(curve, envelope, stop_point, analysis, global_dir / "global_response_curve.png")
    return global_peak_values(curve)


def export_story_curves(analysis, story_history, results_dir):
    """Write story hysteresis curves and the full-resolution high-drift history.

    PURPOSE: Produce story_force_displacement/ and
        full_resolution_from_3pct_protocol/.
    INPUTS:
        analysis : finished CyclicBackboneAnalysis.
        story_history : pandas.DataFrame of all accepted story rows.
        results_dir : Path of the run folder.
    PROCESS:
        1. Check that every step has exactly five stories.
        2. Full resolution: all main-cyclic rows of targets with
           |drift| >= 3 %, plus all extension rows; per story and combined.
        3. Per story: clean the curve, write the 1-mm compact CSV and the
           hysteresis plot (probe branches drawn separately).
    OUTPUTS:
        None; files are written.
    ASSUMPTIONS:
        Raises RuntimeError if a step lacks a story (incomplete history).
    """
    story_dir = results_dir / "story_force_displacement"
    full_resolution_dir = results_dir / "full_resolution_from_3pct_protocol"
    extension_dir = results_dir / "post_failure_story5_extension"
    story_dir.mkdir(parents=True, exist_ok=True)
    if story_history.empty:
        print("No story force-displacement points were recorded.")
        return
    story_results_df = story_history.replace([np.inf, -np.inf], np.nan).dropna(
        subset=["roof_disp_mm", "roof_drift", DISPLACEMENT, "story_drift", FORCE])
    number_of_stories = len(STORIES)
    if len(story_results_df) % number_of_stories != 0:
        raise RuntimeError("Full-resolution story history has incomplete step groups")
    group_sizes = story_results_df.groupby("step_index")["story"].nunique()
    if not (group_sizes == number_of_stories).all():
        raise RuntimeError("A full-resolution step does not contain every story")

    target_column = analysis.target_column
    # INPUT:      story_results_df rows
    # OPERATION:  keep a row of a >= 3 % target or of the extension (vectorised)
    # OUTPUT:     full_resolution_history
    # STOPS WHEN: every row is tested
    full_resolution_history = story_results_df[  # main update: high-drift selection
        ((story_results_df["loading_stage"] == "main_cyclic")
         & (story_results_df[target_column].abs() >= FULL_RESOLUTION_MIN_TARGET_DRIFT - 1.0e-12))
        | (story_results_df["loading_stage"] == EXTENSION_STAGE)].copy()
    full_resolution_columns = [
        "step_index", "loading_stage", "target_id", target_column,
        "story", "roof_disp_mm", "roof_drift", "top_node", "bottom_node",
        DISPLACEMENT, "story_drift", "primary_frame_restoring_force",
        "pdelta_restoring_force", FORCE, "record_type",
        "applied_floor_load_kN", "expected_story_shear_kN", "equilibrium_error_kN",
    ]
    if not full_resolution_history.empty:
        write_csv(full_resolution_history, full_resolution_dir / "all_stories_full_resolution.csv",
                  columns=full_resolution_columns)
        # INPUT:      STORIES
        # OPERATION:  write one story's full-resolution rows
        # OUTPUT:     story_N_full_resolution.csv
        # STOPS WHEN: every story is written
        for full_story in STORIES:
            write_csv(full_resolution_history[full_resolution_history["story"] == full_story],  # main update
                      full_resolution_dir / f"story_{full_story}_full_resolution.csv",
                      columns=full_resolution_columns)
        drift_name = "roof" if analysis.roof_control else "story"
        selection = f"main cyclic accepted steps for |target {drift_name} drift| >= 3%"
        export_summary = {
            "selection": selection,
            "physical_time_available": False,
            "first_step_index": int(full_resolution_history["step_index"].min()),
            "last_step_index": int(full_resolution_history["step_index"].max()),
            "accepted_steps_exported": int(full_resolution_history["step_index"].nunique()),
            "rows_exported": int(len(full_resolution_history)),
            "rows_per_story": int(len(full_resolution_history) / number_of_stories),
            "main_cyclic_roof_increment_setting_mm": LARGE_DRIFT_ROOF_STEP_MM,
        }
        if analysis.settings["story5_extension_after_failure"]:
            export_summary["selection"] = selection + ", plus all accepted post-failure Story 5 probe steps"
            export_summary["post_failure_nominal_force_increment_kN"] = STORY5_EXTENSION_FORCE_INCREMENT_KN
            export_summary["post_failure_maximum_story5_step_mm"] = STORY5_EXTENSION_MAX_STORY_STEP_MM
        write_json(export_summary, full_resolution_dir / "export_summary.json")

    story_history_columns = [
        "loading_stage", "target_id", target_column, "story", "roof_disp_mm",
        "roof_drift", DISPLACEMENT, "story_drift", "primary_frame_restoring_force",
        "pdelta_restoring_force", FORCE, "record_type",
    ]
    compact_story_frames = []
    # INPUT:      STORIES, story_results_df
    # OPERATION:  clean, compact, write and plot one story
    # OUTPUT:     story_N_force_displacement.csv / _curve.png
    # STOPS WHEN: every story is processed
    for story in STORIES:
        df_story = clean_story_curve(story_results_df[story_results_df["story"] == story].copy())
        if len(df_story) == 0:
            print(f"No valid data for Story {story}")
            continue
        compact_story = compact_history(df_story, DISPLACEMENT, STORY_RECORD_GRID_ORIGIN_MM)
        compact_story_frames.append(compact_story)  # main update: collect the compact curve
        write_csv(compact_story, story_dir / f"story_{story}_force_displacement.csv",
                  columns=story_history_columns)
        if story == 5 and analysis.extension_ran:
            write_csv(compact_story, extension_dir / "story_5_cyclic_and_extended_points_1mm.csv")
        plot_story_history(df_story, story, story_dir / f"story_{story}_force_displacement_curve.png")
    if compact_story_frames:
        write_csv(pd.concat(compact_story_frames, ignore_index=True),
                  story_dir / "story_force_displacement_results.csv", columns=story_history_columns)


def export_backbones(analysis, results_dir):
    """Write reversal points, backbones, yield points and their plots.

    PURPOSE: Produce backbone_data/ and backbone_curves/ - the backbones.
    INPUTS:
        analysis : finished CyclicBackboneAnalysis.
        results_dir : Path of the run folder.
    PROCESS:
        1. base_load_reversal_points.csv.
        2. story_load_reversal_points.csv with amplitude, direction and cycle
           number of every completed reversal.
        3. yield_points.csv.
        4. Per story: reversal CSV, reversal-point plot, labelled backbone plot.
        5. <run>_backbone_points.csv and <run>_backbone.png for the
           backbone stories of this pattern.
    OUTPUTS:
        None; files are written.
    ASSUMPTIONS:
        Only reached targets exist in the reversal lists.
    """
    data_dir = results_dir / "backbone_data"
    curves_dir = results_dir / "backbone_curves"
    data_dir.mkdir(parents=True, exist_ok=True)
    curves_dir.mkdir(parents=True, exist_ok=True)
    target_column = analysis.target_column
    if analysis.base_reversal_results:
        write_csv(pd.DataFrame(analysis.base_reversal_results), data_dir / "base_load_reversal_points.csv")
    if not analysis.story_reversal_results:
        print("No completed load reversal points were recorded.")
        return

    story_reversal_df = pd.DataFrame(analysis.story_reversal_results)
    story_reversal_df = story_reversal_df.replace([np.inf, -np.inf], np.nan).dropna(
        subset=[FORCE, DISPLACEMENT, target_column])
    # INPUT:      story_reversal_df rows
    # OPERATION:  amplitude, direction and cycle number of each row (vectorised)
    # OUTPUT:     columns target_abs_drift, direction, cycle
    # STOPS WHEN: every row is labelled
    story_reversal_df["target_abs_drift"] = story_reversal_df[target_column].abs()
    story_reversal_df["direction"] = np.where(story_reversal_df[target_column] > 0.0, "positive", "negative")
    story_reversal_df["cycle"] = (story_reversal_df  # main update: cycle number per level
                                  .groupby(["story", "target_abs_drift", "direction"]).cumcount().add(1))
    write_csv(story_reversal_df, data_dir / "story_load_reversal_points.csv")
    export_yield_points(story_reversal_df, data_dir / "yield_points.csv",
                        pattern_name=analysis.run_name,
                        drift_reference="roof" if analysis.roof_control else f"story_{analysis.target_story}")

    drift_label = drift_label_of(analysis)
    # INPUT:      STORIES, story_reversal_df
    # OPERATION:  write and plot one story's reversal points and backbone
    # OUTPUT:     story_N_load_reversal_points.csv and two PNGs per story
    # STOPS WHEN: every story is processed
    for story in STORIES:
        df_story = story_reversal_df[story_reversal_df["story"] == story].copy()
        if len(df_story) == 0:
            print(f"No reversal data for Story {story}")
            continue
        positive_envelope = branch_envelope(df_story, 1.0, target_column)
        negative_envelope = branch_envelope(df_story, -1.0, target_column)
        write_csv(df_story, data_dir / f"story_{story}_load_reversal_points.csv")  # main update
        plot_story_reversal_points(df_story, story,
                                   curves_dir / f"story_{story}_completed_load_reversal_points.png")
        plot_story_backbone(positive_envelope, negative_envelope, story, drift_label,
                            curves_dir / f"story_{story}_completed_backbone.png")

    stories = backbone_stories_of(analysis.settings)
    backbone = pattern_backbone_points(story_reversal_df, stories, analysis.run_name)
    write_csv(backbone, data_dir / f"{analysis.run_name}_backbone_points.csv")
    plot_pattern_backbones(backbone, stories, analysis.settings["title"],
                           curves_dir / f"{analysis.run_name}_backbone.png")


def build_run_summary(analysis, roof_history, story_history, global_peaks, results_dir,
                      started_at, finished_at=None):
    """Collect the settings, outcome and key numbers of one run.

    PURPOSE: Produce the content of analysis_summary.json and the README.
    INPUTS:
        analysis : finished CyclicBackboneAnalysis.
        roof_history, story_history : pandas.DataFrames of accepted rows.
        global_peaks : dict from export_global_response().
        results_dir : Path of the run folder.
        started_at : datetime when the run started.
        finished_at : datetime or None (None while results are still written).
    PROCESS:
        Status: "cyclic_protocol_complete", "cyclic_failure_then_extension"
        or "cyclic_target_unreached"; counts of accepted steps; largest
        equilibrium error; settings; model periods; source fingerprint.
    OUTPUTS:
        dict, JSON-serialisable.
    ASSUMPTIONS:
        Step counts exclude the gravity reference row.
    """
    settings = analysis.settings
    if analysis.cyclic_failure is None:
        status = "cyclic_protocol_complete"
    elif analysis.extension_ran:
        status = "cyclic_failure_then_extension"
    else:
        status = "cyclic_target_unreached"
    # INPUT:      roof_history["loading_stage"]
    # OPERATION:  count rows of each stage (vectorised)
    # OUTPUT:     accepted step counts
    # STOPS WHEN: every row is counted
    accepted_cyclic = int((roof_history["loading_stage"] == "main_cyclic").sum())  # main update
    accepted_extension = int((roof_history["loading_stage"] == EXTENSION_STAGE).sum())
    max_error = (float(story_history["equilibrium_error_kN"].abs().max())
                 if not story_history.empty else None)
    target_height = STORY_HEIGHTS_MM[analysis.target_story] if analysis.target_story else None
    return {
        "pattern_name": analysis.run_name,
        "pattern_title": settings["title"],
        "launcher": settings["launcher"],
        "load_pattern": settings["load_pattern"],
        "load_pattern_description": settings["description"],
        "modal_pattern_source": settings["modal_pattern_source"],
        "control": settings["control"],
        "target_story": analysis.target_story,
        "floor_nodes": list(FLOOR_NODES),
        "floor_force_weights": analysis.cyclic_floor_weights.tolist(),
        "nominal_pattern_base_shear": float(analysis.cyclic_floor_weights.sum()),
        "status": status,
        "cycles_per_level": settings["cycles_per_level"],
        "peak_drifts": list(settings["drift_peaks"]),
        "requested_targets": analysis.drift_protocol,
        "completed_targets": analysis.completed_target_drifts,
        "cyclic_failure": analysis.cyclic_failure,
        "accepted_cyclic_steps": accepted_cyclic,
        "accepted_post_failure_steps": accepted_extension,
        "post_failure_extension": analysis.post_failure_summary,
        "max_story_equilibrium_error_kN": max_error,
        "global_response": global_peaks,
        "control_node": CONTROL_NODE,
        "gravity_reference_node": GRAVITY_REFERENCE_NODE,
        "roof_height_mm": ROOF_HEIGHT_MM,
        "target_story_height_mm": target_height,
        "natural_periods_s": list(analysis.model_info.get("natural_periods_s", ())),
        "recorder_interval_mm": RECORDER_INTERVAL_MM,
        "results_dir": str(results_dir),
        "source_file": Path(__file__).name,
        "source_sha256": sha256_of(__file__),
        "started": started_at.isoformat(timespec="seconds"),
        "finished": finished_at.isoformat(timespec="seconds") if finished_at else None,
        "runtime_s": round((finished_at - started_at).total_seconds(), 1) if finished_at else None,
    }


def format_drift_levels(peaks):
    """Write drift levels as a short percent list for text.

    PURPOSE: Show protocols compactly in README files.
    INPUTS:
        peaks : sequence of float, drift fractions.
    PROCESS:
        Multiply by 100 and format with the general format (no trailing zeros).
    OUTPUTS:
        str, e.g. "0.05, 0.1, 0.5, 1, 1.5 %".
    ASSUMPTIONS:
        None.
    """
    # INPUT:      peaks
    # OPERATION:  format one level in percent
    # OUTPUT:     comma-separated text
    # STOPS WHEN: every level is formatted
    return ", ".join(f"{peak * 100:g}" for peak in peaks) + " %"  # main update: one level


def write_pattern_readme(summary, results_dir):
    """Write README.md of one pattern folder: method, outcome, where to find what.

    PURPOSE: Let someone open the folder and understand the run at once.
    INPUTS:
        summary : dict from build_run_summary().
        results_dir : Path of the run folder.
    PROCESS:
        Compose Markdown from the summary: method, outcome, file guide, notes.
    OUTPUTS:
        None; README.md is (over)written.
    ASSUMPTIONS:
        The file is generated; edits are lost on the next run.
    """
    name = summary["pattern_name"]
    roof_control = summary["control"] == "roof_drift"
    # INPUT:      summary["floor_force_weights"]
    # OPERATION:  format one floor weight
    # OUTPUT:     text list
    # STOPS WHEN: every floor is formatted
    weights = ", ".join(f"{weight:.3f}" for weight in summary["floor_force_weights"])  # main update
    if roof_control:
        control = (f"roof drift (node {CONTROL_NODE}, displacement control); targets "
                   f"+/-[{format_drift_levels(summary['peak_drifts'])}] roof drift")
    else:
        control = (f"Story {summary['target_story']} drift; node {CONTROL_NODE} is moved by "
                   f"displacement control and steered until Story {summary['target_story']} reaches "
                   f"+/-[{format_drift_levels(summary['peak_drifts'])}]")
    completed = len(summary["completed_targets"])
    requested = len(summary["requested_targets"])
    failure = summary["cyclic_failure"]
    peaks = summary.get("global_response") or {}
    max_error = summary["max_story_equilibrium_error_kN"]
    max_error_text = "n/a" if max_error is None else f"{max_error:.2g} kN"
    lines = [
        f"# {summary['pattern_title']} - backbone extraction results",
        "",
        f"Created by `{summary['launcher']}` through `backbone_extraction_main.py`"
        f" (started {summary['started']}). Generated file: rerunning the launcher replaces it.",
        "",
        "## Method",
        "",
        f"- Load pattern: {summary['load_pattern_description']}.",
        f"- Floor forces, Floor 1 to roof: [{weights}]; base shear = load factor x "
        f"{summary['nominal_pattern_base_shear']:.3f}.",
        f"- Control: {control}; {cycles_text(summary['cycles_per_level'])}.",
        "- A step is kept only if every story's column shear matches the applied floor forces "
        f"(largest error in this run: {max_error_text}).",
        "- Backbone: for each story and direction, the completed reversal point with the largest "
        "|story force| at each drift level.",
    ]
    if summary["modal_pattern_source"]:
        lines.append(f"- Modal pattern source: `{summary['modal_pattern_source']}` "
                     "(see STORY_MODAL_PATTERN_SETS in backbone_extraction_main.py).")
    lines += [
        "",
        "## Outcome",
        "",
        f"- Status: `{summary['status']}`",
        f"- Completed drift targets: {completed} of {requested}",
        f"- Accepted solver steps: {summary['accepted_cyclic_steps']:,} cyclic"
        + (f" + {summary['accepted_post_failure_steps']:,} Story 5 extension"
           if summary["accepted_post_failure_steps"] else ""),
    ]
    if failure:
        if roof_control:
            lines.append(f"- Stopped at target {failure['failed_target_roof_drift'] * 100:+g} % roof drift; "
                         f"last converged roof drift {failure['last_accepted_roof_drift'] * 100:+.3f} %.")
        else:
            lines.append(f"- Stopped at target {failure['failed_target_story_drift'] * 100:+g} % "
                         f"Story {summary['target_story']} drift; last converged "
                         f"{failure['last_accepted_target_story_drift'] * 100:+.3f} %.")
    if peaks:
        lines.append(f"- Peak base shear: {peaks['peak_positive_base_shear_kN']:+.1f} kN at "
                     f"{peaks['roof_drift_at_peak_positive_base_shear'] * 100:+.2f} % roof drift; "
                     f"{peaks['peak_negative_base_shear_kN']:+.1f} kN at "
                     f"{peaks['roof_drift_at_peak_negative_base_shear'] * 100:+.2f} %.")
    if summary["post_failure_extension"].get("branches"):
        # INPUT:      extension branch summaries
        # OPERATION:  describe one branch
        # OUTPUT:     text list
        # STOPS WHEN: every branch is described
        branches = "; ".join(  # main update: one branch description
            f"{branch_name}: {branch['status']}, {branch['accepted_steps']:,} steps"
            for branch_name, branch in summary["post_failure_extension"]["branches"].items())
        lines.append(f"- Story 5 extension: {branches}.")
    if summary["natural_periods_s"]:
        # INPUT:      natural periods, s
        # OPERATION:  format one period
        # OUTPUT:     text list
        # STOPS WHEN: every period is formatted
        periods = ", ".join(f"{period:.3f}" for period in summary["natural_periods_s"])  # main update
        lines.append(f"- Elastic periods of the model: {periods} s.")
    lines += [
        "",
        "## Where to find what",
        "",
        "| Path | Contents |",
        "| --- | --- |",
        "| `global_response/global_response_curve.png` | Global response: base shear vs roof drift for "
        "every accepted cyclic step, with the global backbone. |",
        "| `global_response/global_response_curve.csv` | The same curve on a 1-mm roof-displacement grid, "
        "plus every reversal. |",
        "| `global_response/global_backbone_points.csv` | Largest base shear at each completed drift level "
        "and direction. |",
        f"| `backbone_data/{name}_backbone_points.csv` | **The backbone**: selected envelope point per story, "
        "direction and drift level. |",
        f"| `backbone_curves/{name}_backbone.png` | The backbone(s) of this pattern in one figure. |",
        "| `backbone_curves/story_N_completed_backbone.png` | Story N backbone with every point labelled. |",
        "| `backbone_curves/story_N_completed_load_reversal_points.png` | Every completed reversal point "
        "of Story N, by cycle. |",
        "| `backbone_data/story_load_reversal_points.csv` | All completed reversal points with cycle numbers "
        "(per story: `story_N_load_reversal_points.csv`). |",
        "| `backbone_data/base_load_reversal_points.csv` | Roof displacement and base shear at each reversal. |",
        "| `backbone_data/yield_points.csv` | Yield point per story and direction (largest envelope "
        "stiffness drop up to 1.5 % drift). |",
        "| `backbone_data/first_loading_path.csv` | Outward first-loading path (used by the ROM yield rule). |",
        "| `story_force_displacement/` | Story force vs interstory displacement: 1-mm CSV and plot per story. |",
        "| `full_resolution_from_3pct_protocol/` | Every accepted step during targets of 3 % drift and above. |",
        "| `all_accepted_roof.csv`, `all_accepted_stories.csv` | Every accepted solver step (one roof row "
        "and five story rows per step). |",
        "| `analysis_summary.json` | Settings, status, completed targets, failure details, peak values. |",
        "| `run.log`, `opensees_messages.log` | Console output and OpenSees solver messages. |",
        "| `gravity_analysis/` | Gravity-analysis recorder files written by model_builder.py. |",
    ]
    if summary["accepted_post_failure_steps"]:
        lines.append("| `post_failure_story5_extension/` | Story 5 probes after the cyclic protocol stopped "
                     "(separate from the cyclic backbone). |")
    if (Path(results_dir) / "post_failure_story5_extension" / "solver_checkpoints").is_dir():
        lines.append("| `post_failure_story5_extension/solver_checkpoints/` | OpenSees database of the latest "
                     "positive and negative reversal states, used to start the Story 5 probes. |")
    lines += ["", "## Notes", ""]
    if roof_control:
        lines.append("- All five story backbones come from this run.")
    else:
        lines.append(f"- Use only Story {summary['target_story']}'s backbone from this run. The other "
                     "stories are recorded for equilibrium and path checks.")
    lines += [
        "- An unreached target is never a reversal or backbone point; every accepted step before it "
        "is still saved.",
        "- Drift is measured from the gravity-equilibrium state.",
    ]
    (Path(results_dir) / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_results_root_readme(results_root=RESULTS_ROOT):
    """Write README.md of backbone_extraction_results/: the four methods.

    PURPOSE: Explain the results folder and how each subfolder is produced.
    INPUTS:
        results_root : Path of backbone_extraction_results/.
    PROCESS:
        One table row per entry of PATTERN_SETTINGS, plus the common
        folder layout and the compare command.
    OUTPUTS:
        None; README.md is (over)written.
    ASSUMPTIONS:
        Generated from PATTERN_SETTINGS; edits are lost on the next run.
    """
    lines = [
        "# Backbone extraction results - building ID2433",
        "",
        "Generated by `backbone_extraction_main.py`; each folder below is written by its launcher.",
        "",
        "| Folder | Launcher | Load pattern | Drift targets |",
        "| --- | --- | --- | --- |",
    ]
    # INPUT:      PATTERN_SETTINGS
    # OPERATION:  describe one extraction method
    # OUTPUT:     one Markdown table row
    # STOPS WHEN: every pattern is listed
    for name, settings in PATTERN_SETTINGS.items():
        targets = ("roof drift" if settings["control"] == "roof_drift"
                   else f"Story {settings['target_story']} drift")
        lines.append(f"| `{name}/` | `{settings['launcher']}` | {settings['description']} | "  # main update
                     f"{targets}, {format_drift_levels(settings['drift_peaks'])}, "
                     f"{cycles_text(settings['cycles_per_level'])} |")
    lines += [
        "",
        "Every folder has the same layout: `global_response/` (base shear vs roof drift), "
        "`backbone_data/` and `backbone_curves/` (the backbones), `story_force_displacement/`, "
        "`full_resolution_from_3pct_protocol/`, the complete accepted histories, "
        "`analysis_summary.json` and its own `README.md`.",
        "",
        "After two or more runs: `python backbone_extraction_main.py compare` writes overlay "
        "figures and a summary table to `comparison/`.",
        "",
        "Older extraction folders (`backbone_extraction_labeled/`, `results/backbone_story*`) are "
        "kept unchanged because the Simulink ROM input manifests point at them.",
    ]
    results_root.mkdir(parents=True, exist_ok=True)
    (results_root / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


# =============================================================================
# PLOTS
# =============================================================================

def style_axes(ax):
    """Apply the shared quiet style: hairline grid, zero lines, light spines.

    PURPOSE: Keep every figure consistent and the data in front.
    INPUTS:
        ax : matplotlib Axes.
    PROCESS:
        Solid hairline grid behind the data, grey x = 0 and y = 0 lines,
        no top/right spines, muted tick labels.
    OUTPUTS:
        None; the axes are styled.
    ASSUMPTIONS:
        Call after plotting so the zero lines span the final limits.
    """
    ax.grid(True, color=GRID_COLOR, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.axhline(0.0, color=ZERO_LINE_COLOR, linewidth=0.8, zorder=1)
    ax.axvline(0.0, color=ZERO_LINE_COLOR, linewidth=0.8, zorder=1)
    # INPUT:      spine names
    # OPERATION:  hide (top/right) or tint (left/bottom) one spine
    # OUTPUT:     styled spines
    # STOPS WHEN: all four spines are styled
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)  # main update: hide spine
    for side in ("left", "bottom"):
        ax.spines[side].set_color(SPINE_COLOR)  # main update: tint spine
    ax.tick_params(colors=INK_MUTED, labelsize=9)
    ax.xaxis.label.set_color(INK)
    ax.yaxis.label.set_color(INK)


def envelope_line(envelope, x_column, y_column, x_scale=1.0):
    """Points of a two-sided envelope as one line through the origin.

    PURPOSE: Draw a backbone from its most negative to its most positive
        level without joining the two directions at their tips.
    INPUTS:
        envelope : pandas.DataFrame with columns direction, target_abs_drift
            and the two plotted columns.
        x_column, y_column : str, plotted columns.
        x_scale : float, multiplier for x (100 for drift in percent).
    PROCESS:
        Negative branch from the largest level to the smallest, then the
        origin, then the positive branch from the smallest to the largest.
    OUTPUTS:
        tuple (x, y, is_point): numpy arrays; is_point is False only at the
        added origin, so markers (markevery=is_point) sit on real points.
    ASSUMPTIONS:
        Levels follow the protocol order, which defines the envelope.
    """
    negative = envelope[envelope["direction"] == "negative"].sort_values("target_abs_drift", ascending=False)
    positive = envelope[envelope["direction"] == "positive"].sort_values("target_abs_drift")
    x = np.r_[negative[x_column].to_numpy() * x_scale, 0.0, positive[x_column].to_numpy() * x_scale]
    y = np.r_[negative[y_column].to_numpy(), 0.0, positive[y_column].to_numpy()]
    is_point = np.r_[np.ones(len(negative), dtype=bool), False, np.ones(len(positive), dtype=bool)]
    return x, y, is_point


def segment_style(loading_stage, target_id):
    """Legend label and colour of one history segment.

    PURPOSE: Draw the main cyclic path and each Story 5 probe branch the same
        way in every story figure.
    INPUTS:
        loading_stage : str, "main_cyclic" or "post_failure_story5_extension".
        target_id : protocol target id, or "story5_positive_probe" /
            "story5_negative_probe" for the extension branches.
    PROCESS:
        Main cyclic -> PATH_COLOR; positive probe -> PROBE_POSITIVE_COLOR;
        negative probe -> PROBE_NEGATIVE_COLOR.
    OUTPUTS:
        tuple (label, colour), both str.
    ASSUMPTIONS:
        Any stage other than the extension is drawn as the main cyclic path.
    """
    if loading_stage != EXTENSION_STAGE:
        return "Main cyclic path", PATH_COLOR
    if "positive" in str(target_id):
        return "Story 5 extension, positive probe", PROBE_POSITIVE_COLOR
    return "Story 5 extension, negative probe", PROBE_NEGATIVE_COLOR


def cycles_text(cycles_per_level):
    """Phrase such as "3 cycles per level" with the right plural.

    PURPOSE: Grammatical protocol text in titles and README files.
    INPUTS:
        cycles_per_level : int.
    PROCESS:
        Add "s" unless the count is 1.
    OUTPUTS:
        str.
    ASSUMPTIONS:
        None.
    """
    return f"{cycles_per_level} cycle{'' if cycles_per_level == 1 else 's'} per level"


def plot_global_response(curve, envelope, stop_point, analysis, path):
    """Plot the global response curve of one run (base shear vs roof drift).

    PURPOSE: Show the building's cyclic response and its global backbone.
    INPUTS:
        curve : pandas.DataFrame of accepted gravity + main-cyclic roof rows.
        envelope : pandas.DataFrame from global_backbone_points().
        stop_point : pandas.Series (last converged row) or None.
        analysis : CyclicBackboneAnalysis, for the title and subtitle.
        path : Path of the PNG.
    PROCESS:
        Accepted path (thin blue), global backbone (dark line, ringed
        markers), the last converged step (red X) if the protocol stopped
        early; title, pattern subtitle, legend below the plot.
    OUTPUTS:
        None; the PNG is written (300 dpi).
    ASSUMPTIONS:
        Roof drift is plotted in percent.
    """
    fig = Figure(figsize=(9.0, 6.6), layout="constrained")
    ax = fig.subplots()
    ax.plot(curve["roof_drift"] * 100.0, curve["base_shear"], color=PATH_COLOR, linewidth=0.7,
            label="Accepted cyclic path")
    if not envelope.empty:
        x, y, is_point = envelope_line(envelope, "roof_drift", "base_shear", x_scale=100.0)
        ax.plot(x, y, color=INK, linewidth=1.6, marker="o", markevery=list(is_point), markersize=5,
                markerfacecolor=INK, markeredgecolor="white", markeredgewidth=1.0, zorder=4,
                label="Global backbone (largest |V| per drift level)")
    if stop_point is not None:
        ax.plot(stop_point["roof_drift"] * 100.0, stop_point["base_shear"], linestyle="None",
                marker="X", markersize=11, color=STOP_COLOR, markeredgecolor="white",
                markeredgewidth=1.0, zorder=5,
                label=f"Protocol stopped (last converged step, {stop_point['roof_drift'] * 100:+.2f} %)")
    style_axes(ax)
    ax.set_xlabel("Roof drift (%)")
    ax.set_ylabel("Base shear (kN)")
    completed = len(analysis.completed_target_drifts)
    requested = len(analysis.drift_protocol)
    # INPUT:      analysis.cyclic_floor_weights
    # OPERATION:  format one floor weight
    # OUTPUT:     subtitle text
    # STOPS WHEN: every floor is formatted
    weights = ", ".join(f"{weight:.3f}" for weight in analysis.cyclic_floor_weights)  # main update
    target = "roof drift" if analysis.roof_control else f"Story {analysis.target_story} drift"
    fig.suptitle(f"{analysis.settings['title']}: global response", x=0.01, ha="left",
                 fontsize=14, fontweight="bold", color=INK)
    ax.set_title(f"Floor forces, Floor 1 to roof: {weights}\n"
                 f"Targets: {target}, {cycles_text(analysis.settings['cycles_per_level'])}; "
                 f"{completed} of {requested} targets completed",
                 loc="left", fontsize=9, color=INK_MUTED)
    fig.legend(loc="outside lower center", ncol=2, fontsize=8.5, frameon=False)
    fig.savefig(path, dpi=300)


def plot_story_history(df_story, story, path):
    """Plot one story's accepted force-displacement history.

    PURPOSE: Show the story hysteresis without joining separate probe branches.
    INPUTS:
        df_story : pandas.DataFrame, cleaned rows of one story in time order.
        story : int, 1 to 5.
        path : Path of the PNG.
    PROCESS:
        Start a new line at every change of loading stage or probe branch.
    OUTPUTS:
        None; the PNG is written (300 dpi).
    ASSUMPTIONS:
        Uses accepted solver rows, not the 1-mm interpolated rows.
    """
    fig = Figure(figsize=(7, 5))
    ax = fig.subplots()
    # INPUT:      df_story rows
    # OPERATION:  flag the first row of each stage or probe branch (vectorised)
    # OUTPUT:     boundaries - True where a new segment starts
    # STOPS WHEN: every row is tested
    boundaries = df_story["loading_stage"].ne(df_story["loading_stage"].shift()) | (  # main update
        df_story["loading_stage"].eq(EXTENSION_STAGE)
        & df_story["target_id"].ne(df_story["target_id"].shift()))
    # INPUT:      df_story grouped by segment number
    # OPERATION:  draw one continuous segment
    # OUTPUT:     lines on ax
    # STOPS WHEN: every segment is drawn
    for _, segment in df_story.groupby(boundaries.cumsum(), sort=False):
        label, color = segment_style(segment.iloc[0]["loading_stage"], segment.iloc[0]["target_id"])
        ax.plot(segment[DISPLACEMENT], segment[FORCE], linewidth=1.0, color=color,  # main update
                label=label)
    style_axes(ax)
    ax.set_xlabel(f"Story {story} interstory displacement (mm)")
    ax.set_ylabel(f"Story {story} restoring force (kN)")
    ax.set_title(f"Story {story}", loc="left", color=INK)
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=300)


def plot_story_reversal_points(df_story, story, path):
    """Plot every completed reversal point of one story by direction and cycle.

    PURPOSE: Show the candidates from which the backbone is selected.
    INPUTS:
        df_story : pandas.DataFrame, reversal rows of one story with columns
            direction and cycle.
        story : int, 1 to 5.
        path : Path of the PNG.
    PROCESS:
        Colour = loading direction; marker = cycle number.
    OUTPUTS:
        None; the PNG is written (300 dpi).
    ASSUMPTIONS:
        Cycle numbers start at 1.
    """
    fig = Figure(figsize=(8, 6))
    ax = fig.subplots()
    cycle_markers = {1: "o", 2: "s", 3: "^", 4: "D", 5: "v"}
    direction_colors = {"positive": POSITIVE_COLOR, "negative": NEGATIVE_COLOR}
    # INPUT:      df_story grouped by direction and cycle
    # OPERATION:  draw one group's points
    # OUTPUT:     markers on ax
    # STOPS WHEN: every group is drawn
    for (direction, cycle), points in df_story.groupby(["direction", "cycle"], sort=True):
        ax.plot(points[DISPLACEMENT], points[FORCE], linestyle="None",  # main update: one group
                marker=cycle_markers.get(int(cycle), "o"), color=direction_colors[direction],
                markersize=5.5, markeredgecolor="white", markeredgewidth=0.6)
    # INPUT:      directions x cycles present in df_story
    # OPERATION:  make one legend entry
    # OUTPUT:     legend_handles
    # STOPS WHEN: every present combination has an entry
    legend_handles = [  # main update: one legend entry
        Line2D([], [], linestyle="None", marker=cycle_markers.get(cycle, "o"),
               color=direction_colors[direction], markersize=5.5,
               label=f"{direction.title()} direction, cycle {cycle}")
        for direction in ("positive", "negative")
        for cycle in sorted(df_story["cycle"].unique())
        if ((df_story["direction"] == direction) & (df_story["cycle"] == cycle)).any()
    ]
    style_axes(ax)
    ax.set_xlabel(f"Story {story} interstory displacement (mm)")
    ax.set_ylabel(f"Story {story} restoring force (kN)")
    ax.set_title(f"Story {story} load reversal points", loc="left", color=INK)
    ax.legend(handles=legend_handles, fontsize=8, ncol=2, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=300)


def annotate_envelope(ax, envelope, side, drift_label):
    """Label each envelope point with its drift level, displacement and force.

    PURPOSE: Let the reader read backbone values directly off the figure.
    INPUTS:
        ax : matplotlib Axes.
        envelope : pandas.DataFrame from branch_envelope().
        side : "positive" or "negative" (callout side and colour).
        drift_label : str, e.g. "Roof drift" or "Story 5 drift".
    PROCESS:
        One callout per point, offsets alternating up/down to limit overlap.
    OUTPUTS:
        None; annotations are added.
    ASSUMPTIONS:
        Text is in ink colour; the box edge carries the direction colour.
    """
    if len(envelope) == 0:
        return
    if side == "positive":
        horizontal_offset, alignment, color = 10, "left", POSITIVE_COLOR
    else:
        horizontal_offset, alignment, color = -10, "right", NEGATIVE_COLOR
    # INPUT:      envelope rows in amplitude order
    # OPERATION:  add one callout
    # OUTPUT:     annotations on ax
    # STOPS WHEN: every point is labelled
    for i, (_, row) in enumerate(envelope.reset_index(drop=True).iterrows()):
        displacement = float(row[DISPLACEMENT])
        force = float(row[FORCE])
        ax.annotate(  # main update: one callout
            f"{drift_label} = {100.0 * float(row['target_abs_drift']):g}%\n"
            f"Δ = {displacement:.1f} mm\nF = {force:.1f} kN",
            xy=(displacement, force),
            xytext=(horizontal_offset, 19 if i % 2 == 0 else -26),
            textcoords="offset points", fontsize=7.2, color=INK, ha=alignment, va="center",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor=color,
                      linewidth=0.5, alpha=0.9),
            arrowprops=dict(arrowstyle="-", color="gray", linewidth=0.6),
        )


def plot_story_backbone(positive_envelope, negative_envelope, story, drift_label, path):
    """Plot one story's backbone with every point labelled.

    PURPOSE: The detailed backbone figure of one story.
    INPUTS:
        positive_envelope, negative_envelope : pandas.DataFrames from
            branch_envelope().
        story : int, 1 to 5.
        drift_label : str for the callouts.
        path : Path of the PNG.
    PROCESS:
        Draw each direction from its smallest to largest level and label it.
    OUTPUTS:
        None; the PNG is written (300 dpi).
    ASSUMPTIONS:
        Extra margins leave room for the callouts.
    """
    fig = Figure(figsize=(11, 8))
    ax = fig.subplots()
    # INPUT:      the two envelopes with their side names and colours
    # OPERATION:  draw and label one direction
    # OUTPUT:     lines and callouts on ax
    # STOPS WHEN: both directions are drawn
    for envelope, side, color in ((positive_envelope, "positive", POSITIVE_COLOR),
                                  (negative_envelope, "negative", NEGATIVE_COLOR)):
        if len(envelope) == 0:
            continue
        ax.plot(envelope[DISPLACEMENT], envelope[FORCE], "-o", color=color, linewidth=2.0,  # main update
                markersize=5, markeredgecolor="white", markeredgewidth=0.8,
                label=f"{side.title()} backbone")
        annotate_envelope(ax, envelope, side, drift_label)
    style_axes(ax)
    ax.set_xlabel(f"Story {story} interstory displacement (mm)")
    ax.set_ylabel(f"Story {story} restoring force (kN)")
    ax.set_title(f"Story {story} backbone from completed reversal points", loc="left", color=INK)
    ax.legend(frameon=False)
    ax.margins(x=0.12, y=0.16)
    fig.tight_layout(pad=1.4)
    fig.savefig(path, dpi=300)


def plot_pattern_backbones(backbone, stories, title, path):
    """Plot all backbones of one pattern in one figure.

    PURPOSE: Overview of the backbone(s) a pattern provides.
    INPUTS:
        backbone : pandas.DataFrame from pattern_backbone_points().
        stories : tuple of int, backbone stories of the pattern.
        title : str, pattern title.
        path : Path of the PNG.
    PROCESS:
        One line per story (fixed colour and marker per story), from its
        most negative level through the origin to its most positive level.
    OUTPUTS:
        None; the PNG is written (300 dpi).
    ASSUMPTIONS:
        A story without points is skipped.
    """
    fig = Figure(figsize=(8.5, 6.2), layout="constrained")
    ax = fig.subplots()
    # INPUT:      stories, backbone
    # OPERATION:  draw one story's two-sided backbone
    # OUTPUT:     lines on ax
    # STOPS WHEN: every story is drawn
    for story in stories:
        rows = backbone[backbone["story"] == story]
        if rows.empty:
            continue
        x, y, is_point = envelope_line(rows, DISPLACEMENT, FORCE)
        ax.plot(x, y, color=STORY_COLORS[story], marker=STORY_MARKERS[story], linewidth=1.6,  # main update
                markevery=list(is_point), markersize=5, markeredgecolor="white",
                markeredgewidth=0.8, label=f"Story {story}")
    style_axes(ax)
    ax.set_xlabel("Interstory displacement relative to gravity (mm)")
    ax.set_ylabel("Story restoring force (kN)")
    ax.set_title(f"{title}: story backbones", loc="left", fontsize=13, fontweight="bold", color=INK)
    ax.legend(frameon=False, loc="upper left")
    fig.savefig(path, dpi=300)


def plot_story5_extension(story5_combined, path):
    """Plot Story 5's cyclic history together with the post-failure probes.

    PURPOSE: Show how far the extension carries Story 5 beyond the cyclic path.
    INPUTS:
        story5_combined : pandas.DataFrame, Story 5 rows of the main cyclic
            stage and of the extension.
        path : Path of the PNG.
    PROCESS:
        Main cyclic path in blue; each probe branch as its own line.
    OUTPUTS:
        None; the PNG is written (300 dpi).
    ASSUMPTIONS:
        Branches are never joined to each other or to the cyclic path.
    """
    fig = Figure(figsize=(8, 6))
    ax = fig.subplots()
    main_story5 = story5_combined[story5_combined["loading_stage"] == "main_cyclic"]
    probe_story5 = story5_combined[story5_combined["loading_stage"] == EXTENSION_STAGE]
    label, color = segment_style("main_cyclic", None)
    ax.plot(main_story5[DISPLACEMENT], main_story5[FORCE], color=color, linewidth=1.0, label=label)
    # INPUT:      probe rows grouped by branch
    # OPERATION:  draw one branch
    # OUTPUT:     lines on ax
    # STOPS WHEN: every branch is drawn
    for branch_id, branch_points in probe_story5.groupby("target_id", sort=False):
        label, color = segment_style(EXTENSION_STAGE, branch_id)
        ax.plot(branch_points[DISPLACEMENT], branch_points[FORCE], linewidth=1.3,  # main update
                color=color, label=label)
    style_axes(ax)
    ax.set_xlabel("Story 5 interstory displacement (mm)")
    ax.set_ylabel("Story 5 restoring force (kN)")
    ax.set_title("Story 5: cyclic history and post-failure extension", loc="left", color=INK)
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=300)


def plot_global_response_comparison(curves, envelopes, summaries, path):
    """Small multiples of the global response of every finished pattern.

    PURPOSE: Compare global responses side by side on identical axes.
    INPUTS:
        curves : {pattern: DataFrame of global_response_curve.csv}.
        envelopes : {pattern: DataFrame of global_backbone_points.csv}.
        summaries : {pattern: analysis_summary.json dict}.
        path : Path of the PNG.
    PROCESS:
        One panel per pattern (shared axes): path in the pattern colour,
        global backbone in ink.
    OUTPUTS:
        None; the PNG is written (250 dpi).
    ASSUMPTIONS:
        At most four patterns (2 x 2 grid).
    """
    names = list(curves)
    columns = 1 if len(names) == 1 else 2
    rows = math.ceil(len(names) / columns)
    fig = Figure(figsize=(6.4 * columns, 4.6 * rows + 0.6), layout="constrained")
    axes = np.atleast_1d(fig.subplots(rows, columns, sharex=True, sharey=True)).ravel()
    # INPUT:      names, curves, envelopes
    # OPERATION:  draw one pattern's panel
    # OUTPUT:     one styled panel
    # STOPS WHEN: every pattern is drawn
    for ax, name in zip(axes, names):
        curve = curves[name]
        ax.plot(curve["roof_drift"] * 100.0, curve["base_shear"], color=PATTERN_COLORS.get(name, PATH_COLOR),
                linewidth=0.6)  # main update: one pattern's path
        if not envelopes[name].empty:
            x, y, is_point = envelope_line(envelopes[name], "roof_drift", "base_shear", x_scale=100.0)
            ax.plot(x, y, color=INK, linewidth=1.4, marker="o", markevery=list(is_point),
                    markersize=3.5, markeredgecolor="white", markeredgewidth=0.6)
        style_axes(ax)
        summary = summaries[name]
        ax.set_title(f"{summary['pattern_title']}  ({len(summary['completed_targets'])} of "
                     f"{len(summary['requested_targets'])} targets)", loc="left", fontsize=10, color=INK)
        ax.set_xlabel("Roof drift (%)")
        ax.set_ylabel("Base shear (kN)")
    # INPUT:      panels beyond the number of patterns
    # OPERATION:  hide one unused panel
    # OUTPUT:     hidden axes
    # STOPS WHEN: every unused panel is hidden
    for ax in axes[len(names):]:
        ax.set_visible(False)  # main update: hide panel
    fig.suptitle("Global response by load pattern (dark line: global backbone)", x=0.01, ha="left",
                 fontsize=14, fontweight="bold", color=INK)
    fig.savefig(path, dpi=250)


def plot_global_backbone_comparison(envelopes, summaries, path):
    """Overlay the global backbones of every finished pattern.

    PURPOSE: Compare base-shear capacity and stiffness across patterns.
    INPUTS:
        envelopes : {pattern: DataFrame of global_backbone_points.csv}.
        summaries : {pattern: analysis_summary.json dict}.
        path : Path of the PNG.
    PROCESS:
        One line per pattern (fixed colour and marker) through the origin.
    OUTPUTS:
        None; the PNG is written (250 dpi).
    ASSUMPTIONS:
        Base shear is the net applied lateral force of each pattern.
    """
    fig = Figure(figsize=(9.0, 6.4), layout="constrained")
    ax = fig.subplots()
    # INPUT:      envelopes
    # OPERATION:  draw one pattern's global backbone
    # OUTPUT:     lines on ax
    # STOPS WHEN: every pattern is drawn
    for name, envelope in envelopes.items():
        if envelope.empty:
            continue
        x, y, is_point = envelope_line(envelope, "roof_drift", "base_shear", x_scale=100.0)
        ax.plot(x, y, color=PATTERN_COLORS.get(name, INK), marker=PATTERN_MARKERS.get(name, "o"),  # main update
                markevery=list(is_point), linewidth=1.6, markersize=5, markeredgecolor="white",
                markeredgewidth=0.8, label=summaries[name]["pattern_title"])
    style_axes(ax)
    ax.set_xlabel("Roof drift (%)")
    ax.set_ylabel("Base shear (kN)")
    ax.set_title("Global backbones: largest |base shear| at each completed drift level", loc="left",
                 fontsize=13, fontweight="bold", color=INK)
    ax.legend(frameon=False, loc="upper left")
    fig.savefig(path, dpi=250)


def plot_story_backbone_comparison(backbones, summaries, path):
    """Overlay, story by story, the backbones each pattern provides.

    PURPOSE: Compare the story backbones obtained with different patterns.
    INPUTS:
        backbones : {pattern: DataFrame of <pattern>_backbone_points.csv}.
        summaries : {pattern: analysis_summary.json dict}.
        path : Path of the PNG.
    PROCESS:
        One panel per story; in it, one line per pattern whose backbone
        table contains that story (Story 4/5 patterns: their own story only).
    OUTPUTS:
        None; the PNG is written (250 dpi).
    ASSUMPTIONS:
        Shared legend in the sixth (otherwise empty) panel.
    """
    fig = Figure(figsize=(16, 9.6), layout="constrained")
    axes = fig.subplots(2, 3).ravel()
    # INPUT:      STORIES and their panels
    # OPERATION:  draw every pattern's backbone of one story
    # OUTPUT:     one panel per story
    # STOPS WHEN: every story is drawn
    for ax, story in zip(axes, STORIES):
        # INPUT:      backbones of all patterns
        # OPERATION:  draw one pattern's backbone of this story
        # OUTPUT:     lines on ax
        # STOPS WHEN: every pattern is checked
        for name, backbone in backbones.items():
            rows = backbone[backbone["story"] == story]
            if rows.empty:
                continue
            x, y, is_point = envelope_line(rows, DISPLACEMENT, FORCE)
            ax.plot(x, y, color=PATTERN_COLORS.get(name, INK), marker=PATTERN_MARKERS.get(name, "o"),  # main update
                    markevery=list(is_point), linewidth=1.4, markersize=4, markeredgecolor="white",
                    markeredgewidth=0.6, label=summaries[name]["pattern_title"])
        style_axes(ax)
        ax.set_title(f"Story {story}", loc="left", fontsize=11, fontweight="bold", color=INK)
        ax.set_xlabel("Interstory displacement (mm)")
        ax.set_ylabel("Restoring force (kN)")
    axes[-1].set_axis_off()
    # INPUT:      backbones and summaries
    # OPERATION:  one legend handle per pattern
    # OUTPUT:     handles for the shared legend
    # STOPS WHEN: every pattern has a handle
    handles = [Line2D([], [], color=PATTERN_COLORS.get(name, INK), marker=PATTERN_MARKERS.get(name, "o"),  # main update
                      linewidth=1.4, markersize=5, label=summaries[name]["pattern_title"])
               for name in backbones]
    axes[-1].legend(handles=handles, loc="center", frameon=False, fontsize=11,
                    title="Load pattern", title_fontsize=11)
    fig.suptitle("Story backbones by load pattern", x=0.01, ha="left", fontsize=14,
                 fontweight="bold", color=INK)
    fig.savefig(path, dpi=250)


# =============================================================================
# ENTRY POINTS
# =============================================================================

def export_results(analysis, results_dir, started_at):
    """Write every result file of a finished analysis.

    PURPOSE: Run all exports in a safe order and finish with the summary.
    INPUTS:
        analysis : finished CyclicBackboneAnalysis.
        results_dir : Path of the run folder.
        started_at : datetime when the run started.
    PROCESS:
        1. Accepted histories, then a first analysis_summary.json (so the
           outcome is saved even if a later plot fails).
        2. Global response, story curves, backbones.
        3. Final analysis_summary.json with peak values and run time; README.
    OUTPUTS:
        dict, the final summary.
    ASSUMPTIONS:
        Existing files of the same name are overwritten.
    """
    roof_history, story_history = export_accepted_histories(analysis, results_dir)
    write_json(build_run_summary(analysis, roof_history, story_history, {}, results_dir, started_at),
               results_dir / "analysis_summary.json")
    global_peaks = export_global_response(analysis, roof_history, results_dir)
    export_story_curves(analysis, story_history, results_dir)
    export_backbones(analysis, results_dir)
    summary = build_run_summary(analysis, roof_history, story_history, global_peaks, results_dir,
                                started_at, finished_at=datetime.now())
    write_json(summary, results_dir / "analysis_summary.json")
    write_pattern_readme(summary, results_dir)
    return summary


def run_backbone_extraction(pattern_name, output_dir=None, **overrides):
    """Run one complete backbone extraction and save all of its results.

    PURPOSE: The single entry point used by the four launcher files.
    INPUTS:
        pattern_name : str, "height_pattern", "modal_pattern",
            "story4_modal_pattern" or "story5_modal_pattern".
        output_dir : str, Path or None; default
            backbone_extraction_results/<run name>.
        **overrides : optional settings from OVERRIDABLE_SETTINGS, e.g.
            drift_peaks=(0.0005, 0.001), cycles_per_level=1 for a quick test.
    PROCESS:
        1. Validate settings; create the folder; refresh the results README.
        2. Log the console to run.log and OpenSees messages to
           opensees_messages.log.
        3. Build the gravity-loaded model (gravity files in gravity_analysis/).
        4. Apply the pattern and run the cyclic protocol.
        5. If a roof-drift target fails and the extension is enabled, save
           the cyclic history, then run the two Story 5 probes.
        6. Export every result and write the summary and README.
    OUTPUTS:
        Path of the results folder.
    ASSUMPTIONS:
        Rebuilds the OpenSees domain (op.wipe in model_builder); one run at a
        time per Python process. Typical run time: several minutes.
    """
    settings = resolve_pattern_settings(pattern_name, overrides)
    run_name = settings["run_name"]
    results_dir = Path(output_dir) if output_dir is not None else RESULTS_ROOT / run_name
    results_dir.mkdir(parents=True, exist_ok=True)
    if output_dir is None:
        write_results_root_readme()
    started_at = datetime.now()
    with console_log(results_dir / "run.log"):
        print(f"=== Backbone extraction: {run_name} ({settings['title']}) ===")
        print(f"Results folder: {results_dir}", flush=True)
        op.logFile(str(results_dir / "opensees_messages.log"))
        model_info = build_intermediate_fidelity_model(results_dir / "gravity_analysis")
        if model_info["gravity_ok"] != 0:
            raise RuntimeError("model_builder did not complete the gravity analysis.")
        analysis = CyclicBackboneAnalysis(run_name, settings, model_info, results_dir)
        analysis.run_cyclic_protocol()
        if analysis.cyclic_failure is not None and settings["story5_extension_after_failure"]:
            write_cyclic_safety_copy(analysis, results_dir)
            analysis.run_story5_extension_probes()
        summary = export_results(analysis, results_dir, started_at)
        print(f"=== Finished {run_name}: {summary['status']}, "
              f"{len(summary['completed_targets'])} of {len(summary['requested_targets'])} targets, "
              f"{summary['runtime_s']:.0f} s ===")
        print(f"Global response curve: {results_dir / 'global_response' / 'global_response_curve.png'}")
    return results_dir


def pattern_comparison_table(summaries):
    """One row of headline numbers per finished pattern.

    PURPOSE: Tabulate the outcome of every pattern for quick comparison.
    INPUTS:
        summaries : {pattern: analysis_summary.json dict}.
    PROCESS:
        Read status, completed targets, peak base shears and their roof
        drifts, and the roof drift range from each summary.
    OUTPUTS:
        pandas.DataFrame, one row per pattern.
    ASSUMPTIONS:
        Missing peak values (no cyclic step) appear as NaN.
    """
    rows = []
    # INPUT:      summaries
    # OPERATION:  extract one pattern's headline numbers
    # OUTPUT:     rows
    # STOPS WHEN: every pattern is processed
    for name, summary in summaries.items():
        peaks = summary.get("global_response") or {}
        completed = summary["completed_targets"]
        # INPUT:      completed - completed target drifts, fractions
        # OPERATION:  absolute value of one completed target drift
        # OUTPUT:     largest_completed - largest |drift|, fraction (0 if none)
        # STOPS WHEN: every completed target is checked
        largest_completed = max((abs(drift) for drift in completed), default=0.0)  # main update: running max
        rows.append({  # main update: one pattern row
            "pattern": name,
            "control": summary["control"],
            "status": summary["status"],
            "completed_targets": len(completed),
            "requested_targets": len(summary["requested_targets"]),
            "largest_completed_drift_percent": largest_completed * 100.0,
            "peak_positive_base_shear_kN": peaks.get("peak_positive_base_shear_kN", np.nan),
            "roof_drift_at_peak_positive_percent": peaks.get("roof_drift_at_peak_positive_base_shear", np.nan) * 100.0,
            "peak_negative_base_shear_kN": peaks.get("peak_negative_base_shear_kN", np.nan),
            "roof_drift_at_peak_negative_percent": peaks.get("roof_drift_at_peak_negative_base_shear", np.nan) * 100.0,
            "max_positive_roof_drift_percent": peaks.get("max_positive_roof_drift", np.nan) * 100.0,
            "max_negative_roof_drift_percent": peaks.get("max_negative_roof_drift", np.nan) * 100.0,
        })
    return pd.DataFrame(rows)


def compare_patterns(results_root=RESULTS_ROOT):
    """Overlay the global responses and backbones of the finished patterns.

    PURPOSE: One place to compare the four extraction methods.
    INPUTS:
        results_root : Path of backbone_extraction_results/.
    PROCESS:
        Find pattern folders with an analysis_summary.json; read their global
        curves, global backbones and backbone points; write three figures
        and pattern_summary.csv to comparison/.
    OUTPUTS:
        Path of the comparison folder.
    ASSUMPTIONS:
        Uses the default run folders (pattern names); raises
        FileNotFoundError if none has finished.
    """
    results_root = Path(results_root)
    # INPUT:      PATTERN_SETTINGS names
    # OPERATION:  keep a pattern whose run has finished
    # OUTPUT:     finished pattern names
    # STOPS WHEN: every pattern is checked
    finished = [name for name in PATTERN_SETTINGS  # main update: finished runs
                if (results_root / name / "analysis_summary.json").is_file()]
    if not finished:
        raise FileNotFoundError(f"No finished pattern runs in {results_root}.")
    output_dir = results_root / "comparison"
    output_dir.mkdir(parents=True, exist_ok=True)
    summaries, curves, envelopes, backbones = {}, {}, {}, {}
    # INPUT:      finished pattern folders
    # OPERATION:  read one pattern's summary and curves
    # OUTPUT:     summaries, curves, envelopes, backbones
    # STOPS WHEN: every finished pattern is read
    for name in finished:
        folder = results_root / name
        summaries[name] = json.loads((folder / "analysis_summary.json").read_text(encoding="utf-8"))
        curves[name] = pd.read_csv(folder / "global_response" / "global_response_curve.csv")
        envelopes[name] = pd.read_csv(folder / "global_response" / "global_backbone_points.csv")
        backbones[name] = pd.read_csv(folder / "backbone_data" / f"{name}_backbone_points.csv")  # main update
    plot_global_response_comparison(curves, envelopes, summaries, output_dir / "global_response_comparison.png")
    plot_global_backbone_comparison(envelopes, summaries, output_dir / "global_backbone_comparison.png")
    plot_story_backbone_comparison(backbones, summaries, output_dir / "story_backbone_comparison.png")
    table = pattern_comparison_table(summaries)
    write_csv(table, output_dir / "pattern_summary.csv")
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(table.round(2).to_string(index=False))
    print(f"Comparison written to {output_dir}")
    return output_dir


if __name__ == "__main__":
    if sys.argv[1:] == ["compare"]:
        compare_patterns()
    else:
        print(__doc__)
        print("Run one of the launchers, e.g.  python backbone_height_pattern.py")
        print("After two or more runs:        python backbone_extraction_main.py compare")
