# -*- coding: utf-8 -*-
"""
Created on Mon Jul 13 15:40:14 2026

@author: chsr1
"""

# -*- coding: utf-8 -*-
"""
Created on Sun May 17 22:21:45 2026

@author: chsr1
"""


import openseespy.opensees as op
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import sys
import math
import csv
from pathlib import Path
from model_builder import build_intermediate_fidelity_model


class Tee:
    def __init__(self, *files):
        self.files = files

    def write(self, data):
        for f in self.files:
            f.write(data)
            f.flush()

    def flush(self):
        for f in self.files:
            f.flush()

_original_stdout = sys.stdout
_original_stderr = sys.stderr

RESULTS_DIR = Path(__file__).resolve().parent / "cyclic_pushover_original_results"
GRAVITY_DIR = RESULTS_DIR / "gravity"
CYCLIC_DIR = RESULTS_DIR / "cyclic_pushover"

GRAVITY_DIR.mkdir(parents=True, exist_ok=True)
CYCLIC_DIR.mkdir(parents=True, exist_ok=True)

console_log = open(RESULTS_DIR / "analysis_console_log.txt", "w", encoding="utf-8")

sys.stdout = Tee(_original_stdout, console_log)
sys.stderr = Tee(_original_stderr, console_log)
gravity_results = build_intermediate_fidelity_model(GRAVITY_DIR)

# =============================================================================
# CYCLIC PUSHOVER ANALYSIS
# =============================================================================

ctrlNode = 206043
ctrlDOF = 1
roofHeight = 20100.0

u_grav_cyclic = op.nodeDisp(ctrlNode, ctrlDOF)
print(f"Control node displacement after gravity = {u_grav_cyclic:.4f} mm")

ctrlNode = 306          # stable global drift/control point
first_mode_shape_x = gravity_results["first_mode_shape_x_normalized"]
storey_mass_x = gravity_results["storey_mass_x"]
floor_nodes = list(first_mode_shape_x)

latPatternTag = 100
latSeriesTag = 100

op.timeSeries('Linear', latSeriesTag)
op.pattern('Plain', latPatternTag, latSeriesTag)

modal_force_weights = {
    node: storey_mass_x[node] * first_mode_shape_x[node]
    for node in floor_nodes
}
total_modal_force_weight = sum(modal_force_weights.values())
if abs(total_modal_force_weight) < 1.0e-12:
    raise ValueError("First-mode lateral load pattern has zero total weight.")

first_mode_load_pattern = {
    node: weight / total_modal_force_weight
    for node, weight in modal_force_weights.items()
}

print("First-mode lateral load pattern (sum = 1.0):")
for node, load_factor in first_mode_load_pattern.items():
    print(f"  Node {node}: Fx factor = {load_factor:.6f}")
    op.load(node, load_factor, 0.0, 0.0)

results = [{
    "roof_disp_mm": u_grav_cyclic,
    "roof_drift": 0.0,
    "base_shear": 0.0,
    "protocol_point": True,
}]

TEST_TYPES = ["NormDispIncr"]

ALGORITHMS = [
    ("KrylovNewton",),
    ("NewtonLineSearch", "-type", "Bisection"),
]

TRY_LEVELS = [
    # First reduce the displacement increment while maintaining the normal
    # convergence tolerance. The final level is a recovery attempt only.
    ("L0",  1.0, 1.0e-4,  100),
    ("L1",  2.0, 1.0e-4, 200),
    ("L2",  5.0, 1.0e-4, 300),
    ("L3", 10.0, 1.0e-3, 500),
]

# Recorder files are deliberately sparse.  The main results CSV is sampled on
# 3, 13, 23, ... mm displacement lines, while exact protocol reversals are
# retained as well.
CYCLIC_FILE_INTERVAL_MM = 10.0
CYCLIC_RESULTS_INTERVAL_MM = 10.0
CYCLIC_RESULTS_GRID_ORIGIN_MM = 3.0

# The base rotational springs use equalDOF constraints for translations.
# Record the column-side interface nodes, where OpenSees reports their Rx/Ry,
# plus the directly supported leaning-column base.
CYCLIC_BASE_REACTION_NODES = [
    ("C1", 201013),
    ("C2", 201023),
    ("C3", 201033),
    ("C4", 201043),
    ("leaning", 301),
]

CYCLIC_RECORDER_FILES = {
    "control_displacement": CYCLIC_DIR / "control_displacement.csv",
    "base_reactions": CYCLIC_DIR / "base_reactions.csv",
}

last_cyclic_file_u = None


def initialise_cyclic_recorder_files():
    headers = {
        "control_displacement": ["time", "u_control_mm"],
        "base_reactions": [
            "time",
            *[
                f"{label}_{component}"
                for label, _ in CYCLIC_BASE_REACTION_NODES
                for component in ("Rx", "Ry")
            ],
        ],
    }

    for recorder_name, file_path in CYCLIC_RECORDER_FILES.items():
        with open(file_path, "w", newline="", encoding="utf-8") as file:
            csv.writer(file).writerow(headers[recorder_name])


def write_cyclic_recorders(force=False):
    global last_cyclic_file_u

    u_ctrl = op.nodeDisp(ctrlNode, ctrlDOF)

    if last_cyclic_file_u is not None:
        displacement_since_last_file_row = abs(u_ctrl - last_cyclic_file_u)

        if not force and displacement_since_last_file_row < CYCLIC_FILE_INTERVAL_MM:
            return

        if force and displacement_since_last_file_row < 1.0e-9:
            return

    # Reactions are not updated automatically when queried after an analysis step.
    op.reactions()

    support_reactions = []
    for _, node in CYCLIC_BASE_REACTION_NODES:
        support_reactions.extend([
            op.nodeReaction(node, 1),
            op.nodeReaction(node, 2),
        ])

    rows = {
        "control_displacement": [op.getTime(), u_ctrl],
        "base_reactions": [op.getTime(), *support_reactions],
    }

    for recorder_name, file_path in CYCLIC_RECORDER_FILES.items():
        with open(file_path, "a", newline="", encoding="utf-8") as file:
            csv.writer(file).writerow(rows[recorder_name])

    last_cyclic_file_u = u_ctrl


def setup_static_analysis(dU, test_type, tol, n_iter, algo):
    op.wipeAnalysis()
    op.constraints('Transformation')
    op.numberer('RCM')
    op.system('SparseGeneral', '-piv')
    op.test(test_type, tol, n_iter, 0)
    op.algorithm(*algo)
    op.integrator('DisplacementControl', ctrlNode, ctrlDOF, dU)
    op.analysis('Static')

def record_step():
    u = op.nodeDisp(ctrlNode, ctrlDOF)
    v = op.getLoadFactor(latPatternTag)

    if not np.isfinite(u) or not np.isfinite(v):
        return -1

    if abs(v) > 5000:
        print(f"Unrealistic base shear detected: {v:.2f}. Stopping.")
        return -1

    results.append({
        "roof_disp_mm": u,
        "roof_drift": (u - u_grav_cyclic) / roofHeight,
        "base_shear": v,
        "protocol_point": False,
    })

    return 0

def try_one_increment(dU):
    last_ok = 0

    for level_name, divisor, tol, n_iter in TRY_LEVELS:
        dU_try = dU / divisor

        for test_type in TEST_TYPES:
            for algo in ALGORITHMS:
                setup_static_analysis(dU_try, test_type, tol, n_iter, algo)
                last_ok = op.analyze(1)

                if last_ok == 0:
                    if level_name != "L0":
                        print(
                            f"    {level_name}: dU/{divisor:.0f}, "
                            f"tol={tol:.0e}, test={test_type}, algo={algo[0]}"
                        )
                    return 0

    return last_ok

def run_to_target(target_disp, dU_abs=0.05):
    start_disp = op.nodeDisp(ctrlNode, ctrlDOF)
    estimated_steps = int(np.ceil(abs(target_disp - start_disp) / dU_abs))
    max_steps = max(estimated_steps + 5000, 30000)

    for step_count in range(max_steps):
        current = op.nodeDisp(ctrlNode, ctrlDOF)
        remaining = target_disp - current

        if abs(remaining) < 1.0e-6:
            return 0

        direction = 1.0 if remaining > 0.0 else -1.0
        dU = direction * min(dU_abs, abs(remaining))

        ok = try_one_increment(dU)

        if ok != 0:
            current_u = op.nodeDisp(ctrlNode, ctrlDOF)
            current_drift = (current_u - u_grav_cyclic) / roofHeight
            target_drift = (target_disp - u_grav_cyclic) / roofHeight

            print(
                f"Failed at U = {current_u:.4f} mm, "
                f"current drift = {current_drift * 100:.3f}%, "
                f"target drift = {target_drift * 100:.3f}%"
            )
            return ok

        rec_ok = record_step()

        if rec_ok != 0:
            print("Stopped because response became non-finite or unrealistic.")
            return -1

        # Keep compact recorder files while retaining every step in `results`.
        write_cyclic_recorders()

        if step_count % 20 == 0:
            print(
                f"    step {step_count}, "
                f"U = {op.nodeDisp(ctrlNode, ctrlDOF):.3f} mm, "
                f"target = {target_disp:.3f} mm"
            )

    print("Failed: maximum number of pushover increments exceeded.")
    return -1

drift_protocol = [
    0.00100, -0.00100,
    0.00500, -0.00500,
    0.01000, -0.01000,
    0.012,-0.012,
    0.015, -0.015,
    0.018,-0.018,
    0.02000, -0.02000,
    0.025,-0.025,
    0.03000, -0.03000,
    0.035,-0.035,
    0.04,-0.04,
    0.042,-0.042,
    0.045,-0.045
]


def select_step_size(drift):
    drift_abs = abs(drift)

    if drift_abs <= 0.0025:
        return 0.05
    if drift_abs <= 0.01:
        return 0.25
    if drift_abs <= 0.02:
        return 0.50
    if drift_abs <= 0.035:   # through 3.5%
        return 1.00
    return 0.05              # 4.0%, 4.2%, and 4.5%
    


def interpolate_cyclic_result(start, end, roof_disp_mm):
    """Linearly interpolate one compact output point between analysis steps."""
    displacement_range = end["roof_disp_mm"] - start["roof_disp_mm"]
    fraction = (roof_disp_mm - start["roof_disp_mm"]) / displacement_range

    return {
        "roof_disp_mm": roof_disp_mm,
        "roof_drift": start["roof_drift"] + fraction * (
            end["roof_drift"] - start["roof_drift"]
        ),
        "base_shear": start["base_shear"] + fraction * (
            end["base_shear"] - start["base_shear"]
        ),
        "protocol_point": False,
    }


def compact_cyclic_results(full_results):
    """Keep 10-mm grid crossings and exact cyclic-protocol reversal points."""
    if len(full_results) == 0:
        return pd.DataFrame(columns=["roof_disp_mm", "roof_drift", "base_shear"])

    compact_rows = []

    def append_row(row):
        if (
            compact_rows
            and abs(row["roof_disp_mm"] - compact_rows[-1]["roof_disp_mm"]) < 1.0e-8
        ):
            if row.get("protocol_point", False):
                compact_rows[-1] = row
            return
        compact_rows.append(row)

    append_row(full_results[0])

    for start, end in zip(full_results, full_results[1:]):
        start_u = start["roof_disp_mm"]
        end_u = end["roof_disp_mm"]
        delta_u = end_u - start_u

        if abs(delta_u) > 1.0e-12:
            lower_u, upper_u = sorted((start_u, end_u))
            first_index = math.ceil(
                (lower_u - CYCLIC_RESULTS_GRID_ORIGIN_MM - 1.0e-10)
                / CYCLIC_RESULTS_INTERVAL_MM
            )
            last_index = math.floor(
                (upper_u - CYCLIC_RESULTS_GRID_ORIGIN_MM + 1.0e-10)
                / CYCLIC_RESULTS_INTERVAL_MM
            )
            grid_displacements = [
                CYCLIC_RESULTS_GRID_ORIGIN_MM
                + index * CYCLIC_RESULTS_INTERVAL_MM
                for index in range(first_index, last_index + 1)
            ]

            if delta_u < 0.0:
                grid_displacements.reverse()

            for grid_u in grid_displacements:
                if lower_u - 1.0e-10 <= grid_u <= upper_u + 1.0e-10:
                    append_row(interpolate_cyclic_result(start, end, grid_u))

        if end.get("protocol_point", False):
            append_row(end)

    return pd.DataFrame(compact_rows)[
        ["roof_disp_mm", "roof_drift", "base_shear"]
    ]


ok = 0

initialise_cyclic_recorder_files()
write_cyclic_recorders(force=True)

for drift in drift_protocol:
    target = u_grav_cyclic + drift * roofHeight
    step = select_step_size(drift)
    print(
        f"Target drift = {drift:.5f}, "
        f"target disp = {target:.3f} mm, step = {step:.3f} mm"
    )
    ok = run_to_target(target, dU_abs=step)

    if ok != 0:
        break

    results[-1]["protocol_point"] = True

    # Always retain exact protocol reversal/peak points in the recorder files.
    write_cyclic_recorders(force=True)

if len(results) > 1:
    full_cyclic_results = pd.DataFrame(results)
    full_cyclic_results = full_cyclic_results.replace([np.inf, -np.inf], np.nan).dropna()
    full_cyclic_results = full_cyclic_results[
        abs(full_cyclic_results["base_shear"]) < 5000
    ]
    full_cyclic_results = full_cyclic_results[
        abs(full_cyclic_results["roof_drift"]) <= 0.05
    ]

    cyclic_results = compact_cyclic_results(full_cyclic_results.to_dict("records"))

    cyclic_results.to_csv(CYCLIC_DIR / "cyclic_pushover_results.csv", index=False)

    plt.figure()
    plt.plot(
        full_cyclic_results["roof_drift"] * 100.0,
        full_cyclic_results["base_shear"],
        "-",
        linewidth=1.2
    )

    plt.axhline(0.0, color="black", linewidth=0.8)
    plt.axvline(0.0, color="black", linewidth=0.8)

    plt.xlabel("Roof drift (%)")
    plt.ylabel("Base shear")
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(CYCLIC_DIR / "cyclic_pushover_curve.png", dpi=300)
    plt.show()
else:
    print("No cyclic pushover points were recorded.")

sys.stdout = _original_stdout
sys.stderr = _original_stderr
console_log.close()
