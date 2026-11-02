"""Height-pattern cyclic pushover using the shared ID2433 model builder."""

# -*- coding: utf-8 -*-
"""
Created on Sun May 17 22:21:45 2026

@author: chsr1
"""

import sys

import matplotlib.pyplot as plt
import numpy as np
import openseespy.opensees as op
import pandas as pd

from model_builder import build_intermediate_fidelity_model


ANALYSIS_LOG_PATH = "analysis_console_log.txt"
ROOF_HEIGHT = 20100.0
GRAVITY_CTRL_NODE = 206013
CYCLIC_GRAVITY_DISP_NODE = 206043
CYCLIC_CTRL_NODE = 306
CTRL_DOF = 1
LAT_PATTERN_TAG = 100
LAT_SERIES_TAG = 100
CYCLIC_RESULTS_CSV = "cyclic_pushover_results.csv"
CYCLIC_RESULTS_PNG = "cyclic_pushover_curve.png"

FLOOR_NODES = [202043, 203043, 204043, 205043, 206043]
FLOOR_HEIGHTS = {
    202043: 4500.0,
    203043: 8400.0,
    204043: 12300.0,
    205043: 16200.0,
    206043: 20100.0,
}

TEST_TYPES = ["NormDispIncr"]
ALGORITHMS = [
    ("KrylovNewton",),
    ("NewtonLineSearch", "-type", "Bisection"),
]
TRY_LEVELS = [
    ("L0", 1.0, 1.0e-4, 100),
    ("L1", 5.0, 1.0e-4, 200),
    ("L2", 10.0, 1.0e-3, 300),
    ("L3", 20.0, 1.0e-3, 500),
]
DRIFT_PROTOCOL = [
    0.00050, -0.00050,
    0.00100, -0.00100,
    0.00500, -0.00500,
    0.01000, -0.01000,
    0.012, -0.012,
    0.015, -0.015,
    0.018, -0.018,
    0.02000, -0.02000,
    0.25,   -0.25,
    0.03000, -0.03000,
    0.035, -0.035,
    0.04, -0.04,
]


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



def setup_console_logging(log_path=ANALYSIS_LOG_PATH):
    """Mirror console output to a log file for each analysis run."""
    original_stdout = sys.stdout
    original_stderr = sys.stderr
    console_log = open(log_path, "w", encoding="utf-8")
    sys.stdout = Tee(original_stdout, console_log)
    sys.stderr = Tee(original_stderr, console_log)
    return original_stdout, original_stderr, console_log


def restore_console_logging(original_stdout, original_stderr, console_log):
    sys.stdout = original_stdout
    sys.stderr = original_stderr
    console_log.close()


def configure_cyclic_loading():
    u_grav_cyclic = op.nodeDisp(CYCLIC_GRAVITY_DISP_NODE, CTRL_DOF)
    print(f"Control node displacement after gravity = {u_grav_cyclic:.4f} mm")

    op.timeSeries('Linear', LAT_SERIES_TAG)
    op.pattern('Plain', LAT_PATTERN_TAG, LAT_SERIES_TAG)

    sum_h = sum(FLOOR_HEIGHTS[node] for node in FLOOR_NODES)
    for node in FLOOR_NODES:
        op.load(node, FLOOR_HEIGHTS[node] / sum_h, 0.0, 0.0)

    return [{ "roof_disp_mm": u_grav_cyclic, "roof_drift": 0.0, "base_shear": 0.0 }], u_grav_cyclic


def setup_static_analysis(dU, ctrl_node, ctrl_dof, test_type, tol, n_iter, algo):
    op.wipeAnalysis()
    op.constraints('Transformation')
    op.numberer('RCM')
    op.system('SparseGeneral', '-piv')
    op.test(test_type, tol, n_iter, 0)
    op.algorithm(*algo)
    op.integrator('DisplacementControl', ctrl_node, ctrl_dof, dU)
    op.analysis('Static')


def record_step(results, ctrl_node, ctrl_dof, u_grav_cyclic):
    u = op.nodeDisp(ctrl_node, ctrl_dof)
    v = op.getLoadFactor(LAT_PATTERN_TAG)

    if not np.isfinite(u) or not np.isfinite(v):
        return -1

    if abs(v) > 5000:
        print(f"Unrealistic base shear detected: {v:.2f}. Stopping.")
        return -1

    results.append({ "roof_disp_mm": u,
                    "roof_drift": (u - u_grav_cyclic) / ROOF_HEIGHT,
                    "base_shear": v,})
    return 0


def try_one_increment(dU, ctrl_node, ctrl_dof):
    last_ok = 0

    for level_name, divisor, tol, n_iter in TRY_LEVELS:
        dU_try = dU / divisor

        for test_type in TEST_TYPES:
            for algo in ALGORITHMS:
                setup_static_analysis(dU_try, ctrl_node, ctrl_dof, test_type, tol, n_iter, algo)
                last_ok = op.analyze(1)

                if last_ok == 0:
                    if level_name != "L0":
                        print(
                            f"    {level_name}: dU/{divisor:.0f}, "
                            f"tol={tol:.0e}, test={test_type}, algo={algo[0]}"
                        )
                    return 0

    return last_ok


def run_to_target(target_disp, results, u_grav_cyclic, ctrl_node=CYCLIC_CTRL_NODE, ctrl_dof=CTRL_DOF, dU_abs=0.05):
    start_disp = op.nodeDisp(ctrl_node, ctrl_dof)
    estimated_steps = int(np.ceil(abs(target_disp - start_disp) / dU_abs))
    max_steps = max(estimated_steps + 5000, 30000)

    for step_count in range(max_steps):
        current = op.nodeDisp(ctrl_node, ctrl_dof)
        remaining = target_disp - current

        if abs(remaining) < 1.0e-6:
            return 0

        direction = 1.0 if remaining > 0.0 else -1.0
        dU = direction * min(dU_abs, abs(remaining))

        ok = try_one_increment(dU, ctrl_node, ctrl_dof)

        if ok != 0:
            current_u = op.nodeDisp(ctrl_node, ctrl_dof)
            current_drift = (current_u - u_grav_cyclic) / ROOF_HEIGHT
            target_drift = (target_disp - u_grav_cyclic) / ROOF_HEIGHT

            print(
                f"Failed at U = {current_u:.4f} mm, "
                f"current drift = {current_drift * 100:.3f}%, "
                f"target drift = {target_drift * 100:.3f}%"
            )
            return ok

        rec_ok = record_step(results, ctrl_node, ctrl_dof, u_grav_cyclic)

        if rec_ok != 0:
            print("Stopped because response became non-finite or unrealistic.")
            return -1

        if step_count % 2000 == 0:
            print(
                f"    step {step_count}, "
                f"U = {op.nodeDisp(ctrl_node, ctrl_dof):.3f} mm, "
                f"target = {target_disp:.3f} mm"
            )

    print("Failed: maximum number of pushover increments exceeded.")
    return -1


def select_step_size(drift):
    if abs(drift) <= 0.01:
        return 0.02
    if abs(drift) <= 0.02:
        return 0.01
    return 0.005


def run_cyclic_pushover():
    results, u_grav_cyclic = configure_cyclic_loading()
    ok = 0

    for drift in DRIFT_PROTOCOL:
        target = u_grav_cyclic + drift * ROOF_HEIGHT
        print(f"Target drift = {drift:.5f}, target disp = {target:.3f} mm")
        step = select_step_size(drift)
        ok = run_to_target(target, results, u_grav_cyclic, dU_abs=step)

        if ok != 0:
            break

    save_cyclic_results(results)
    return ok, results


def save_cyclic_results(results, csv_path=CYCLIC_RESULTS_CSV, plot_path=CYCLIC_RESULTS_PNG):
    if len(results) <= 1:
        print("No cyclic pushover points were recorded.")
        return None

    cyclic_results = pd.DataFrame(results)
    cyclic_results = cyclic_results.replace([np.inf, -np.inf], np.nan).dropna()
    cyclic_results = cyclic_results[abs(cyclic_results["base_shear"]) < 5000]
    cyclic_results = cyclic_results[abs(cyclic_results["roof_drift"]) <= 0.05]

    cyclic_results.to_csv(csv_path, index=False)

    plt.figure()
    plt.plot(
        cyclic_results["roof_drift"] * 100.0,
        cyclic_results["base_shear"],
        "-",
        linewidth=1.2,
    )

    plt.axhline(0.0, color="black", linewidth=0.8)
    plt.axvline(0.0, color="black", linewidth=0.8)

    plt.xlabel("Roof drift (%)")
    plt.ylabel("Base shear")
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(plot_path, dpi=300)
    plt.show()
    return cyclic_results


def main():
    original_stdout, original_stderr, console_log = setup_console_logging()
    try:
        build_intermediate_fidelity_model()
        run_cyclic_pushover()
    finally:
        restore_console_logging(original_stdout, original_stderr, console_log)


if __name__ == "__main__":
    main()
