"""NLTHA of ID2433 under any PEER AT2 ground-motion record. Units: kN, mm, s.

Every run is saved in its own folder inside nltha_results/:
    nltha_results/<record>_scale_<s>/          (node line 306, the default)
    nltha_results/<record>_scale_<s>_node<N>/  (any other --top-node)

With no arguments this runs El Centro N-S at scale 1:
    python nltha_intermediate_fidelity_id2433.py
Another record or intensity:
    python nltha_intermediate_fidelity_id2433.py --record ../ground_motions/RSN953_NORTHR_MUL009.AT2 --scale 2.5
El Centro plus every AT2 in the shared Building ID2433/ground_motions/ that has
no completed folder yet (drop a new record into that folder and run this):
    python nltha_intermediate_fidelity_id2433.py --all
From Python, for example an IDA driver:
    rows, summary = run_nltha(record=path, scale_factor=2.5, output=folder)

Each run saves displacement, base-shear and interstorey-drift histories and a
run_summary.json naming the record (with its SHA-256) and the scale factor.
"""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import openseespy.opensees as op

from model_builder import build_intermediate_fidelity_model


# Defaults, used when a run does not name its own record, scale or folder
FOLDER = Path(__file__).resolve().parent
DEFAULT_RECORD = FOLDER.parent / "ground_motions" / "elCentro.at2"
DEFAULT_SCALE_FACTOR = 1.0
# Folder of the additional records; --all runs every AT2 file found here.
GM_DIR = FOLDER.parent / "ground_motions"   # shared record folder of the project
# Every run, El Centro included, gets its own folder here (see default_output).
RECORD_RESULTS_DIR = FOLDER / "nltha_results"
# Node 306 is the stable global control point used by cyclic_pushover_original.py.
TOP_NODE = 306
ANALYSIS_DT = 0.005         # Integration step (s); reduced to the record's DT if finer.
# Convergence test of every transient step: (type, tolerance, max iterations).
# NormUnbalance = 2-norm of the out-of-balance force vector (kN and kN mm), so a
# step is accepted only when the dynamic equilibrium M a + C v + R(u) = -M 1 ag
# holds. Until 2026-11-13 this was ("NormDispIncr", 1e-7, 80), which checks only
# that the displacement increment stopped changing: on hard steps the
# KrylovNewton fallback then accepted out-of-balance states (40 kN seen in
# RSN752 CAP090 at Sa 0.25 g), and releasing them later gave a spurious storey
# velocity of about 4.5 m/s and a false collapse. Runs where plain Newton
# converged at every step are unaffected by the change (checked at 0.20 g on
# the same record: peak storey drifts within 3 %).
CONVERGENCE_TEST = ("NormUnbalance", 1.0e-3, 80)
# Multi-level convergence ladder for one transient step (same idea as
# TRY_LEVELS in cyclic_pushover_ID2433_1_modularchanges.py, adapted to time
# stepping). Each level: (name, step divisor relative to the analysis step,
# NormUnbalance tolerance, max iterations). A step first tries every algorithm
# in SOLVER_ALGORITHMS at L0; if all fail it is split into substeps of the next
# level (L0 -> L1: 4 substeps, L1 -> L2: 4, ...), and each substep again tries
# every algorithm, splitting further only where needed. The smallest step
# (dt/256) equals the previous rule (halve up to 8 times). L3 and L4 loosen the
# tolerance to 1e-2 (still tiny against storey shears of hundreds of kN); the
# number of steps accepted at each level is written to run_summary.json.
# The test type stays NormUnbalance at every level: a displacement-increment
# test must not be used as a fallback (see CONVERGENCE_TEST).
SOLVER_LEVELS = (
    ("L0", 1, CONVERGENCE_TEST[1], CONVERGENCE_TEST[2]),
    ("L1", 4, 1.0e-3, 200),
    ("L2", 16, 1.0e-3, 300),
    ("L3", 64, 1.0e-2, 500),
    ("L4", 256, 1.0e-2, 1000),
)
# Linear system of equations. It is defined again after EVERY failed attempt
# (reset_after_failed_attempt): in OpenSees 3.7.1.2 a failed op.analyze restores
# the nodes and elements correctly, but the transient integrator keeps a stale
# copy of the response, and the next step starts from it (checked 2026-11-13:
# after one failed attempt at 2.0 s of RSN953_NORTHR_MUL009 x 3 the roof velocity reversed sign
# and the acceleration jumped by about 1.3 g in a single step, for every solver
# type and also with all hinges elastic). Defining the system again makes the
# analysis re-read the (correct) nodal state before the next attempt; a run with
# a forced failure before every step then matches the run without failures.
SYSTEM = ("SparseGeneral", "-piv")
SOLVER_ALGORITHMS = (
    ("Newton",),
    ("KrylovNewton",),
    ("NewtonLineSearch", "-type", "Bisection"),
    ("ModifiedNewton", "-initial"),
)
PROGRESS_INTERVAL_SECONDS = 5.0
BASE_ELEMENTS = (30101, 30102, 30103, 30104, 5011)  # Includes leaning column.
G = 9810.0                 # Acceleration in mm/s^2 for a record given in g.

# Each list runs from base to roof on one vertical response line. The selected
# TOP_NODE chooses the matching list automatically for interstorey drift.
STORY_NODES_BY_TOP_NODE = {
    # Stable global/leaning-column line: matches cyclic-pushover control node.
    306: (301, 302, 303, 304, 305, 306),
    206013: (201013, 202013, 203013, 204013, 205013, 206013),
    206023: (201023, 202023, 203023, 204023, 205023, 206023),
    206033: (201033, 202033, 203033, 204033, 205033, 206033),
    206043: (201043, 202043, 203043, 204043, 205043, 206043),
}


def read_ground_motion(path):
    """Read a PEER AT2 record in g; return (initial zero + samples, DT).

    Accepts the NGA-West2 header ("UNITS OF G", "NPTS=  4000, DT=   .0100 SEC")
    and the El Centro file's "The units are (g)". The MATLAB reader
    load_ground_motion_ID2433.m applies the same rules.
    """
    path = Path(path)
    text = path.read_text(encoding="utf-8-sig")
    header = re.search(r"NPTS\s*=\s*(\d+)\s*,?\s*DT\s*=\s*([\d.Ee+-]+)", text, re.I)
    if header is None:
        raise ValueError(f"{path.name}: the header must contain NPTS and DT.")
    npts, dt = int(header[1]), float(header[2])
    if not re.search(r"\(g\)|units\s+of\s+g\b", text[:header.start()], re.I):
        raise ValueError(f"{path.name}: expected acceleration values in g.")
    data = re.split(r"\*\*\*\s*End Data", text[header.end():], flags=re.I)[0]
    # The header line ends with SEC; samples begin on the following line.
    values = [float(value) for value in data.split("\n", 1)[1].split()]
    if len(values) != npts or not all(map(math.isfinite, values)):
        raise ValueError(f"{path.name}: sample count or values are invalid.")
    if npts < 2 or not math.isfinite(dt) or dt <= 0:
        raise ValueError(f"{path.name}: invalid record duration or time step.")
    return [0.0, *values], dt  # Start in gravity equilibrium; shift record by dt.


def default_output(record, scale_factor, top_node=TOP_NODE):
    """
    PURPOSE:     Give the results folder of one NLTHA run inside nltha_results/.
    INPUTS:      record       - str or Path of the AT2 file; only its file stem is used.
                 scale_factor - float, multiplier on the record (> 0), e.g. 1 or 2.5.
                 top_node     - int, roof node of the drift line; default TOP_NODE (306).
    PROCESS:     1) name = <record stem>_scale_<scale_factor, %g format>;
                 2) append _node<top_node> when top_node is not TOP_NODE, so runs
                    on different node lines never overwrite each other;
                 3) replace "." with "p" (scale 2.5 -> 2p5) so the name has no dots.
    OUTPUTS:     Path, RECORD_RESULTS_DIR / name, e.g.
                 nltha_results/elCentro_scale_1 or
                 nltha_results/RSN953_NORTHR_MUL009_scale_2p5_node206043.
                 The folder is not created here.
    ASSUMPTIONS: Record stems are unique across the records used; two AT2 files
                 with the same stem in different folders would share a folder.
    """
    name = f"{Path(record).stem}_scale_{scale_factor:g}"
    if top_node != TOP_NODE:
        name += f"_node{top_node}"
    return RECORD_RESULTS_DIR / name.replace(".", "p")


def save_results(rows, summary, output, plots=True):
    """Save the histories as CSV and the run summary; plot them unless plots=False."""
    histories = [
        ("top_node_displacement_vs_time", "top_node_disp_mm", "Displacement (mm)",
         f"Top-node displacement vs time | Node {summary['top_node']}",
         "Relative to ground; includes gravity displacement."),
        ("base_shear_vs_time", "base_shear_kN", "Base shear (kN)",
         "Base shear vs time", None),
    ]
    for name, field, *_ in histories:
        columns = ["time_s", field]
        if field == "top_node_disp_mm":
            columns.append("top_node_disp_from_gravity_mm")
        with (output / f"{name}.csv").open("w", newline="", encoding="utf-8") as file:
            writer = csv.DictWriter(file, columns, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)

    drift_fields = [f"storey_{index}_drift_mm" for index in range(1, 6)]
    with (output / "interstorey_drift_vs_time.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, ["time_s", *drift_fields], extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    (output / "run_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8"
    )

    # Remove the old combined drift plot so this folder contains only clear,
    # individual-storey drift figures.
    (output / "interstorey_drift_vs_time.png").unlink(missing_ok=True)
    if not plots:
        return

    record_title = f"ID2433 | {summary['record_name']} | Scale {summary['scale_factor']:g}"
    suffix = "" if summary["status"] == "completed" else " | PARTIAL RUN"
    for name, field, ylabel, title, note in histories:
        fig, ax = plt.subplots(figsize=(10, 4))
        ax.plot([r["time_s"] for r in rows], [r[field] for r in rows],
                color="#2463A5", linewidth=1)
        ax.axhline(0, color="grey", linewidth=0.6)
        ax.set(title=title + suffix, xlabel="Time (s)", ylabel=ylabel)
        ax.set_xlim(0, max(rows[-1]["time_s"], 0.01))
        ax.grid(True, alpha=0.25)
        fig.suptitle(record_title, fontsize=10)
        if note:
            fig.text(0.10, 0.015, note, fontsize=8)
            fig.tight_layout(rect=(0, 0.05, 1, 0.96))
        else:
            fig.tight_layout(rect=(0, 0, 1, 0.96))
        fig.savefig(output / f"{name}.png", dpi=200)
        plt.close(fig)

    colours = ("#2463A5", "#D97706", "#4D7C0F", "#7C3AED", "#A16207")
    times = [row["time_s"] for row in rows]
    for index, (field, colour) in enumerate(zip(drift_fields, colours), start=1):
        lower_node = summary["story_nodes"][index - 1]
        upper_node = summary["story_nodes"][index]
        fig, ax = plt.subplots(figsize=(10, 4.5))
        ax.plot(times, [row[field] for row in rows], label=f"Storey {index}",
                color=colour, linewidth=1)
        ax.axhline(0, color="grey", linewidth=0.6)
        ax.set(title=f"Storey {index} interstorey drift vs time" + suffix,
               xlabel="Time (s)", ylabel="Interstorey drift (mm)",
               xlim=(0, max(times[-1], 0.01)))
        ax.grid(True, alpha=0.25)
        fig.suptitle(
            f"{record_title} | Storey {index}: node {upper_node} − node {lower_node}",
            fontsize=10,
        )
        fig.tight_layout(rect=(0, 0, 1, 0.96))
        fig.savefig(output / f"interstorey_drift_storey_{index}_vs_time.png", dpi=200)
        plt.close(fig)


def reset_after_failed_attempt():
    """
    PURPOSE:     Clear the stale transient-integrator state left by a failed
                 op.analyze attempt, so the next attempt starts from the last
                 committed (converged) state.
    INPUTS:      none (acts on the current OpenSees analysis).
    PROCESS:     define the linear system again with SYSTEM; OpenSees then calls
                 domainChanged() before the next analyze, and the integrator
                 re-reads displacement, velocity and acceleration from the nodes,
                 which the failed attempt had already restored correctly.
    OUTPUTS:     None.
    ASSUMPTIONS: Called only after a failed attempt (time already restored). The
                 cost is one re-sizing of the system, negligible next to the
                 failed attempt itself. See the comment on SYSTEM for the check.
    """
    op.system(*SYSTEM)


def run_nltha(top_node=TOP_NODE, output=None, record=DEFAULT_RECORD,
              scale_factor=DEFAULT_SCALE_FACTOR, analysis_dt=ANALYSIS_DT, plots=True):
    """Build the gravity-loaded model, apply one scaled record, and save the histories.

    record: PEER AT2 file in g. scale_factor multiplies every sample.
    output: results folder; None picks default_output(record, scale_factor, top_node).
    analysis_dt is reduced to the record's DT when the record is sampled finer.
    plots=False writes the CSV files and run_summary.json only.
    """
    if not math.isfinite(analysis_dt) or analysis_dt <= 0:
        raise ValueError("analysis_dt must be positive.")
    if not math.isfinite(PROGRESS_INTERVAL_SECONDS) or PROGRESS_INTERVAL_SECONDS <= 0:
        raise ValueError("PROGRESS_INTERVAL_SECONDS must be positive.")
    if not math.isfinite(scale_factor) or scale_factor <= 0:
        raise ValueError("scale_factor must be positive.")
    record = Path(record)
    acceleration, record_dt = read_ground_motion(record)
    analysis_dt = min(analysis_dt, record_dt)
    duration = (len(acceleration) - 1) * record_dt
    output = Path(default_output(record, scale_factor, top_node)
                  if output is None else output)
    output.mkdir(parents=True, exist_ok=True)

    # The builder includes gravity, masses and damping, then fixes gravity loads.
    build_intermediate_fidelity_model(output / "gravity")
    if top_node not in op.getNodeTags():
        raise ValueError(f"Node {top_node} does not exist in the model.")
    story_nodes = STORY_NODES_BY_TOP_NODE.get(top_node)
    if story_nodes is None:
        raise ValueError(
            f"No interstorey-drift node line is configured for roof node {top_node}."
        )
    gravity_disp = op.nodeDisp(top_node, 1)
    op.timeSeries("Path", 100, "-dt", record_dt, "-values", *acceleration,
                  "-factor", G * scale_factor)
    op.pattern("UniformExcitation", 100, 1, "-accel", 100)

    op.constraints("Transformation")
    op.numberer("RCM")
    op.system(*SYSTEM)
    op.test(*CONVERGENCE_TEST, 0)   # force-based: see CONVERGENCE_TEST above
    op.algorithm("Newton")
    op.integrator("Newmark", 0.5, 0.25)
    op.analysis("Transient")

    rows = []
    def record_row():
        displacement = op.nodeDisp(top_node, 1)
        story_displacements = [op.nodeDisp(node, 1) for node in story_nodes]
        interstorey_drifts = {
            f"storey_{index}_drift_mm": upper - lower
            for index, (lower, upper) in enumerate(
                zip(story_displacements, story_displacements[1:]), start=1
            )
        }
        # Global horizontal forces at the bottom ends of the five base columns.
        shear = -sum(op.eleResponse(tag, "force")[0] for tag in BASE_ELEMENTS)
        row = dict(time_s=op.getTime(), top_node_disp_mm=displacement,
                   top_node_disp_from_gravity_mm=displacement - gravity_disp,
                   base_shear_kN=shear, **interstorey_drifts)
        if not all(map(math.isfinite, row.values())):
            raise RuntimeError("Non-finite response encountered.")
        rows.append(row)

    failed_attempts = 0
    steps_per_level = {name: 0 for name, *_ in SOLVER_LEVELS}
    steps_per_algorithm = {algo[0]: 0 for algo in SOLVER_ALGORITHMS}

    def advance(dt, level=0):
        """
        PURPOSE:     Advance the transient analysis by dt seconds using the
                     multi-level convergence ladder SOLVER_LEVELS.
        INPUTS:      dt    - step length to complete (s, float > 0)
                     level - index into SOLVER_LEVELS (0 for a full analysis step)
        PROCESS:     1. set the NormUnbalance test with this level's tolerance and
                        iteration limit;
                     2. try each algorithm of SOLVER_ALGORITHMS for one step dt;
                        the first that converges is committed and recorded;
                     3. if all fail and a deeper level exists, split dt into
                        n = divisor(level+1) / divisor(level) equal substeps and
                        advance each at level+1 (recursively).
        OUTPUTS:     None; commits the step(s), appends rows, updates
                     failed_attempts, steps_per_level, steps_per_algorithm.
        ASSUMPTIONS: op.analyze restores the last committed state on failure
                     (checked through the time). Raises RuntimeError when the
                     deepest level fails, which the IDA treats as non-convergence.
        """
        nonlocal failed_attempts
        name, divisor, tol, n_iter = SOLVER_LEVELS[level]
        start = op.getTime()
        op.test(CONVERGENCE_TEST[0], tol, n_iter, 0)
        # INPUT:      SOLVER_ALGORITHMS (tuples of op.algorithm arguments)
        # OPERATION:  try one algorithm for one step of length dt
        # OUTPUT:     committed step + row on success; failed_attempts on failure
        # STOPS WHEN: an algorithm converges or all have been tried
        for algorithm in SOLVER_ALGORITHMS:
            op.algorithm(*algorithm)
            if op.analyze(1, dt) == 0:
                steps_per_level[name] += 1          # main update: accepted step count
                steps_per_algorithm[algorithm[0]] += 1
                record_row()
                return
            failed_attempts += 1
            reset_after_failed_attempt()            # drop the stale integrator state
            if abs(op.getTime() - start) > 1e-8:
                raise RuntimeError("Failed step did not restore the committed time.")
        if level + 1 == len(SOLVER_LEVELS):
            raise RuntimeError(
                f"Analysis failed to converge at {start:.6f} s "
                f"(all levels L0-{name} and algorithms tried, dt = {dt:.3e} s).")
        n_sub = SOLVER_LEVELS[level + 1][1] // divisor
        # INPUT:      n_sub substeps of length dt / n_sub
        # OPERATION:  advance one substep at the next level of the ladder
        # OUTPUT:     the full step dt committed in pieces
        # STOPS WHEN: all n_sub substeps are done (or a deeper failure raises)
        for _ in range(n_sub):
            advance(dt / n_sub, level + 1)          # main update: substep at level+1

    summary = dict(status="running", top_node=top_node, record=str(record),
                   record_name=record.stem,
                   record_sha256=hashlib.sha256(record.read_bytes()).hexdigest(),
                   record_npts=len(acceleration) - 1,
                   record_pga_g=max(map(abs, acceleration)),
                   record_dt_s=record_dt, analysis_dt_s=analysis_dt,
                   convergence_test=list(CONVERGENCE_TEST),
                   solver_levels=[list(level) for level in SOLVER_LEVELS],
                   solver_algorithms=[" ".join(algo) for algo in SOLVER_ALGORITHMS],
                   scale_factor=scale_factor, gravity_displacement_mm=gravity_disp,
                   requested_end_time_s=duration,
                   story_nodes=story_nodes,
                   interstorey_drift_definition="u_upper_node − u_lower_node in global X (mm)",
                   base_shear_definition="-sum of base-element global Fx; Rayleigh damping remains active in the model")
    record_row()
    try:
        steps = math.ceil(duration / analysis_dt)
        next_progress_time = PROGRESS_INTERVAL_SECONDS
        for step in range(1, steps + 1):
            target = min(step * analysis_dt, duration)
            dt = target - op.getTime()
            if dt > 1e-10:
                advance(dt)
            if op.getTime() + 1e-9 >= next_progress_time:
                print(
                    f"Completed {op.getTime():.3f} / {duration:.3f} s | "
                    f"step {step} / {steps} | dt = {analysis_dt:g} s",
                    flush=True,
                )
                while next_progress_time <= op.getTime() + 1e-9:
                    next_progress_time += PROGRESS_INTERVAL_SECONDS
        if abs(op.getTime() - duration) > 1e-8:
            raise RuntimeError("Analysis ended before the full record was completed.")
        summary["status"] = "completed"
    except Exception as error:
        summary.update(status="failed", error=str(error))
        raise
    finally:
        op.wipeAnalysis()
        summary.update(completed_end_time_s=rows[-1]["time_s"], saved_rows=len(rows),
                       failed_attempts=failed_attempts,
                       steps_per_level=steps_per_level,
                       steps_per_algorithm=steps_per_algorithm,
                       peak_displacement_mm=max(abs(r["top_node_disp_mm"]) for r in rows),
                       peak_base_shear_kN=max(abs(r["base_shear_kN"]) for r in rows),
                       peak_interstorey_drifts_mm={
                           f"storey_{index}": max(abs(r[f"storey_{index}_drift_mm"]) for r in rows)
                           for index in range(1, 6)
                       })
        save_results(rows, summary, output, plots)

    print(f"Completed {duration:.2f} s of {record.name} at scale {scale_factor:g}. "
          f"Results: {output}")
    return rows, summary


def is_completed(output):
    """
    PURPOSE:     Tell whether a results folder already holds a finished NLTHA run.
    INPUTS:      output - Path of a run folder inside nltha_results/.
    PROCESS:     read output/run_summary.json (written by run_nltha) and check
                 that its "status" field is "completed".
    OUTPUTS:     bool - True for a finished run; False when the summary is
                 missing, unreadable, or says "failed" or "running".
    ASSUMPTIONS: A completed summary means the CSV histories beside it are
                 complete too; the CSV files themselves are not checked.
    """
    try:
        summary = json.loads((Path(output) / "run_summary.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    return summary.get("status") == "completed"


def run_all(scale_factor=DEFAULT_SCALE_FACTOR, top_node=TOP_NODE,
            analysis_dt=ANALYSIS_DT, plots=True, rerun=False):
    """
    PURPOSE:     Run NLTHA for El Centro and every AT2 record in ground_motions/,
                 each into its own folder in nltha_results/.
    INPUTS:      scale_factor - float (> 0), the same multiplier for every record.
                 top_node     - int, roof node of the drift line (default 306).
                 analysis_dt  - float, integration step in s (default 0.005).
                 plots        - bool, False writes CSV files and run_summary.json only.
                 rerun        - bool, True repeats records whose folder already
                                holds a completed run; False skips them.
    PROCESS:     1) list DEFAULT_RECORD (El Centro) then the *.AT2 files of
                    GM_DIR sorted by name (extension matched in any case);
                 2) for each record, find its folder with default_output and skip
                    it when is_completed says it is already done (unless rerun);
                 3) otherwise call run_nltha; a record that fails to converge is
                    reported and the loop moves on to the next record.
    OUTPUTS:     dict {record file name: "completed" | "skipped" | "failed: <error>"}.
                 Each run's files are written by run_nltha into its folder.
    ASSUMPTIONS: Every AT2 file is a PEER record in g that read_ground_motion
                 accepts; a malformed file raises ValueError and stops the batch.
    """
    # INPUT:      GM_DIR - folder of extra records
    # OPERATION:  keep each file whose extension is .at2 in any letter case
    # OUTPUT:     records - El Centro first, then the GM_DIR records by name
    # STOPS WHEN: every file in GM_DIR has been checked
    records = [DEFAULT_RECORD, *sorted(
        path for path in GM_DIR.iterdir() if path.suffix.lower() == ".at2"
    )]  # main update: one record kept
    outcomes = {}
    # INPUT:      records - list of AT2 paths
    # OPERATION:  skip a record with a completed folder, otherwise run its NLTHA
    # OUTPUT:     outcomes - one entry per record; result folders in nltha_results/
    # STOPS WHEN: every record has been run or skipped
    for record in records:
        output = default_output(record, scale_factor, top_node)
        if not rerun and is_completed(output):
            print(f"Skipping {record.name}: completed run already in {output}")
            outcomes[record.name] = "skipped"  # main update: record skipped
            continue
        print(f"Running {record.name} at scale {scale_factor:g} -> {output}", flush=True)
        try:
            run_nltha(top_node=top_node, output=output, record=record,
                      scale_factor=scale_factor, analysis_dt=analysis_dt, plots=plots)
            outcomes[record.name] = "completed"  # main update: record run
        except RuntimeError as error:
            # run_nltha has already saved the partial histories and a failed summary.
            outcomes[record.name] = f"failed: {error}"  # main update: record failed
    return outcomes


def main(argv=None):
    """
    PURPOSE:     Command-line entry point: run one record, or all records with --all.
    INPUTS:      argv - list of str command-line arguments, or None for sys.argv.
                 Options: --record, --scale, --out, --top-node, --dt, --no-plots,
                 --all (El Centro plus every AT2 in ground_motions/) and --rerun
                 (with --all, repeat records that already have a completed run).
    PROCESS:     parse the options; with --all call run_all and print one line
                 per record, otherwise call run_nltha once.
    OUTPUTS:     None; results are written to nltha_results/ (or --out).
    ASSUMPTIONS: --out and --record apply to a single run and are rejected with --all.
    """
    parser = argparse.ArgumentParser(
        description="NLTHA of ID2433 under one PEER AT2 record, or all of them.")
    parser.add_argument("--record", type=Path, default=DEFAULT_RECORD,
                        help="AT2 file with acceleration in g (default: El Centro N-S)")
    parser.add_argument("--scale", type=float, default=DEFAULT_SCALE_FACTOR,
                        help="multiplier applied to the record (default: 1)")
    parser.add_argument("--out", type=Path,
                        help="results folder (default: one folder per record and scale)")
    parser.add_argument("--top-node", type=int, default=TOP_NODE,
                        choices=sorted(STORY_NODES_BY_TOP_NODE),
                        help="roof node selecting the node line for drifts (default: 306)")
    parser.add_argument("--dt", type=float, default=ANALYSIS_DT,
                        help="integration step in s (default: 0.005)")
    parser.add_argument("--no-plots", action="store_true",
                        help="write the CSV files and run_summary.json only")
    parser.add_argument("--all", action="store_true",
                        help="run El Centro and every AT2 in ground_motions/ "
                             "that has no completed folder in nltha_results/")
    parser.add_argument("--rerun", action="store_true",
                        help="with --all, also repeat records already completed")
    args = parser.parse_args(argv)
    if args.all:
        if args.out is not None or args.record != DEFAULT_RECORD:
            parser.error("--all chooses its own records and folders; "
                         "drop --record and --out.")
        outcomes = run_all(scale_factor=args.scale, top_node=args.top_node,
                           analysis_dt=args.dt, plots=not args.no_plots,
                           rerun=args.rerun)
        # INPUT:      outcomes - {record name: outcome}
        # OPERATION:  print one record's outcome
        # OUTPUT:     console lines only
        # STOPS WHEN: every record has been printed
        for name, outcome in outcomes.items():
            print(f"{name}: {outcome}")  # main update: one summary line
        return
    if args.rerun:
        parser.error("--rerun is only used with --all.")
    run_nltha(top_node=args.top_node, output=args.out, record=args.record,
              scale_factor=args.scale, analysis_dt=args.dt, plots=not args.no_plots)


if __name__ == "__main__":
    main()
