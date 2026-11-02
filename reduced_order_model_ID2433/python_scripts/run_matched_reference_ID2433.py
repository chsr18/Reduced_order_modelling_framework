"""Run the reference frame model on the ROM's node line for any record and scale.

    python run_matched_reference_ID2433.py                  # El Centro N-S, scale 1
    python run_matched_reference_ID2433.py --record D:/.../RSN953_NORTHR_MUL009.AT2 --scale 2.5

Writes results/<out>/interstorey_displacement_from_gravity.csv, the file the
ROM comparison reads, next to the frame model's own histories and
run_summary.json (record, SHA-256, scale). Default <out> (since 2026-10-16):
simulink/<record>_scale_<s>/reference_opensees, inside the same earthquake
folder as the ROM runs, where run_nltha_my_run_ID2433 looks for it. Pass the
same record file and scale to the ROM so the comparison can confirm both saw
the same input.

The neighbouring intermediate-fidelity source code and its results are not modified.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parents[1]
INTERMEDIATE = ROOT.parent / "intermidiate_fidelity_ID2433_lumped_plasticity"
RESULTS = ROOT / "results"
ELCENTRO = ROOT / "model_and_hysteresis_simulink" / "ground_motions" / "elCentro.at2"
ENVELOPE = ROOT / "model_and_hysteresis_simulink" / "input_data" / "envelope_points_all_roof_drifts.csv"
# 206043 selects the exact rightmost line (201043..206043) used by the cyclic
# backbone. Never use the source script's default output folder.
TOP_NODE = 206043
sys.path.insert(0, str(INTERMEDIATE))

from nltha_intermediate_fidelity_id2433 import run_nltha  # noqa: E402


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run_tag(record, scale_factor):
    """Same tag as load_ground_motion_ID2433.m: <record>_scale_<s>, '.' -> 'p'."""
    scale = f"{scale_factor:g}".replace(".", "p")
    return re.sub(r"[^A-Za-z0-9_-]", "_", f"{Path(record).stem}_scale_{scale}")


def default_out(record, scale_factor):
    """Default results/ folder of a reference run.

    PURPOSE:     Put the reference inside its earthquake folder, next to the ROM runs.
    INPUTS:      record - Path of the AT2 file; scale_factor - float.
    PROCESS:     simulink/<record>_scale_<s>/reference_opensees, with the same
                 run tag as load_ground_motion_ID2433.m.
    OUTPUTS:     str, '/'-separated path under results/.
    ASSUMPTIONS: El Centro follows the same rule as every other record.
    """
    return f"simulink/{run_tag(record, scale_factor)}/reference_opensees"


def run_matched_reference(record=ELCENTRO, scale_factor=1.0, out=None, plots=True):
    record = Path(record).resolve()
    out = out or default_out(record, scale_factor)
    if not re.fullmatch(r"[A-Za-z0-9_-]+(/[A-Za-z0-9_-]+)*", out):
        raise ValueError("out must be a '/'-separated folder path under results/.")
    output = RESULTS / out

    rows, source_summary = run_nltha(top_node=TOP_NODE, output=output, record=record,
                                     scale_factor=scale_factor, plots=plots)
    if source_summary["status"] != "completed":
        raise RuntimeError("Matched reference run did not complete.")
    label = f"{source_summary['record_name']}, scale {scale_factor:g}"

    story_fields = [f"storey_{i}_drift_mm" for i in range(1, 6)]
    gravity_offsets = {field: rows[0][field] for field in story_fields}
    relative_rows = [
        {
            "time_s": row["time_s"],
            **{field: row[field] - gravity_offsets[field] for field in story_fields},
        }
        for row in rows
    ]
    csv_path = output / "interstorey_displacement_from_gravity.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, ["time_s", *story_fields])
        writer.writeheader()
        writer.writerows(relative_rows)

    bounds = {}
    with ENVELOPE.open(newline="", encoding="utf-8") as file:
        for point in csv.DictReader(file):
            story = int(point["story"])
            bounds.setdefault(story, []).append(
                float(point["interstory_disp_rel_gravity_mm"])
            )
    if sorted(bounds) != list(range(1, 6)):
        raise RuntimeError("Expected backbone displacement bounds for five stories.")

    times = [row["time_s"] for row in relative_rows]
    if plots:
        colors = ("#2463A5", "#D97706", "#4D7C0F", "#7C3AED", "#A16207")
        fig, ax = plt.subplots(figsize=(12, 5.5))
        for index, (field, color) in enumerate(zip(story_fields, colors), start=1):
            ax.plot(times, [row[field] for row in relative_rows],
                    label=f"Story {index}", color=color, linewidth=1.1)
        ax.axhline(0, color="#666666", linewidth=0.7)
        ax.set(xlabel="Time (s)", ylabel="Interstory displacement from gravity (mm)",
               title=f"ID2433 {label} | rightmost node line | five-story comparison",
               xlim=(times[0], times[-1]))
        ax.legend(ncol=5, loc="upper center", frameon=False)
        ax.grid(True, alpha=0.2)
        fig.tight_layout()
        fig.savefig(output / "all_stories_from_gravity.png", dpi=200)
        plt.close(fig)

        fifth = [row[story_fields[4]] for row in relative_rows]
        lo5, hi5 = min(bounds[5]), max(bounds[5])
        fig, ax = plt.subplots(figsize=(12, 4.5))
        ax.plot(times, fifth, color=colors[4], linewidth=1.2,
                label="Story 5, rightmost line")
        ax.axhline(lo5, color="#444444", linestyle="--", linewidth=1,
                   label=f"Calibrated lower limit: {lo5:g} mm")
        ax.axhline(hi5, color="#444444", linestyle=":", linewidth=1,
                   label=f"Calibrated upper limit: {hi5:g} mm")
        ax.axhline(0, color="#888888", linewidth=0.6)
        ax.set(xlabel="Time (s)", ylabel="Story 5 displacement from gravity (mm)",
               title=f"ID2433 {label} | Story 5 versus ROM calibration range",
               xlim=(times[0], times[-1]))
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16),
                  ncol=3, frameon=False)
        ax.grid(True, alpha=0.2)
        fig.tight_layout()
        fig.savefig(output / "story5_vs_calibrated_range.png", dpi=200,
                    bbox_inches="tight")
        plt.close(fig)

    comparisons = {}
    for index, field in enumerate(story_fields, start=1):
        values = [row[field] for row in relative_rows]
        lo, hi = min(bounds[index]), max(bounds[index])
        below = next((times[i] for i, value in enumerate(values) if value < lo), None)
        above = next((times[i] for i, value in enumerate(values) if value > hi), None)
        comparisons[f"story_{index}"] = {
            "observed_min_mm": min(values),
            "observed_max_mm": max(values),
            "calibrated_min_mm": lo,
            "calibrated_max_mm": hi,
            "first_below_s": below,
            "first_above_s": above,
        }

    roof_reconciliation = max(
        abs(sum(row[field] for field in story_fields)
            - raw["top_node_disp_from_gravity_mm"])
        for row, raw in zip(relative_rows, rows)
    )
    if roof_reconciliation > 1e-3:
        raise RuntimeError(
            f"Story displacements do not reconcile with roof: {roof_reconciliation:g} mm"
        )
    dt = source_summary["record_dt_s"]
    matched_summary = {
        "source_status": source_summary["status"],
        "record": source_summary["record"],
        "record_name": source_summary["record_name"],
        "record_sha256": source_summary["record_sha256"],
        "scale_factor": scale_factor,
        "node_line": source_summary["story_nodes"],
        "coordinate": "rightmost, matching cyclic backbone",
        "displacement_reference": "each story minus its t=0 gravity displacement",
        "input_samples": (f"zero at t=0; original samples at t={dt:g}.."
                          f"{source_summary['requested_end_time_s']:g} s"),
        "saved_rows": len(rows),
        "completed_end_time_s": source_summary["completed_end_time_s"],
        "gravity_offsets_mm": gravity_offsets,
        "max_roof_reconciliation_error_mm": roof_reconciliation,
        "story_ranges": comparisons,
    }
    (output / "matched_summary.json").write_text(
        json.dumps(matched_summary, indent=2), encoding="utf-8"
    )
    return matched_summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--record", type=Path, default=ELCENTRO,
                        help="PEER AT2 file in g (default: the ROM's El Centro N-S)")
    parser.add_argument("--scale", type=float, default=1.0,
                        help="multiplier applied to the record (default: 1)")
    parser.add_argument("--out",
                        help="results/ folder name (default: see module docstring)")
    parser.add_argument("--no-plots", action="store_true",
                        help="write the CSV and JSON files only")
    args = parser.parse_args(argv)
    summary = run_matched_reference(args.record, args.scale, args.out,
                                    plots=not args.no_plots)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
