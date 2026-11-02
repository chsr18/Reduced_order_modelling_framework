"""Build a review-only backbone candidate from local story extrema.

Low-amplitude points through 2.5% retain the current selected envelope.
For protocol targets of 3% and above, each branch contributes its actual
maximum/minimum interstory displacement and the force at that same solver step.
Only points that extend the directional displacement record are retained.
"""
import csv
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CURRENT = ROOT / "model_and_hysteresis_simulink" / "input_data" / "envelope_points_all_roof_drifts.csv"
FULL_DIR = (ROOT / "results" / "backbone_extraction_full_resolution_run" /
            "full_resolution_from_3pct_protocol")
OUT = ROOT / "results" / "candidate_backbone_full_resolution"


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main():
    OUT.mkdir(exist_ok=True)
    current = read_csv(CURRENT)
    extrema = []
    candidate = []
    audit = []
    for story in range(1, 6):
        full = read_csv(FULL_DIR / f"story_{story}_full_resolution.csv")
        branches = defaultdict(list)
        for row in full:
            branches[int(row["target_id"])].append(row)

        for target_id in sorted(branches):
            rows = branches[target_id]
            target = float(rows[0]["target_roof_drift"])
            if target > 0:
                selected = max(rows, key=lambda r: float(r["interstory_disp_rel_gravity_mm"]))
                direction = "positive"
            else:
                selected = min(rows, key=lambda r: float(r["interstory_disp_rel_gravity_mm"]))
                direction = "negative"
            extrema.append({
                "story": story,
                "target_id": target_id,
                "target_roof_drift": target,
                "target_abs_drift": abs(target),
                "direction": direction,
                "step_index": int(selected["step_index"]),
                "roof_disp_mm": float(selected["roof_disp_mm"]),
                "interstory_disp_rel_gravity_mm": float(selected["interstory_disp_rel_gravity_mm"]),
                "story_restoring_force": float(selected["story_restoring_force"]),
                "record_type": "local_story_extremum",
            })

        for direction in ("positive", "negative"):
            sign = 1 if direction == "positive" else -1
            base = [r.copy() for r in current
                    if int(r["story"]) == story
                    and r["direction"].strip().lower() == direction
                    and float(r["target_abs_drift"]) < 0.03 - 1e-12]
            late = [r.copy() for r in extrema
                    if r["story"] == story and r["direction"] == direction]
            points = []
            for r in base:
                points.append({
                    "story": story, "direction": direction,
                    "target_abs_drift": float(r["target_abs_drift"]),
                    "interstory_disp_rel_gravity_mm": float(r["interstory_disp_rel_gravity_mm"]),
                    "story_restoring_force": float(r["story_restoring_force"]),
                    "source": "current_selected_envelope",
                    "target_id": "", "step_index": "",
                    "roof_disp_mm": "",
                })
            for r in late:
                points.append({
                    "story": story, "direction": direction,
                    "target_abs_drift": r["target_abs_drift"],
                    "interstory_disp_rel_gravity_mm": r["interstory_disp_rel_gravity_mm"],
                    "story_restoring_force": r["story_restoring_force"],
                    "source": "full_resolution_local_extremum",
                    "target_id": r["target_id"],
                    "step_index": r["step_index"],
                    "roof_disp_mm": r["roof_disp_mm"],
                })
            points.sort(key=lambda r: (r["target_abs_drift"],
                                       int(r["target_id"]) if r["target_id"] != "" else -1))
            furthest = 0.0
            retained = []
            for r in points:
                outward = sign * float(r["interstory_disp_rel_gravity_mm"])
                keep = outward > furthest + 1e-9
                audit.append({**r, "outward_magnitude_mm": outward,
                              "previous_record_mm": furthest,
                              "retained": keep,
                              "reason": "extends directional displacement record" if keep
                              else "does not extend directional displacement record"})
                if keep:
                    furthest = outward
                    retained.append(r)
            retained.sort(key=lambda r: float(r["interstory_disp_rel_gravity_mm"]))
            for number, r in enumerate(retained, 1):
                candidate.append({
                    "story": story, "direction": direction,
                    "point_number": number,
                    "roof_drift_percent": 100*float(r["target_abs_drift"]),
                    "target_abs_drift": r["target_abs_drift"],
                    "interstory_disp_rel_gravity_mm": r["interstory_disp_rel_gravity_mm"],
                    "story_restoring_force": r["story_restoring_force"],
                    "abs_interstory_displacement_mm": abs(float(r["interstory_disp_rel_gravity_mm"])),
                    "abs_restoring_force_kN": abs(float(r["story_restoring_force"])),
                    "cycle": "",
                    "number_of_candidates": "",
                    "source": r["source"],
                    "target_id": r["target_id"],
                    "step_index": r["step_index"],
                    "roof_disp_mm": r["roof_disp_mm"],
                })

    candidate_fields = [
        "story", "direction", "point_number", "roof_drift_percent",
        "target_abs_drift", "interstory_disp_rel_gravity_mm",
        "story_restoring_force", "abs_interstory_displacement_mm",
        "abs_restoring_force_kN", "cycle", "number_of_candidates",
        "source", "target_id", "step_index", "roof_disp_mm",
    ]
    write_csv(OUT / "envelope_points_all_roof_drifts.csv", candidate, candidate_fields)
    write_csv(OUT / "all_local_extrema_3pct_and_above.csv", extrema, list(extrema[0]))
    write_csv(OUT / "candidate_selection_audit.csv", audit, list(audit[0]))

    coverage = []
    for story in range(1, 6):
        history_path = (ROOT.parent / "intermidiate_fidelity_ID2433_lumped_plasticity" /
                        "backbone_extraction_labeled" /
                        "story_force_displacement" /
                        f"story_{story}_force_displacement.csv")
        history = read_csv(history_path)
        values = [float(r["interstory_disp_rel_gravity_mm"]) for r in history]
        pos = [float(r["interstory_disp_rel_gravity_mm"]) for r in candidate
               if r["story"] == story and r["direction"] == "positive"]
        neg = [float(r["interstory_disp_rel_gravity_mm"]) for r in candidate
               if r["story"] == story and r["direction"] == "negative"]
        coverage.append({
            "story": story, "history_min_mm": min(values),
            "candidate_min_mm": min(neg), "negative_margin_mm": min(values)-min(neg),
            "history_max_mm": max(values), "candidate_max_mm": max(pos),
            "positive_margin_mm": max(pos)-max(values),
            "complete_coverage": min(neg) <= min(values) and max(pos) >= max(values),
        })
    write_csv(OUT / "coverage.csv", coverage, list(coverage[0]))
    summary = {
        "method": "retain current points below 3%; above 3%, retain local story extrema only when they extend the directional displacement record",
        "candidate_points": len(candidate),
        "complete_compact_history_coverage_all_stories": all(r["complete_coverage"] for r in coverage),
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    for row in coverage:
        print(row)


if __name__ == "__main__":
    main()
