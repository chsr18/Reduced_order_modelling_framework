"""Build the storey-targeted backbone set: every story from its own SRSS pattern.

Each story's backbone comes from a cyclic run under that story's own
SRSS-conditioned modal pattern (intermidiate_fidelity_ID2433_lumped_plasticity), so all five
backbones follow one rule instead of mixing a height-pattern run with
story-targeted runs:

  Story 1-3  backbone_extraction_results/story{1,2,3}_modal_pattern
             (SRSS pattern + isolation pair, story drift to 8 %)
  Story 4    backbone_extraction_results/story4_modal_pattern_extended
             (SRSS pattern + isolation pair, story drift to 8 %)
  Story 5    backbone_extraction_results/story5_modal_pattern
             (SRSS pattern, no pair since Story 5 shear is the roof force,
             story drift to 8 %)

All five runs use the frame model's modes (compute_frame_modal_patterns.py)
and the same extraction script, backbone_extraction_main.py.

Same row schema, kUnload fit and 5 % yield rule as the active input
(build_hybrid_backbone_ID2433.py). Writes
model_and_hysteresis_simulink/input_data_sets/storey_targeted_patterns/:
  envelope_points_all_roof_drifts.csv, yield_points.csv, manifest.json
Select it in MATLAB with backboneSet = 'storey_targeted_patterns'.

    python build_storey_targeted_backbone_ID2433.py
"""

import json
from datetime import date

import pandas as pd

from build_hybrid_backbone_ID2433 import (
    DISPLACEMENT, ENVELOPE_NAME, FORCE, INPUT_DIR, ROOT, STOREY_TARGETED_RUNS,
    YIELD_TOLERANCE, finalize_envelope, modal_rows, relative,
    sha256, yield_table,
)


SET_NAME = "storey_targeted_patterns"
SET_DIR = ROOT / "model_and_hysteresis_simulink" / "input_data_sets" / SET_NAME
# Extraction run folder behind each story; the hybrid input_data uses the
# same table for its Stories 4 and 5.
SOURCES = STOREY_TARGETED_RUNS
STOREY_HEIGHTS_MM = {1: 4500.0, 2: 3900.0, 3: 3900.0, 4: 3900.0, 5: 3900.0}


def build_envelope():
    """Assemble the five target-story envelopes in the active input's schema.

    PURPOSE:     One envelope table with each story taken from its own run.
    INPUTS:      none (SOURCES, the active envelope's column list).
    PROCESS:     1) read the active envelope's columns, so MATLAB reads both
                    files the same way;
                 2) for each story, modal_rows(story, columns, folder=run):
                    that run's target-story envelope (largest |force| of the
                    three cycles at each drift level, completed levels only);
                 3) finalize_envelope: sort, renumber, check that every branch
                    is strictly increasing.
    OUTPUTS:     (envelope DataFrame, {story: backbone points CSV path}).
    ASSUMPTIONS: Every run in SOURCES has finished and exported its
                 backbone_data folder.
    """
    columns = list(pd.read_csv(INPUT_DIR / ENVELOPE_NAME, nrows=0).columns)
    parts, paths = [], {}
    # INPUT:      SOURCES - story -> run folder
    # OPERATION:  read one story's envelope rows from its run
    # OUTPUT:     parts (DataFrames), paths (CSV paths)
    # STOPS WHEN: all five stories are read
    for story, folder in SOURCES.items():
        rows, path = modal_rows(story, columns, folder=folder)
        parts.append(rows)  # main update: one story's envelope
        paths[story] = path
    return finalize_envelope(pd.concat(parts, ignore_index=True)), paths


def summary_table(envelope):
    """Peak strength and range end of every story branch, for the console.

    PURPOSE:     Quick look at the new backbones.
    INPUTS:      envelope - DataFrame from build_envelope.
    PROCESS:     Per story and direction: largest |force|, its drift, and the
                 last drift of the branch (% of story height).
    OUTPUTS:     DataFrame, one row per story and direction.
    ASSUMPTIONS: none.
    """
    rows = []
    # INPUT:      envelope grouped by story and direction
    # OPERATION:  peak force and range end of one branch
    # OUTPUT:     rows
    # STOPS WHEN: all ten branches are summarised
    for (story, direction), branch in envelope.groupby(["story", "direction"]):
        height = STOREY_HEIGHTS_MM[story]
        peak = branch.loc[branch[FORCE].abs().idxmax()]
        end = branch.loc[branch[DISPLACEMENT].abs().idxmax()]
        rows.append({  # main update: one branch
            "story": story, "direction": direction,
            "peak_kN": round(abs(peak[FORCE]), 1),
            "drift_at_peak_pct": round(100 * abs(peak[DISPLACEMENT]) / height, 2),
            "end_drift_pct": round(100 * abs(end[DISPLACEMENT]) / height, 2),
            "force_at_end_over_peak": round(abs(end[FORCE]) / abs(peak[FORCE]), 3),
        })
    return pd.DataFrame(rows)


def main():
    """Write the storey-targeted set and print its backbones and yield points.

    PURPOSE:     Produce a backbone set MATLAB can select by name.
    INPUTS:      none.
    PROCESS:     build_envelope; yield_table with each story's own run as its
                 first-loading history; write the two CSVs and a manifest
                 with the source files' SHA-256.
    OUTPUTS:     files in SET_DIR; returns 0.
    ASSUMPTIONS: Overwrites an earlier version of this set.
    """
    envelope, paths = build_envelope()
    yields = yield_table(envelope, SOURCES)
    SET_DIR.mkdir(parents=True, exist_ok=True)
    envelope.to_csv(SET_DIR / ENVELOPE_NAME, index=False)
    yields.to_csv(SET_DIR / "yield_points.csv", index=False)
    manifest = {
        "created": date.today().isoformat(),
        "description": ("Every story from a cyclic run under its own SRSS-conditioned "
                        "modal pattern of the frame model; Stories 1-4 with an "
                        "isolation pair so the target story sets its own strength; "
                        "all five on the same 8 % story-drift protocol"),
        # INPUT:      paths - story -> backbone CSV
        # OPERATION:  hash one source file
        # OUTPUT:     {relative path: sha256}
        # STOPS WHEN: all five sources are hashed
        "envelope_sources": {relative(p): sha256(p) for p in paths.values()},  # main update
        "yield_rule": ("first displacement on the full-resolution first-loading "
                       "path where F <= (1 - tolerance) * kUnload * d"),
        "yield_tolerance": YIELD_TOLERANCE,
        # INPUT:      SOURCES
        # OPERATION:  relative path of one story's run
        # OUTPUT:     {story: path}
        # STOPS WHEN: all five stories are listed
        "yield_histories": {str(s): relative(p) for s, p in SOURCES.items()},  # main update
        "outputs": {name: sha256(SET_DIR / name)
                    for name in (ENVELOPE_NAME, "yield_points.csv")},
    }
    (SET_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(summary_table(envelope).to_string(index=False))
    print(yields[["story", "direction", "dy_mm", "force_on_history_at_dy_kN",
                  "kUnload_kN_per_mm"]].round(3).to_string(index=False))
    print(f"Written: {SET_DIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
