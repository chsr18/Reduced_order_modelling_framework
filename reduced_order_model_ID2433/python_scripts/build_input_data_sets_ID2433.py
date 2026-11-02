"""Write the selectable backbone input sets for the Simulink model.

model_and_hysteresis_simulink/input_data_sets/<set>/ receives an envelope CSV and a
yield_points.csv built with the same rule as the active input (see
build_hybrid_backbone_ID2433.py), so the sets differ only in their backbones:

  hybrid_height_s123_frame_modal_s45       Stories 1-3 height-pattern cyclic,
                                           Stories 4-5 cyclic under the frame
                                           model's own modal patterns (active)
  height_cyclic_story5_pushover_extension  height-pattern cyclic, Story 5
                                           extended by the roof-load pushover
                                           (September 19 anchored probe)
  height_cyclic_only                       height-pattern cyclic only
                                           (input before September 27)

Select one with backboneSet before running workspace_ID2433.
"""

import json
import shutil

import pandas as pd

from build_hybrid_backbone_ID2433 import (
    BACKUP_DIR, ENVELOPE_NAME, HEIGHT_HISTORY, INPUT_DIR, ROOT, YIELD_TOLERANCE,
    hybrid_envelope, hybrid_histories, relative, sha256, yield_table,
)


SETS_DIR = ROOT / "model_and_hysteresis_simulink" / "input_data_sets"
EXTENSION = (ROOT / "results" / "simulink" / "nltha_completion_20260919" / "anchored_probe"
             / ENVELOPE_NAME)
HEIGHT_ONLY = BACKUP_DIR / ENVELOPE_NAME
HEIGHT_HISTORIES = {story: HEIGHT_HISTORY for story in range(1, 6)}


def main():
    frame, baseline, frame_modal = hybrid_envelope()
    sets = {
        "hybrid_height_s123_frame_modal_s45": dict(
            rows=frame, copy_from=None, histories=hybrid_histories(),
            sources=[baseline, *frame_modal.values()],
            description="Stories 1-3 height-pattern cyclic envelope; Stories 4 "
                        "and 5 from cyclic runs under the frame model's own "
                        "modal patterns"),
        "height_cyclic_story5_pushover_extension": dict(
            rows=pd.read_csv(EXTENSION), copy_from=EXTENSION,
            histories=HEIGHT_HISTORIES, sources=[EXTENSION],
            description="Height-pattern cyclic envelope; Story 5 extended to "
                        "+/-120 mm by the endpoint-anchored roof-load pushover"),
        "height_cyclic_only": dict(
            rows=pd.read_csv(HEIGHT_ONLY), copy_from=HEIGHT_ONLY,
            histories=HEIGHT_HISTORIES, sources=[HEIGHT_ONLY],
            description="Height-pattern cyclic envelope only (active input "
                        "before 2026-09-27)"),
    }

    for name, spec in sets.items():
        folder = SETS_DIR / name
        folder.mkdir(parents=True, exist_ok=True)
        if spec["copy_from"] is None:
            spec["rows"].to_csv(folder / ENVELOPE_NAME, index=False)
        else:
            shutil.copy2(spec["copy_from"], folder / ENVELOPE_NAME)
        yields = yield_table(spec["rows"], spec["histories"])
        yields.to_csv(folder / "yield_points.csv", index=False)
        manifest = {
            "created": "2026-09-27",
            "description": spec["description"],
            "envelope_sources": {relative(p): sha256(p) for p in spec["sources"]},
            "yield_rule": ("first displacement on the full-resolution "
                           "first-loading path where F <= (1 - tolerance) * "
                           "kUnload * d"),
            "yield_tolerance": YIELD_TOLERANCE,
            "yield_histories": {str(s): relative(p)
                                for s, p in spec["histories"].items()},
            "outputs": {f: sha256(folder / f)
                        for f in (ENVELOPE_NAME, "yield_points.csv")},
        }
        (folder / "manifest.json").write_text(json.dumps(manifest, indent=2),
                                              encoding="utf-8")

        rows = spec["rows"]
        print(f"\n{name}: {spec['description']}")
        for story in range(1, 6):
            d = rows.loc[rows.story == story, "interstory_disp_rel_gravity_mm"]
            y = yields[yields.story == story].set_index("direction")
            print(f"  S{story}: {len(d):3d} pts [{d.min():7.1f}, {d.max():6.1f}] mm  "
                  f"kUnload {y.kUnload_kN_per_mm.iloc[0]:6.2f}  "
                  f"dy +{y.dy_mm['positive']:5.1f} / {y.dy_mm['negative']:6.1f} mm")

    active = SETS_DIR / "hybrid_height_s123_frame_modal_s45"
    for f in (ENVELOPE_NAME, "yield_points.csv"):
        match = sha256(active / f) == sha256(INPUT_DIR / f)
        print(f"\ninput_data/{f} identical to the frame-modal hybrid set: {match}")


if __name__ == "__main__":
    main()
