"""Build the hybrid Simulink backbone input and its explicit yield points.

Stories 1-3 keep the height-pattern envelope rows that were active before this
change (backed up once in archive/). Stories 4 and 5 use the cyclic envelopes
of the storey-targeted runs of the intermediate-fidelity model
(backbone_extraction_results/story4_modal_pattern_extended and
story5_modal_pattern, see STOREY_TARGETED_RUNS): frame-model SRSS modal
patterns, one extraction script (backbone_extraction_main.py), story drift to
8 %. The storey_targeted_patterns set takes its Stories 4 and 5 from the same
runs, so the two sets agree there. Since 2026-10-14; before that Stories 4-5
came from results/backbone_story{4,5}_frame_modal_pattern (Sep 30, to 4-6 %).

Yield displacement: first point on each run's first-loading path where the
story force reaches YIELD_TOLERANCE below kUnload*d, with kUnload computed
exactly as load_backbone_ID2433.m does. The path is read from the extraction's
small backbone_data/first_loading_path.csv, falling back to the full
all_accepted_stories.csv for runs that predate it. The yield force is not
stored; MATLAB reads it from the backbone so the hysteresis joins the envelope
without a force jump.

Run with --check to compare the committed input against a fresh rebuild and
report anything that no longer matches the extraction.

Writes model_and_hysteresis_simulink/input_data/envelope_points_all_roof_drifts.csv,
yield_points.csv and hybrid_backbone_manifest.json.
"""

import hashlib
import json
import shutil
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent.parent
INPUT_DIR = ROOT / "model_and_hysteresis_simulink" / "input_data"
ENVELOPE_NAME = "envelope_points_all_roof_drifts.csv"
BACKUP_DIR = ROOT / "archive" / "input_data_before_hybrid_20260927"
INTERMEDIATE = ROOT.parent / "intermidiate_fidelity_ID2433_lumped_plasticity"
HEIGHT_RUN = INTERMEDIATE / "backbone_extraction_labeled"
EXTRACTION = INTERMEDIATE / "backbone_extraction_results"
# Storey-targeted extraction run behind each story: frame-model SRSS pattern
# (+ isolation pair for Stories 1-4), story drift to 8 %. Shared by this
# hybrid (Stories 4, 5) and build_storey_targeted_backbone_ID2433.py (1-5).
STOREY_TARGETED_RUNS = {
    1: EXTRACTION / "story1_modal_pattern",
    2: EXTRACTION / "story2_modal_pattern",
    3: EXTRACTION / "story3_modal_pattern",
    4: EXTRACTION / "story4_modal_pattern_extended",
    5: EXTRACTION / "story5_modal_pattern",
}
MODAL_SOURCE = "frame"


def modal_run(story):
    """Extraction run folder that supplies one story's modal backbone.

    PURPOSE: Name the single storey-targeted run used for a story.
    INPUTS:
        story : int, 1-5.
    PROCESS:
        Look the story up in STOREY_TARGETED_RUNS.
    OUTPUTS:
        pathlib.Path of the run folder (holds backbone_data/).
    ASSUMPTIONS:
        Raises KeyError for a story outside 1-5.
    """
    return STOREY_TARGETED_RUNS[story]


YIELD_TOLERANCE = 0.05
MINIMUM_YIELD_SEARCH_MM = 1.0
DISPLACEMENT = "interstory_disp_rel_gravity_mm"
FORCE = "story_restoring_force"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def relative(path):
    return Path(path).resolve().relative_to(ROOT.parent).as_posix()


def height_rows():
    """Stories 1-3 exactly as they were in the pre-hybrid active input."""
    BACKUP_DIR.mkdir(parents=True, exist_ok=True)
    baseline = BACKUP_DIR / ENVELOPE_NAME
    if not baseline.exists():
        current = pd.read_csv(INPUT_DIR / ENVELOPE_NAME)
        if "source_pattern" in current.columns:
            raise RuntimeError("input_data is already hybrid and no backup exists")
        shutil.copy2(INPUT_DIR / ENVELOPE_NAME, baseline)
    rows = pd.read_csv(baseline)
    rows = rows[rows.story.isin([1, 2, 3])].copy()
    rows["source_pattern"] = "height_pattern"
    rows["target_basis"] = "roof_drift"
    rows["source_file"] = relative(baseline)
    return rows, baseline


def modal_rows(story, columns, folder=None):
    """Target-story envelope of one modal-pattern run in the active schema.

    PURPOSE: Convert a storey-targeted run's backbone into envelope rows.
    INPUTS:
        story   : int, 1-5, the run's target story.
        columns : list of str, column order of the active envelope CSV.
        folder  : str/Path or None; a run folder holding
                  backbone_data/<folder name>_backbone_points.csv. None uses
                  modal_run(story).
    PROCESS:
        Read the backbone points, the story's load-reversal points (to count
        candidates per level) and the base reversal points (roof displacement
        per target), then map them onto the envelope schema.
    OUTPUTS:
        (rows, path): DataFrame in `columns` order (mm, kN), and the Path of
        the backbone CSV that was read.
    ASSUMPTIONS:
        The backbone file holds only `story`; raises ValueError otherwise.
    """
    folder = Path(folder) if folder is not None else modal_run(story)
    pattern = folder.name.removeprefix("backbone_")
    path = folder / "backbone_data" / f"{pattern}_backbone_points.csv"
    envelope = pd.read_csv(path)
    reversals = pd.read_csv(
        folder / "backbone_data" / f"story_{story}_load_reversal_points.csv")
    base = pd.read_csv(folder / "backbone_data" / "base_load_reversal_points.csv")
    if set(envelope.story) != {story}:
        raise ValueError(f"{path.name} does not contain only Story {story}")
    candidates = reversals.groupby(["direction", "target_abs_drift"]).size()
    roof = base.set_index("target_id").roof_disp_mm

    rows = pd.DataFrame({
        "story": story,
        "direction": envelope.direction.str.lower(),
        "point_number": 0,  # renumbered after all stories are combined
        "roof_drift_percent": np.nan,
        "target_abs_drift": envelope.target_abs_drift,
        DISPLACEMENT: envelope[DISPLACEMENT],
        FORCE: envelope[FORCE],
        "abs_interstory_displacement_mm": envelope[DISPLACEMENT].abs(),
        "abs_restoring_force_kN": envelope[FORCE].abs(),
        "cycle": envelope.cycle,
        "number_of_candidates": [
            candidates[(d, a)] for d, a in
            zip(envelope.direction, envelope.target_abs_drift)],
        "source": f"{pattern}_envelope",
        "target_id": envelope.target_id,
        "step_index": np.nan,
        "roof_disp_mm": envelope.target_id.map(roof),
        "source_pattern": pattern,
        "target_basis": "story_drift",
        "source_file": relative(path),
    })
    return rows[columns], path


def initial_stiffness(rows):
    """Same fit as initialBackboneStiffness in load_backbone_ID2433.m."""
    parts = []
    for direction in ("positive", "negative"):
        branch = rows[rows.direction == direction].sort_values(
            "target_abs_drift", kind="stable")
        parts.append(branch.head(3))
    points = pd.concat(parts)
    d = points[DISPLACEMENT].to_numpy()
    f = points[FORCE].to_numpy()
    return float(np.sum(d * f) / np.sum(d * d))


def first_loading_path(run_folder, story):
    """Outward first-loading path of one story, for the yield rule.

    Prefers the small companion file the extraction writes beside its backbone
    data; falls back to the full accepted history when a run predates it.
    """
    run_folder = Path(run_folder)
    compact = run_folder / "backbone_data" / "first_loading_path.csv"
    if compact.is_file():
        path = pd.read_csv(compact)
        path = path[path.story == story].sort_values("step_index")
        return path[DISPLACEMENT].to_numpy(), path[FORCE].to_numpy()

    history = pd.read_csv(
        run_folder / "all_accepted_stories.csv", low_memory=False,
        usecols=["step_index", "loading_stage", "story", DISPLACEMENT, FORCE])
    history = history[
        (history.loading_stage == "main_cyclic") & (history.story == story)
    ].sort_values("step_index")
    return history[DISPLACEMENT].to_numpy(), history[FORCE].to_numpy()


def yield_on_path(displacement, force, sign, k_unload):
    """First displacement where F reaches (1 - tolerance) * kUnload * d.

    The first reach is used deliberately. Later excursions can return above
    the line because other stories carry residual drift by then; that is not
    first loading, and a later yield point would suppress hysteresis.
    """
    reach = 0.0
    path = []
    for d, f in zip(sign * displacement, sign * force):
        if d > reach + 1e-9:
            reach = d
            path.append((d, f))
    d, f = np.array(path).T
    margin = f - (1.0 - YIELD_TOLERANCE) * k_unload * d
    reached = np.flatnonzero((margin <= 0.0) & (d > MINIMUM_YIELD_SEARCH_MM))
    if not len(reached) or reached[0] == 0:
        raise RuntimeError("First-loading path never reaches the yield line")
    i = reached[0]
    t = margin[i - 1] / (margin[i - 1] - margin[i])
    return sign * (d[i - 1] + t * (d[i] - d[i - 1])), \
        sign * (f[i - 1] + t * (f[i] - f[i - 1]))


HEIGHT_HISTORY = HEIGHT_RUN


def hybrid_histories():
    """Extraction run behind each story of the hybrid envelope.

    PURPOSE: Give the yield rule the run whose history belongs to each story.
    INPUTS:
        none.
    PROCESS:
        Stories 1-3 -> HEIGHT_HISTORY; Stories 4-5 -> modal_run(story).
    OUTPUTS:
        dict {story int: Path of the run folder}.
    ASSUMPTIONS:
        None.
    """
    return {
        # INPUT:      stories 1-3
        # OPERATION:  map each to the height-pattern run
        # OUTPUT:     {story: HEIGHT_HISTORY}
        # STOPS WHEN: story 3 is mapped
        **{story: HEIGHT_HISTORY for story in (1, 2, 3)},  # main update: height runs
        # INPUT:      stories 4-5
        # OPERATION:  map each to its storey-targeted run
        # OUTPUT:     {story: run folder}
        # STOPS WHEN: story 5 is mapped
        **{story: modal_run(story) for story in (4, 5)},  # main update: modal runs
    }


def hybrid_envelope():
    """Height-pattern Stories 1-3 plus storey-targeted Stories 4 and 5.

    PURPOSE: Assemble the hybrid backbone envelope written to input_data/.
    INPUTS:
        none.
    PROCESS:
        height_rows() for Stories 1-3, modal_rows() for Stories 4 and 5,
        then finalize_envelope() to order, number and check every branch.
    OUTPUTS:
        (hybrid DataFrame, baseline Path of the height rows,
         {4: Path, 5: Path} of the modal backbone CSVs).
    ASSUMPTIONS:
        Raises if any branch is not strictly increasing in displacement.
    """
    height, baseline = height_rows()
    columns = list(height.columns)
    # INPUT:      stories 4-5, columns - envelope schema
    # OPERATION:  convert one story's storey-targeted backbone to rows
    # OUTPUT:     modal - {story: (rows, path)}
    # STOPS WHEN: story 5 is converted
    modal = {story: modal_rows(story, columns) for story in (4, 5)}  # main update: modal rows
    hybrid = finalize_envelope(pd.concat(
        [height] + [rows for rows, _ in modal.values()], ignore_index=True))
    return hybrid, baseline, {story: path for story, (_, path) in modal.items()}


def finalize_envelope(rows):
    """Order an assembled envelope, number its points and check each branch.

    Rows are sorted by story, positive branch first, then displacement;
    point_number restarts at 1 in every story and direction. Raises if a
    branch is not strictly increasing in displacement, which
    load_backbone_ID2433.m and the hysteresis interpolation require.
    """
    order = {"positive": 0, "negative": 1}
    rows = rows.copy()
    rows["_order"] = rows.direction.map(order)
    rows = rows.sort_values(["story", "_order", DISPLACEMENT], kind="stable")
    rows["point_number"] = rows.groupby(["story", "direction"]).cumcount() + 1
    rows = rows.drop(columns="_order").reset_index(drop=True)
    for story, branch in rows.groupby(["story", "direction"]):
        if not branch[DISPLACEMENT].is_monotonic_increasing or \
                branch[DISPLACEMENT].duplicated().any():
            raise RuntimeError(f"Backbone {story} is not strictly increasing")
    return rows


def yield_table(rows, histories):
    """Yield points of one envelope, each from its own extraction history."""
    yield_rows = []
    for story in range(1, 6):
        story_rows = rows[rows.story == story]
        k_unload = initial_stiffness(story_rows)
        displacement, force = first_loading_path(histories[story], story)
        for direction, sign in (("positive", 1.0), ("negative", -1.0)):
            dy, f_path = yield_on_path(displacement, force, sign, k_unload)
            branch = story_rows.loc[story_rows.direction == direction, DISPLACEMENT]
            if not 0.0 < sign * dy < branch.abs().max():
                raise RuntimeError(f"Story {story} {direction} yield {dy:.3f} mm "
                                   "lies outside its backbone")
            yield_rows.append({
                "story": story,
                "direction": direction,
                "dy_mm": dy,
                "force_on_history_at_dy_kN": f_path,
                "kUnload_kN_per_mm": k_unload,
                "tolerance_below_initial_line": YIELD_TOLERANCE,
                "source_history": relative(histories[story]),
            })
    return pd.DataFrame(yield_rows)


def differences(rebuilt, current_path, tolerance=1e-9):
    """Report how a rebuilt table differs from the one on disk.

    Numbers are compared with a tolerance: writing a float to CSV and reading
    it back can change its last digit, which is not a change in the model.
    """
    if not Path(current_path).is_file():
        return ["missing"]
    current = pd.read_csv(current_path)
    if list(current.columns) != list(rebuilt.columns):
        return ["its columns no longer match the build"]
    if len(current) != len(rebuilt):
        return [f"{len(current)} rows on disk, {len(rebuilt)} rebuilt"]

    reasons = []
    for column in rebuilt.columns:
        left, right = current[column], rebuilt[column].reset_index(drop=True)
        if pd.api.types.is_numeric_dtype(right) and pd.api.types.is_numeric_dtype(left):
            scale = np.maximum(np.abs(left.to_numpy(dtype=float)), 1.0)
            gap = np.abs(left.to_numpy(dtype=float) - right.to_numpy(dtype=float))
            worst = np.nanmax(gap / scale) if len(gap) else 0.0
            if worst > tolerance:
                reasons.append(f"{column} differs by up to {np.nanmax(gap):.6g}")
        elif not left.astype(str).equals(right.astype(str)):
            reasons.append(f"{column} differs")
    return reasons


def main(check_only=False):
    hybrid, baseline, modal = hybrid_envelope()
    histories = hybrid_histories()
    yields = yield_table(hybrid, histories)

    if check_only:
        # Rebuild into memory and compare with the committed input. A mismatch
        # means an extraction was re-run without refreshing the ROM input.
        stale = []
        for name, rebuilt in ((ENVELOPE_NAME, hybrid), ("yield_points.csv", yields)):
            stale += [f"{name}: {why}" for why in differences(
                rebuilt, INPUT_DIR / name)]
        if stale:
            print("ROM input is out of date:")
            for line in stale:
                print(f"  {line}")
            print("Re-run this script without --check to refresh it.")
            return 1
        print(f"ROM input matches the extraction runs in {relative(INTERMEDIATE)}.")
        return 0

    hybrid.to_csv(INPUT_DIR / ENVELOPE_NAME, index=False)
    yields.to_csv(INPUT_DIR / "yield_points.csv", index=False)
    manifest = {
        "created": date.today().isoformat(),
        "modal_pattern_source": MODAL_SOURCE,
        "stories_4_and_5_note": ("storey-targeted runs (frame-model SRSS pattern, "
                                 "8 % story-drift protocol), the same runs as "
                                 "storey_targeted_patterns Stories 4 and 5"),
        "stories_1_to_3": {"source": relative(baseline),
                           "sha256": sha256(baseline),
                           "note": "pre-hybrid active height-pattern envelope rows"},
        "stories_4_and_5": {str(s): {"source": relative(p), "sha256": sha256(p)}
                            for s, p in modal.items()},
        "yield_rule": ("first displacement on the full-resolution first-loading "
                       "path where F <= (1 - tolerance) * kUnload * d"),
        "yield_tolerance": YIELD_TOLERANCE,
        "yield_histories": {str(s): relative(p) for s, p in histories.items()},
        "outputs": {name: sha256(INPUT_DIR / name)
                    for name in (ENVELOPE_NAME, "yield_points.csv")},
    }
    (INPUT_DIR / "hybrid_backbone_manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8")
    print(yields[["story", "direction", "dy_mm", "force_on_history_at_dy_kN",
                  "kUnload_kN_per_mm"]].round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    import sys
    raise SystemExit(main(check_only="--check" in sys.argv[1:]))
