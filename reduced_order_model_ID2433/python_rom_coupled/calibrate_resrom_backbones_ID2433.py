"""Static recalibration of the spring backbones for the coupled ROM (resrom).

Problem (found 2026-10-28): with the storey-targeted backbones used directly,
the resrom storey shear V = S F (S = K_d diag(1/k0), Patsialis & Taflanidis
2020 Eq. B.4) reproduces each storey's own cyclic-pushover backbone at only
87-91 % (Storey 2 the lowest), because the negative coupling terms subtract
the neighbours' storey-targeted (maximum) strengths, while in the frame those
neighbours carry less.

C1 - calibration. For each storey k, its own storey-targeted cyclic pushover
gives all five storey drifts at every step and the frame's storey-k shear. The
five springs (current backbones) are driven through that drift history, and
each backbone point of storey k is moved until the resrom storey-k shear at
the step that produced that point equals the frame's:
    F_k(point) <- F_k(point) + (V_frame,k - V_resrom,k) / S_kk
iterated over all storeys together (the neighbours change too) until the
largest residual is below TOLERANCE. The three smallest-drift points per
direction (which define k0 = kUnload) are kept, so k0, S and yield_points.csv
stay valid.

E1 - Storey 2 extension (--extend-storey2). Storey 2's own run continued past
its last completed 5 % cycle on the positive side before failing to converge.
Its envelope (largest force within +/- 1 mm of 210, 215, 220, 226 mm) is added
as backbone points (5.38-5.79 % drift, 1940 -> 1565 kN, falling) and
calibrated like the others; the negative side gets the mirrored values
(symmetry assumed; the measured 5 % points are -1966 / +1967 kN).

Writes python_rom_coupled/backbone_sets/<name>/: envelope_points_all_roof_drifts.csv,
yield_points.csv (copied, unchanged), calibration_history.csv, manifest.json.

    python calibrate_resrom_backbones_ID2433.py                      # -> resrom_C1
    python calibrate_resrom_backbones_ID2433.py --extend-storey2     # -> resrom_C1_E1
"""

import argparse
import json
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rom_id2433_coupled as rom  # noqa: E402

BASE_SET = "storey_targeted_patterns"
EXTRACTION = rom.ROOT.parent / "intermidiate_fidelity_ID2433_lumped_plasticity" / "backbone_extraction_results"
RUNS = {1: "story1_modal_pattern", 2: "story2_modal_pattern", 3: "story3_modal_pattern",
        4: "story4_modal_pattern_extended", 5: "story5_modal_pattern"}
E1_TARGETS_MM = (210.0, 215.0, 220.0, 226.0)
STOREY2_HEIGHT_MM = 3900.0
TOLERANCE = 0.002          # largest |V_resrom / V_frame - 1| at the calibration points
MAX_ITERATIONS = 25
FIXED_PER_DIRECTION = 3    # smallest-drift points that define kUnload


def run_histories(storey):
    """Drift and shear history of a storey's own pushover, one row per accepted step.

    PURPOSE:     Calibration data for storey k.
    INPUTS:      storey - int 1..5.
    PROCESS:     Read RUNS[storey]/all_accepted_stories.csv; pivot to steps x storeys.
    OUTPUTS:     (steps (n,), drifts (n x 5, mm), shears (n x 5, kN)).
    ASSUMPTIONS: Gravity-relative drifts, as in the backbone files.
    """
    d = pd.read_csv(EXTRACTION / RUNS[storey] / "all_accepted_stories.csv",
                    usecols=["step_index", "story", "interstory_disp_rel_gravity_mm",
                             "story_restoring_force"])
    piv_d = d.pivot(index="step_index", columns="story", values="interstory_disp_rel_gravity_mm")
    piv_v = d.pivot(index="step_index", columns="story", values="story_restoring_force")
    return piv_d.index.to_numpy(), piv_d.to_numpy(), piv_v.to_numpy()


def locate_steps(envelope, histories):
    """Step of the own pushover at which each backbone point was recorded.

    PURPOSE:     Link every envelope row to the frame state that produced it.
    INPUTS:      envelope - DataFrame (one row per backbone point);
                 histories - {storey: (steps, drifts, shears)}.
    PROCESS:     For a row of storey k, the step whose storey-k drift and force
                 match the row within 1e-6 mm and 1e-3 kN.
    OUTPUTS:     np.ndarray of step indices (NaN where no match, e.g. mirrored rows).
    ASSUMPTIONS: Backbone points are copied unrounded from the extraction.
    """
    out = np.full(len(envelope), np.nan)
    # INPUT:      envelope rows
    # OPERATION:  find the matching step of one row
    # OUTPUT:     out[i]
    # STOPS WHEN: every row is checked
    for i, row in enumerate(envelope.itertuples()):
        steps, D, V = histories[row.story]
        m = (np.abs(D[:, row.story - 1] - row.interstory_disp_rel_gravity_mm) < 1e-6) & \
            (np.abs(V[:, row.story - 1] - row.story_restoring_force) < 1e-3)
        if m.any():
            out[i] = steps[np.argmax(m)]  # main update: step of this point
    return out


def storey2_extension(histories):
    """E1: Storey 2 envelope points past its last completed 5 % cycle.

    PURPOSE:     Data-based extension of the Storey 2 backbone.
    INPUTS:      histories - {storey: (steps, drifts, shears)}.
    PROCESS:     For each target in E1_TARGETS_MM, the step with the largest
                 Storey 2 force among steps within +/- 1 mm of the target;
                 a positive row from it and a mirrored negative row.
    OUTPUTS:     DataFrame of new envelope rows (same columns as the envelope).
    ASSUMPTIONS: Negative side mirrored from the positive (no frame data there).
    """
    steps, D, V = histories[2]
    rows = []
    # INPUT:      E1_TARGETS_MM - drifts past 5 % (mm)
    # OPERATION:  envelope point near one target, plus its mirror
    # OUTPUT:     rows (two per target)
    # STOPS WHEN: all targets are done
    for t in E1_TARGETS_MM:
        m = np.flatnonzero(np.abs(D[:, 1] - t) < 1.0)
        j = m[np.argmax(V[m, 1])]
        d, f = float(D[j, 1]), float(V[j, 1])
        common = {"story": 2, "target_abs_drift": d / STOREY2_HEIGHT_MM,
                  "abs_interstory_displacement_mm": d, "abs_restoring_force_kN": f,
                  "source_pattern": RUNS[2], "target_basis": "story_drift"}
        rows.append({**common, "direction": "positive", "interstory_disp_rel_gravity_mm": d,
                     "story_restoring_force": f, "source": "E1_storey2_post_5pct", "step_index": steps[j]})
        rows.append({**common, "direction": "negative", "interstory_disp_rel_gravity_mm": -d,
                     "story_restoring_force": -f, "source": "E1_storey2_post_5pct_mirrored",
                     "step_index": np.nan})  # main update: the pair
    return pd.DataFrame(rows)


def write_set(folder, envelope):
    """Write one backbone set folder that rom.load_backbone can read.

    PURPOSE:     Envelope + unchanged yield points in a test-set folder.
    INPUTS:      folder - Path; envelope - DataFrame.
    PROCESS:     envelope_points_all_roof_drifts.csv; yield_points.csv copied
                 from the base set (kUnload and dy unchanged by construction).
    OUTPUTS:     None.
    ASSUMPTIONS: The fixed small-drift rows are untouched, so kUnload is equal.
    """
    folder.mkdir(parents=True, exist_ok=True)
    envelope.to_csv(folder / "envelope_points_all_roof_drifts.csv", index=False)
    shutil.copy2(rom.backbone_folder(BASE_SET) / "yield_points.csv", folder / "yield_points.csv")


def resrom_shear_at(job):
    """Resrom storey-k shear along storey k's own pushover, at the requested steps.

    PURPOSE:     Worker of one calibration iteration.
    INPUTS:      job - (folder of the current set, storey k, requested steps).
    PROCESS:     load_backbone(folder); S from build_coupling('resrom'); drive the
                 five springs through the drift history (commit every step) up
                 to the last requested step or the first drift outside a
                 backbone; V_k = S[k] @ F at the requested steps.
    OUTPUTS:     dict {step: V_k (kN)}; steps not reached are absent.
    ASSUMPTIONS: Same peak-oriented law as the time-history ROM.
    """
    folder, k, wanted = job
    bb = rom.load_backbone(Path(folder))
    S = rom.build_coupling("resrom", bb).S
    steps, D, _ = run_histories(k)
    lo = np.array([b.d_neg[0] for b in bb])
    hi = np.array([b.d_pos[-1] for b in bb])
    last = np.searchsorted(steps, max(wanted)) + 1
    springs = [rom.PeakOrientedStorey(b) for b in bb]
    want = set(wanted)
    out = {}
    # INPUT:      D (steps x 5) frame drifts, mm
    # OPERATION:  advance the springs to one step and commit; keep V_k when wanted
    # OUTPUT:     out[step] = V_k
    # STOPS WHEN: the last wanted step, or a drift outside a backbone
    for i in range(min(last, len(steps))):
        if np.any(D[i] < lo) or np.any(D[i] > hi):
            break
        F = np.array([sp.advance(float(x)) for x, sp in zip(D[i], springs)])
        if steps[i] in want:
            out[steps[i]] = float(S[k - 1] @ F)  # main update: resrom storey shear
    return out


def main():
    """Calibrate, then write the set and its record.

    PURPOSE:     Produce resrom_C1 (or resrom_C1_E1 with --extend-storey2).
    INPUTS:      --extend-storey2 (add the E1 points), --name (set name).
    PROCESS:     1) Base envelope; optional E1 rows; step of every row.
                 2) Iterate: write set, evaluate resrom shears (parallel per
                    storey), correct the free rows by (V_frame - V_rom)/S_kk,
                    mirrored rows follow their positive partner.
                 3) Stop at TOLERANCE or MAX_ITERATIONS; write manifest.
    OUTPUTS:     The set folder; prints the residual per iteration.
    ASSUMPTIONS: Row order of the envelope is kept.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--extend-storey2", action="store_true")
    parser.add_argument("--name", default=None)
    args = parser.parse_args()
    name = args.name or ("resrom_C1_E1" if args.extend_storey2 else "resrom_C1")
    folder = rom.TEST_BACKBONE_DIR / name

    base = pd.read_csv(rom.backbone_folder(BASE_SET) / "envelope_points_all_roof_drifts.csv")
    histories = {k: run_histories(k) for k in RUNS}
    base["step_index"] = locate_steps(base, histories)
    if args.extend_storey2:
        base = pd.concat([base, storey2_extension(histories)], ignore_index=True)
    env = base.copy()
    env["original_force_kN"] = env["story_restoring_force"]

    # The FIXED_PER_DIRECTION smallest-drift rows of each storey/direction stay.
    rank = env.groupby(["story", "direction"])["target_abs_drift"].rank(method="first")
    free = (rank > FIXED_PER_DIRECTION).to_numpy() & env["step_index"].notna().to_numpy()
    mirror = env["source"].astype(str).str.endswith("_mirrored").to_numpy()
    partner = {i: env.index[(env.source == "E1_storey2_post_5pct") &
                            np.isclose(env.interstory_disp_rel_gravity_mm,
                                       -env.loc[i, "interstory_disp_rel_gravity_mm"])][0]
               for i in env.index[mirror]}
    s_diag = np.diag(rom.build_coupling("resrom", rom.load_backbone(BASE_SET)).S)

    history = []
    # INPUT:      env - current envelope; free rows with their steps
    # OPERATION:  one fixed-point update of every free row
    # OUTPUT:     env (corrected forces), history rows
    # STOPS WHEN: residual < TOLERANCE or MAX_ITERATIONS reached
    for it in range(1, MAX_ITERATIONS + 1):
        write_set(folder, env.drop(columns=["original_force_kN"]))
        jobs = [(str(folder), k, env.loc[free & (env.story == k).to_numpy(), "step_index"].tolist())
                for k in RUNS]
        with ProcessPoolExecutor(max_workers=5) as pool:
            got = dict(zip(RUNS, pool.map(resrom_shear_at, jobs)))
        resid = []
        # INPUT:      got[k][step] - resrom shear; frame shear from the history
        # OPERATION:  correct one free row
        # OUTPUT:     env.story_restoring_force (updated)
        # STOPS WHEN: every free row is visited
        for i in env.index[free]:
            k, step = int(env.at[i, "story"]), env.at[i, "step_index"]
            if step not in got[k]:
                continue
            steps, _, V = histories[k]
            v_frame = V[np.searchsorted(steps, step), k - 1]
            r = v_frame - got[k][step]
            resid.append(abs(r / v_frame))
            env.at[i, "story_restoring_force"] += r / s_diag[k - 1]  # main update: correction
        for i, j in partner.items():
            env.at[i, "story_restoring_force"] = -env.at[j, "story_restoring_force"]
        env["abs_restoring_force_kN"] = env["story_restoring_force"].abs()
        worst = max(resid)
        history.append({"iteration": it, "points": len(resid), "max_rel_residual": worst,
                        "mean_rel_residual": float(np.mean(resid))})
        print(f"iteration {it:2d}: {len(resid)} points, max residual {100 * worst:.2f} %, "
              f"mean {100 * np.mean(resid):.2f} %", flush=True)
        if worst < TOLERANCE:
            break

    write_set(folder, env.drop(columns=["original_force_kN"]))
    env.assign(change_pct=100 * (env.story_restoring_force / env.original_force_kN - 1)) \
        .to_csv(folder / "calibration_points.csv", index=False)
    pd.DataFrame(history).to_csv(folder / "calibration_history.csv", index=False)
    (folder / "manifest.json").write_text(json.dumps({
        "created": date.today().isoformat(), "base_set": BASE_SET,
        "method": "C1 static recalibration for resrom (paper Eq. B.4): each storey's backbone "
                  "points moved until S F matches the frame storey shear at the step of its own "
                  "storey-targeted pushover that produced the point",
        "storey2_extension_E1": bool(args.extend_storey2),
        "fixed_rows_per_direction": FIXED_PER_DIRECTION, "tolerance": TOLERANCE,
        "iterations": len(history), "final_max_rel_residual": history[-1]["max_rel_residual"],
        "condensed_K": str(rom.CONDENSED_K_FILE.name)}, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {folder}")


if __name__ == "__main__":
    main()
