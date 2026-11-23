"""Incremental dynamic analysis (IDA) of the ID2433 Python ROM, compared with the reference.

Python counterpart of ida_rom_id2433.m (the Simulink IDA, left unchanged): the
same Sa grid, stop rule, run summary and figures, but the ROM is
reduced_order_model_ID2433/python_rom/rom_id2433.py and records run in parallel.

    python ida_python_rom_id2433.py                          # run, then plot
    python ida_python_rom_id2433.py --plot-only              # plot stored runs
    python ida_python_rom_id2433.py --set storey_targeted_patterns --workers 12

Records: every IDA record in the shared Building ID2433/ground_motions/ (ida_record_catalog in
run_response_spectrum.py: horizontal .AT2 files, El Centro excluded, each
labelled by its file stem, e.g. RSN953_NORTHR_MUL009), each
scaled so that its 5%-damped Sa(T1 = 1.84 s) equals the target:
    scale factor SF = Sa_target / Sa_unscaled.
For each record, levels 0.05, 0.10, ..., 2.00 g run in increasing order until
the first failed run (a storey reaches the end of its calibrated backbone, or
another hysteresis error); records are independent and run in parallel, one
per worker process. A level that already has run_summary.json is read, not
rerun, so an interrupted IDA resumes where it stopped.

Reference: the intermediate-fidelity (OpenSees) IDA,
intermidiate_fidelity_ID2433_lumped_plasticity/ida_results/ (run it with
ida_intermediate_fidelity_id2433.py).

Writes, in results_ida_python_rom_<set>/:
  ida_summary.csv                          one row per run (same columns as the
                                           Simulink IDA's ida_summary.csv)
  <GM>/Sa_<x>g/run_summary.json            that row plus signed extrema, backbone
                                           use, record checksum, failure text
  midr_vs_sa_rom.png                       ROM IDA curves of all records
  midr_vs_sa_rom_vs_reference.png          ROM and reference, one panel per record
  roof_drift_vs_sa_rom_vs_reference.png    the same for the roof drift ratio
  capacity_rom_vs_reference.png            ROM stop Sa against the reference
                                           collapse and backbone-exit Sa
  comparison_summary.csv                   per record: ROM stop, reference
                                           collapse and exit, MIDR agreement
Units: kN, mm, s; drift ratios in %; Sa in g.
"""

import argparse
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent                      # calibration_ROM_IDA
PROJECT = HERE.parent
sys.path.insert(0, str(PROJECT / "reduced_order_model_ID2433" / "python_rom"))
sys.path.insert(0, str(HERE))
import rom_id2433 as rom  # noqa: E402
from run_response_spectrum import ida_record_catalog  # noqa: E402

GM_DIR = PROJECT / "ground_motions"                          # shared record folder
REFERENCE_DIR = PROJECT / "intermidiate_fidelity_ID2433_lumped_plasticity" / "ida_results"
DEFAULT_SET = "storey_targeted_patterns"
WORKERS = 12
T1_S, ZETA = 1.84, 0.05
STOREY_HEIGHTS_MM = np.array([4500.0, 3900.0, 3900.0, 3900.0, 3900.0])
ROOF_HEIGHT_MM = float(STOREY_HEIGHTS_MM.sum())             # 20100 mm
# INPUT:      k = 1..40, level numbers
# OPERATION:  multiply k by the 0.05 g step
# OUTPUT:     SA_LEVELS_G - 40 target Sa values in g, 0.05 to 2.00
# STOPS WHEN: k reaches 40
SA_LEVELS_G = [round(0.05 * k, 2) for k in range(1, 41)]  # main update: one level
# INPUT:      storey numbers 1..5
# OPERATION:  name one storey's drift column of the reference histories
# OUTPUT:     REF_DRIFT_COLUMNS - 5 names
# STOPS WHEN: storey 5
REF_DRIFT_COLUMNS = [f"storey_{n}_drift_mm" for n in range(1, 6)]  # main update: one name

# Figure colours (same values as vizColors in ida_rom_id2433.m).
SERIES = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100")
MARKERS = ("o", "s", "^", "d")
CRITICAL, INK, INK2, MUTED, GRID = "#d03b3b", "#0b0b0b", "#52514e", "#898781", "#e1e0d9"


# =============================================================================
# RUNS
# =============================================================================

def level_folder_name(sa_g):
    """Folder name of one Sa level, e.g. 0.05 g -> 'Sa_0p05g'.

    PURPOSE:     Same folder names as the reference and Simulink IDAs.
    INPUTS:      sa_g - float, target Sa in g.
    PROCESS:     two decimals, '.' -> 'p'.
    OUTPUTS:     str.
    ASSUMPTIONS: Sa below 10 g.
    """
    return f"Sa_{sa_g:.2f}g".replace(".", "p")


def _clean(value):
    """JSON-safe copy of a value: numpy -> Python, NaN/inf -> None.

    PURPOSE:     run_summary.json must be valid JSON (MATLAB writes null for NaN).
    INPUTS:      value - scalar, list, tuple, numpy array or dict.
    PROCESS:     recursive conversion.
    OUTPUTS:     the converted value.
    ASSUMPTIONS: none.
    """
    if isinstance(value, dict):
        # INPUT:      value - dict; OPERATION: clean one entry (dict comprehension)
        # OUTPUT:     cleaned dict; STOPS WHEN: every key is visited
        return {k: _clean(v) for k, v in value.items()}  # main update: one entry
    if isinstance(value, (list, tuple, np.ndarray)):
        # INPUT:      value - sequence; OPERATION: clean one item (list comprehension)
        # OUTPUT:     cleaned list; STOPS WHEN: every item is visited
        return [_clean(v) for v in value]  # main update: one item
    if isinstance(value, (np.floating, float)):
        return float(value) if math.isfinite(value) else None
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def run_level(gm_id, record_path, sa_unscaled_g, sa_target_g, backbone, matrices,
              backbone_set, ends, run_folder):
    """Simulate the ROM under one record scaled to one Sa(T1) target.

    PURPOSE:     One IDA point, with the same row as runOneLevel in ida_rom_id2433.m.
    INPUTS:      gm_id - str, record label; record_path - Path of the AT2 file (g);
                 sa_unscaled_g, sa_target_g - float, Sa(T1) in g;
                 backbone - list of 5 rom.Backbone; matrices - rom.RomMatrices;
                 backbone_set - str; ends - (negative ends, positive ends), mm,
                 arrays of 5; run_folder - Path where run_summary.json goes.
    PROCESS:     1) SF = sa_target / sa_unscaled; rom.read_ground_motion(record, SF);
                 2) rom.simulate (central difference; a storey leaving its
                    backbone ends the run with status 'backbone_end');
                 3) per storey: signed extrema, peak drift ratio = max|delta|/h,
                    MIDR = largest, backbone use = extremum / end of that sign;
                    roof drift ratio = max|sum delta| / 20100 mm;
                 4) failed = status != 'completed'; write run_summary.json.
    OUTPUTS:     dict, one ida_summary.csv row (drift ratios in %, rounded as in
                 the Simulink IDA).
    ASSUMPTIONS: The drifts of a failed run are values at termination
                 (censored), not the peaks the structure would have reached.
    """
    scale = sa_target_g / sa_unscaled_g
    gm = rom.read_ground_motion(record_path, scale)
    res = rom.simulate(backbone, gm, matrices=matrices)
    disp = res["interstory_displacement"]                    # mm, n x 5
    neg_end, pos_end = ends
    # The min/max/abs reductions below are vectorised loops:
    # INPUT:      disp (mm, n x 5), storey heights (mm), backbone ends (mm)
    # OPERATION:  per storey extrema over time, drift ratio and backbone use
    # OUTPUT:     smin, smax, drift, use_neg, use_pos, use - arrays of 5
    # STOPS WHEN: every storey and time step is reduced
    smin, smax = disp.min(axis=0), disp.max(axis=0)
    drift = np.maximum(-smin, smax) / STOREY_HEIGHTS_MM
    use_neg, use_pos = smin / neg_end, smax / pos_end
    use = np.maximum(use_neg, use_pos)
    roof_peak = float(np.abs(res["roof_displacement"]).max())
    failure = res["failure"] or {}
    k_mid, k_use = int(drift.argmax()), int(use.argmax())
    row = {"gm_id": gm_id, "record": Path(record_path).name,
           "sa_unscaled_g": round(sa_unscaled_g, 6), "sa_target_g": sa_target_g,
           "scale_factor": round(scale, 4), "status": res["status"],
           "end_time_s": float(res["time_s"][-1])}
    # INPUT:      drift - 5 peak drift ratios (-)
    # OPERATION:  store one storey's ratio in percent
    # OUTPUT:     row["idr_storey_<n>_pct"], n = 1..5
    # STOPS WHEN: all five storeys are stored
    for n in range(5):
        row[f"idr_storey_{n + 1}_pct"] = round(100 * float(drift[n]), 3)  # main update
    row.update({
        "midr_pct": round(100 * float(drift[k_mid]), 3), "midr_storey": k_mid + 1,
        "roof_drift_pct": round(100 * roof_peak / ROOF_HEIGHT_MM, 3),
        "failed": res["status"] != "completed",
        "failure_storey": failure.get("storey"), "failure_side": failure.get("side", ""),
        "failure_time_s": failure.get("time_s"),
        "max_range_use": round(float(use[k_use]), 3), "range_use_storey": k_use + 1,
        "range_use_side": "positive" if use_pos[k_use] >= use_neg[k_use] else "negative",
        "elapsed_s": round(res["elapsed_s"], 2),
    })
    details = {
        "backbone_set": backbone_set, "backbone_folder": str(rom.backbone_folder(backbone_set)),
        "solver": "python central difference (python_rom/rom_id2433.py)",
        "integration_dt_s": res["dt_s"],
        "record_file": gm.record, "record_sha256": gm.record_sha256,
        "record_dt_s": gm.record_dt_s, "record_npts": gm.record_npts,
        "record_pga_g": gm.record_pga_g, "record_end_time_s": gm.end_time_s,
        "samples": int(len(res["time_s"])),
        "storey_min_mm": smin, "storey_max_mm": smax,
        "backbone_negative_end_mm": neg_end, "backbone_positive_end_mm": pos_end,
        "range_use_per_storey": use,
        "peak_abs_story_force_kN": np.abs(res["story_force"]).max(axis=0),
        "peak_abs_floor_acceleration_mm_s2": np.abs(res["absolute_acceleration"]).max(axis=0),
        "peak_abs_roof_displacement_mm": roof_peak,
        "failure_trial_displacement_mm": failure.get("trial_mm"),
        "error_message": failure.get("message", ""),
    }
    run_folder.mkdir(parents=True, exist_ok=True)
    (run_folder / "run_summary.json").write_text(
        json.dumps(_clean({"row": row, "details": details}), indent=2) + "\n", encoding="utf-8")
    return _clean(row)


def run_record(gm_id, record_path, sa_unscaled_g, backbone_set, out_dir):
    """One record's whole ROM IDA, in its own worker process.

    PURPOSE:     Unit of parallel work (levels of one record run in order).
    INPUTS:      gm_id - str; record_path - Path (AT2, g); sa_unscaled_g - float (g);
                 backbone_set - str; out_dir - Path of the results folder.
    PROCESS:     load the backbone and ROM matrices once; for each level of
                 SA_LEVELS_G: read <out_dir>/<gm_id>/Sa_<x>g/run_summary.json if
                 it exists, otherwise run_level; stop after the first failed run.
    OUTPUTS:     list of row dicts, one per level.
    ASSUMPTIONS: Stored runs were made with the same backbone set.
    """
    backbone = rom.load_backbone(backbone_set)
    matrices = rom.rom_matrices()
    # INPUT:      backbone - 5 storeys; OPERATION: take one storey's two ends
    # OUTPUT:     ends - (negative ends, positive ends), mm; STOPS WHEN: storey 5
    ends = (np.array([b.d_neg[0] for b in backbone]),
            np.array([b.d_pos[-1] for b in backbone]))  # main update: backbone ends
    rows = []
    # INPUT:      SA_LEVELS_G - target Sa (g), increasing
    # OPERATION:  read or run one level
    # OUTPUT:     rows
    # STOPS WHEN: a run fails or the last level is done
    for sa in SA_LEVELS_G:
        run_folder = out_dir / gm_id / level_folder_name(sa)
        stored = run_folder / "run_summary.json"
        if stored.is_file():
            row = json.loads(stored.read_text(encoding="utf-8"))["row"]
        else:
            row = run_level(gm_id, record_path, sa_unscaled_g, sa, backbone, matrices,
                            backbone_set, ends, run_folder)
        rows.append(row)  # main update: one IDA point
        if row["failed"]:
            break
    return rows


def read_stored_summary(out_dir, order):
    """Rebuild the IDA table from every stored run_summary.json.

    PURPOSE:     --plot-only and the final summary use the runs on disk.
    INPUTS:      out_dir - Path; order - list of gm_id in record order.
    PROCESS:     for each record folder, read its levels in increasing Sa up to
                 and including the first failed run.
    OUTPUTS:     DataFrame of rows (empty if nothing is stored).
    ASSUMPTIONS: Runs above a failure are ignored (there should be none).
    """
    rows = []
    # INPUT:      order - record labels
    # OPERATION:  read one record's stored levels
    # OUTPUT:     rows
    # STOPS WHEN: every record is read
    for gm_id in order:
        # INPUT:      SA_LEVELS_G; OPERATION: read one level if stored
        # OUTPUT:     rows; STOPS WHEN: a level is missing, failed, or the last level
        for sa in SA_LEVELS_G:
            stored = out_dir / gm_id / level_folder_name(sa) / "run_summary.json"
            if not stored.is_file():
                break
            row = json.loads(stored.read_text(encoding="utf-8"))["row"]
            rows.append(row)  # main update: one stored run
            if row["failed"]:
                break
    return pd.DataFrame(rows)


# =============================================================================
# REFERENCE
# =============================================================================

def storey_label(storey, side):
    """Short storey-and-side text, e.g. (3, 'positive') -> 'S3+'.

    PURPOSE:     Labels in notes and tables.
    INPUTS:      storey - int or None; side - str 'positive' / 'negative' / ''.
    PROCESS:     'S<n>' plus '+' or '-'.
    OUTPUTS:     str ('' when storey is missing).
    ASSUMPTIONS: none.
    """
    if storey is None or (isinstance(storey, float) and not math.isfinite(storey)):
        return ""
    return f"S{int(storey)}{'+' if side == 'positive' else '-' if side == 'negative' else ''}"


def read_reference(ends, order):
    """Reference IDA curves, collapse level and first level beyond a ROM backbone end.

    PURPOSE:     Data for the comparison figures (readReference in ida_rom_id2433.m).
    INPUTS:      ends  - (negative ends, positive ends) of the ROM backbones, mm;
                 order - list of gm_id to read.
    PROCESS:     1) ida_summary.csv: completed runs give the curve; the first
                    collapsed run (non-converged, or MIDR >= 10 %) is the collapse Sa;
                 2) for each completed level in increasing Sa, read
                    <GM>/Sa_<x>g/interstorey_drift_vs_time.csv, take drifts from
                    gravity (minus row 0), and compare each storey's signed
                    extrema with the ROM ends; the first level beyond an end is
                    the 'exit' level.
    OUTPUTS:     dict gm_id -> dict(curve DataFrame, collapse_sa_g, exit_sa_g,
                 exit_midr_pct, exit_label); empty when the reference is missing.
    ASSUMPTIONS: The reference drifts are along the column line the ROM
                 backbones came from (TOP_NODE 206043 in the reference driver).
    """
    path = REFERENCE_DIR / "ida_summary.csv"
    if not path.is_file():
        print(f"No reference IDA at {path}")
        return {}
    table = pd.read_csv(path)
    table["collapsed"] = table["collapsed"].astype(str).str.lower().eq("true")
    neg_end, pos_end = ends
    out = {}
    # INPUT:      order - record labels
    # OPERATION:  collect one record's curve, collapse and exit levels
    # OUTPUT:     out[gm_id]
    # STOPS WHEN: every record is processed
    for gm_id in order:
        runs = table[table.gm_id == gm_id].sort_values("sa_target_g")
        if runs.empty:
            continue
        curve = runs[runs.status == "completed"]
        hit = runs[runs.collapsed]
        entry = {"curve": curve, "collapse_sa_g": float(hit.sa_target_g.iloc[0]) if len(hit) else np.nan,
                 "exit_sa_g": np.nan, "exit_midr_pct": np.nan, "exit_label": ""}
        # INPUT:      curve rows (completed levels), increasing Sa
        # OPERATION:  test one level's drift history against the ROM ends
        # OUTPUT:     entry exit fields at the first level beyond an end
        # STOPS WHEN: an exit is found or every completed level is checked
        for r in curve.itertuples():
            hist = REFERENCE_DIR / gm_id / level_folder_name(r.sa_target_g) / "interstorey_drift_vs_time.csv"
            if not hist.is_file():
                continue
            d = pd.read_csv(hist, usecols=REF_DRIFT_COLUMNS).to_numpy()
            d = d - d[0]                                     # mm, from gravity
            u_neg, u_pos = d.min(axis=0) / neg_end, d.max(axis=0) / pos_end
            u = np.maximum(u_neg, u_pos)
            if u.max() > 1.0:
                k = int(u.argmax())
                entry.update(exit_sa_g=float(r.sa_target_g), exit_midr_pct=float(r.midr_pct),
                             exit_label=storey_label(k + 1, "positive" if u_pos[k] >= u_neg[k]
                                                     else "negative"))  # main update: exit level
                break
        out[gm_id] = entry
    return out


# =============================================================================
# FIGURES AND TABLES
# =============================================================================

def style_axes(ax):
    """Recessive grid and axes (styleAxes in ida_rom_id2433.m).

    PURPOSE:     Common panel look.
    INPUTS:      ax - matplotlib Axes.
    PROCESS:     hairline grid, muted ticks, no top/right spines.
    OUTPUTS:     None (modifies ax).
    ASSUMPTIONS: none.
    """
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(colors=MUTED, labelsize=8, direction="out")
    # INPUT:      ax.spines (4); OPERATION: hide top/right, mute bottom/left
    # OUTPUT:     styled spines; STOPS WHEN: all four are styled
    for side, spine in ax.spines.items():
        spine.set_visible(side in ("left", "bottom"))  # main update: spine style
        spine.set_color(MUTED)


def rom_stop_text(runs):
    """Where one record's ROM IDA stopped, e.g. 'stopped at 0.45 g (S3+ end)'.

    PURPOSE:     Legend and panel notes (romStopText in ida_rom_id2433.m).
    INPUTS:      runs - DataFrame, one record's rows.
    PROCESS:     first failed level and what ended it; otherwise the top level.
    OUTPUTS:     str.
    ASSUMPTIONS: Levels above the first failure are not analysed.
    """
    failed = runs[runs.failed.astype(bool)]
    if failed.empty:
        return f"no stop up to {runs.sa_target_g.max():.2f} g"
    r = failed.iloc[0]
    what = (f"{storey_label(r.failure_storey, r.failure_side)} end" if r.status == "backbone_end"
            else r.status)
    return f"stopped at {r.sa_target_g:.2f} g ({what})"


def draw_rom_curve(ax, runs, column, color, marker, label=None):
    """One record's ROM IDA curve with its stopped run marked.

    PURPOSE:     drawRomCurve in ida_rom_id2433.m.
    INPUTS:      ax; runs - one record's rows; column - x column in %;
                 color, marker - series style; label - legend text or None.
    PROCESS:     completed runs: solid line and markers; failed run: dotted link
                 from the last completed point and a red cross.
    OUTPUTS:     the Line2D of the completed runs.
    ASSUMPTIONS: The failed run is the last row; its x value is censored.
    """
    runs = runs.sort_values("sa_target_g")
    done = ~runs.failed.astype(bool)
    x, y = runs[column].to_numpy(), runs.sa_target_g.to_numpy()
    (line,) = ax.plot(x[done], y[done], "-", color=color, lw=1.5, marker=marker, ms=4,
                      mfc=color, mec="white", mew=0.6, label=label)
    if (~done).any():
        i_stop = int(np.flatnonzero(~done.to_numpy())[0])
        if done.any():
            i_last = int(np.flatnonzero(done.to_numpy())[-1])
            ax.plot(x[[i_last, i_stop]], y[[i_last, i_stop]], ":", color=color, lw=1.2)
        ax.plot(x[i_stop], y[i_stop], "x", color=CRITICAL, ms=8, mew=1.8)
    return line


def plot_all_rom(summary, order, ends, out_dir):
    """midr_vs_sa_rom.png: ROM IDA curves of every record on one axes.

    PURPOSE:     Overview of the ROM IDA (first figure of plotIda).
    INPUTS:      summary - IDA rows; order - record labels; ends - backbone ends
                 (mm); out_dir - Path.
    PROCESS:     one curve per record (colour and marker cycle), the smallest
                 backbone end over all storeys as a vertical drift line, legend
                 outside on the right.
    OUTPUTS:     None; writes the PNG at 200 dpi.
    ASSUMPTIONS: none.
    """
    neg_end, pos_end = ends
    end_pct = 100 * np.concatenate([-neg_end, pos_end]) / np.concatenate([STOREY_HEIGHTS_MM] * 2)
    k = int(end_pct.argmin())
    end_label = storey_label(k % 5 + 1, "positive" if k >= 5 else "negative")
    fig, ax = plt.subplots(figsize=(13, 7.5))
    style_axes(ax)
    # INPUT:      order - record labels; summary rows of each
    # OPERATION:  draw one record's curve
    # OUTPUT:     curves on ax
    # STOPS WHEN: every record is drawn
    for i, gm_id in enumerate(order):
        runs = summary[summary.gm_id == gm_id]
        if len(runs):
            draw_rom_curve(ax, runs, "midr_pct", SERIES[i % 4], MARKERS[(i // 4) % 4],
                           label=f"{gm_id}: {rom_stop_text(runs)}")  # main update: one curve
    ax.axvline(end_pct[k], color=MUTED, ls="--", lw=1)
    ax.text(end_pct[k], 0.02, f" smallest backbone end: {end_label}, {end_pct[k]:.1f}%",
            color=MUTED, fontsize=8, va="bottom", transform=ax.get_xaxis_transform())
    ax.plot([], [], "x", color=CRITICAL, ms=8, mew=1.8,
            label="run stopped: a storey reached its backbone end")
    ax.set_xlim(0, max(math.ceil(summary.midr_pct.max() + 0.5), end_pct[k] + 1))
    ax.set_ylim(0, summary.sa_target_g.max() + 0.05)
    ax.set_xlabel("MIDR, maximum interstorey drift ratio (%)", color=INK2)
    ax.set_ylabel("$S_a$($T_1$ = 1.84 s, 5%) (g)", color=INK2)
    ax.set_title(f"ID2433 Python ROM IDA ({len(order)} records)", color=INK)
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=6,
              ncol=1 if len(order) <= 24 else 2, labelcolor=INK2)
    fig.tight_layout()
    fig.savefig(out_dir / "midr_vs_sa_rom.png", dpi=200, facecolor="white")
    plt.close(fig)


def plot_comparison(summary, reference, order, column, xlabel, show_exit, path, backbone_set):
    """ROM against reference IDA curves, one panel per record.

    PURPOSE:     plotComparison in ida_rom_id2433.m, for any number of records.
    INPUTS:      summary - ROM rows; reference - dict from read_reference;
                 order - record labels; column - 'midr_pct' or 'roof_drift_pct';
                 xlabel - str; show_exit - bool (diamond where the reference first
                 passes a ROM backbone end); path - PNG Path; backbone_set - str.
    PROCESS:     grid of panels (up to 6 per row), shared axes. Reference: dashed
                 grey curve of converged runs, dotted horizontal line at its
                 collapse Sa. ROM: draw_rom_curve. Note in each panel: ROM stop,
                 reference exit, reference collapse. One legend below.
    OUTPUTS:     None; writes the PNG at 200 dpi (150 dpi above 12 panels).
    ASSUMPTIONS: The x value of a stopped ROM run is censored.
    """
    xs, ys = [summary[column].to_numpy()], [summary.sa_target_g.to_numpy()]
    # INPUT:      reference entries; OPERATION: add one record's x and y values
    # OUTPUT:     xs, ys lists; STOPS WHEN: every reference record is added
    for ref in reference.values():
        xs.append(ref["curve"][column].to_numpy())
        ys.append(np.r_[ref["curve"].sa_target_g.to_numpy(), ref["collapse_sa_g"]])  # main update
    x_max = math.ceil(np.nanmax(np.concatenate(xs)) + 0.5)
    y_max = np.nanmax(np.concatenate(ys)) + 0.1
    n = len(order)
    n_cols = min(n, 6) if n > 4 else 2
    n_rows = -(-n // n_cols)
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(3.6 * n_cols, 3.0 * n_rows + 1.0),
                             sharex=True, sharey=True, squeeze=False)
    axes = axes.ravel()
    # INPUT:      unused panels; OPERATION: hide one
    # OUTPUT:     hidden axes; STOPS WHEN: every unused panel is hidden
    for ax in axes[n:]:
        ax.set_visible(False)  # main update: unused panel hidden
    # INPUT:      order - record labels
    # OPERATION:  draw one record's panel
    # OUTPUT:     n panels
    # STOPS WHEN: every record is drawn
    for ax, gm_id in zip(axes, order):
        style_axes(ax)
        note = []
        runs = summary[summary.gm_id == gm_id]
        if len(runs):
            note.append("ROM " + rom_stop_text(runs))
        ref = reference.get(gm_id)
        if ref is not None:
            c = ref["curve"]
            ax.plot(c[column], c.sa_target_g, "--", color=INK2, lw=1.1, marker=".", ms=6)
            if math.isfinite(ref["exit_sa_g"]):
                note.append(f"ref. passes ROM {ref['exit_label']} end at {ref['exit_sa_g']:.2f} g")
                if show_exit:
                    ax.plot(ref["exit_midr_pct"], ref["exit_sa_g"], "d", ms=6, mfc="none",
                            mec=INK, mew=1.1)
            if math.isfinite(ref["collapse_sa_g"]):
                x0 = c[column].iloc[-1] if len(c) else 0.0
                ax.plot([x0, x_max], [ref["collapse_sa_g"]] * 2, ":", color=INK2, lw=1.1)
                note.append(f"ref. collapses at {ref['collapse_sa_g']:.2f} g")
        if len(runs):
            draw_rom_curve(ax, runs, column, SERIES[0], MARKERS[0])  # main update: ROM curve
        ax.set_xlim(0, x_max)
        ax.set_ylim(0, y_max)
        ax.text(0.03, 0.97, "\n".join(note), transform=ax.transAxes, fontsize=6,
                color=INK2, va="top", ha="left")
        title = gm_id if gm_id.startswith("RSN") else f"{gm_id}  {runs.record.iloc[0].split('.')[0]}" \
            if len(runs) else gm_id
        ax.set_title(title, fontsize=8, color=INK, loc="left")
    handles = [
        plt.Line2D([], [], color=SERIES[0], lw=1.5, marker="o", ms=4, mfc=SERIES[0], mec="white"),
        plt.Line2D([], [], color=INK2, ls="--", lw=1.1, marker=".", ms=6),
        plt.Line2D([], [], color=CRITICAL, ls="none", marker="x", ms=8, mew=1.8),
        plt.Line2D([], [], color=INK2, ls=":", lw=1.1)]
    labels = [f"Python ROM ({backbone_set.replace('_', ' ')})", "Reference (OpenSees), converged runs",
              "ROM stopped: a storey reached its backbone end", "Reference collapse"]
    if show_exit:
        handles.append(plt.Line2D([], [], ls="none", marker="d", ms=6, mfc="none", mec=INK, mew=1.1))
        labels.append("Reference first passes a ROM backbone end")
    # Bottom band (in inches, converted to figure units): legend rows, then the x label.
    height_in = 3.0 * n_rows + 1.0
    n_leg_cols = len(labels) if n_cols >= 4 else 2
    leg_rows = -(-len(labels) // n_leg_cols)
    fig.legend(handles, labels, loc="lower center", ncol=n_leg_cols, frameon=False,
               fontsize=8, labelcolor=INK2)
    fig.supxlabel(xlabel, color=INK2, fontsize=10, y=(0.2 * leg_rows + 0.08) / height_in,
                  va="bottom")
    fig.supylabel("$S_a$($T_1$ = 1.84 s, 5%) (g)", color=INK2, fontsize=10)
    fig.suptitle("ID2433 IDA: Python ROM against the intermediate-fidelity reference",
                 color=INK, fontsize=12)
    fig.tight_layout(rect=(0.01, (0.2 * leg_rows + 0.45) / height_in, 1, 1 - 0.35 / height_in))
    fig.savefig(path, dpi=200 if n <= 12 else 150, facecolor="white")
    plt.close(fig)


def comparison_table(summary, reference, order):
    """Per-record comparison of the ROM IDA with the reference IDA.

    PURPOSE:     One table that answers 'where does each model stop, and how
                 close are the drifts before that'.
    INPUTS:      summary - ROM rows; reference - dict from read_reference;
                 order - record labels.
    PROCESS:     per record: ROM last completed and stop Sa (what stopped it);
                 reference collapse Sa and exit Sa; on levels completed by both
                 models below the reference collapse: count, median and largest
                 |MIDR ratio ROM/reference - 1|, share of levels with the same
                 most-drifted storey.
    OUTPUTS:     DataFrame, one row per record.
    ASSUMPTIONS: Same Sa grid in both IDAs.
    """
    rows = []
    # INPUT:      order - record labels
    # OPERATION:  compare one record's two IDAs
    # OUTPUT:     rows
    # STOPS WHEN: every record is compared
    for gm_id in order:
        runs = summary[summary.gm_id == gm_id].sort_values("sa_target_g")
        ref = reference.get(gm_id)
        failed = runs[runs.failed.astype(bool)]
        row = {"gm_id": gm_id, "record": runs.record.iloc[0] if len(runs) else "",
               "sa_unscaled_g": runs.sa_unscaled_g.iloc[0] if len(runs) else np.nan,
               "rom_last_completed_sa_g": runs[~runs.failed.astype(bool)].sa_target_g.max(),
               "rom_stop_sa_g": failed.sa_target_g.iloc[0] if len(failed) else np.nan,
               "rom_stop": rom_stop_text(runs) if len(runs) else "",
               "ref_collapse_sa_g": ref["collapse_sa_g"] if ref else np.nan,
               "ref_exit_sa_g": ref["exit_sa_g"] if ref else np.nan,
               "ref_exit_storey": ref["exit_label"] if ref else ""}
        if ref is not None and len(runs):
            both = runs[~runs.failed.astype(bool)].merge(
                ref["curve"][["sa_target_g", "midr_pct", "midr_storey"]], on="sa_target_g",
                suffixes=("_rom", "_ref"))
            ratio = both.midr_pct_rom / both.midr_pct_ref
            row.update({"common_levels": len(both),
                        "median_abs_midr_error_pct": 100 * float(np.median(np.abs(ratio - 1))) if len(both) else np.nan,
                        "max_abs_midr_error_pct": 100 * float(np.max(np.abs(ratio - 1))) if len(both) else np.nan,
                        "same_midr_storey_share": float((both.midr_storey_rom == both.midr_storey_ref).mean())
                        if len(both) else np.nan})
        rows.append(row)  # main update: one record
    return pd.DataFrame(rows)


def plot_capacity(table, path, backbone_set):
    """capacity_rom_vs_reference.png: where the ROM stops against the reference.

    PURPOSE:     Compare the stop / collapse intensities of all records at once.
    INPUTS:      table - DataFrame from comparison_table; path - PNG Path;
                 backbone_set - str.
    PROCESS:     x = reference Sa, y = ROM stop Sa (or last level run when the
                 ROM never stopped, drawn hollow); two markers: against the
                 reference collapse Sa and against the reference exit Sa (first
                 level where the reference passes a ROM backbone end); 1:1 line.
    OUTPUTS:     None; writes the PNG at 200 dpi.
    ASSUMPTIONS: Records without the reference value are not drawn.
    """
    fig, ax = plt.subplots(figsize=(7, 6.4))
    style_axes(ax)
    y = table.rom_stop_sa_g.fillna(table.rom_last_completed_sa_g)
    stopped = table.rom_stop_sa_g.notna()
    lim = float(np.nanmax(np.r_[y, table.ref_collapse_sa_g, table.ref_exit_sa_g, 0.5])) + 0.1
    ax.plot([0, lim], [0, lim], color=MUTED, lw=1, ls="--", label="1:1")
    # INPUT:      two reference measures with their styles
    # OPERATION:  scatter ROM stop Sa against one reference measure
    # OUTPUT:     two marker series
    # STOPS WHEN: both measures are drawn
    for col, color, marker, name in (("ref_collapse_sa_g", SERIES[1], "o", "reference collapse"),
                                     ("ref_exit_sa_g", SERIES[0], "s", "reference passes a ROM backbone end")):
        ok = table[col].notna()
        ax.scatter(table[col][ok & stopped], y[ok & stopped], s=26, color=color, marker=marker,
                   label=f"ROM stop vs {name}", zorder=3)  # main update: one series
        ax.scatter(table[col][ok & ~stopped], y[ok & ~stopped], s=26, facecolor="none",
                   edgecolor=color, marker=marker, zorder=3)
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_xlabel("Reference $S_a$($T_1$) (g)", color=INK2)
    ax.set_ylabel("Python ROM stop $S_a$($T_1$) (g)  [hollow: no stop up to the last level]", color=INK2)
    ax.set_title(f"ID2433 IDA capacity, {len(table)} records ({backbone_set.replace('_', ' ')})",
                 color=INK, fontsize=11)
    ax.legend(frameon=False, fontsize=8, loc="upper left", labelcolor=INK2)
    fig.tight_layout()
    fig.savefig(path, dpi=200, facecolor="white")
    plt.close(fig)


def read_reference_rows(order):
    """Every reference IDA row (all statuses) of the requested records.

    PURPOSE:     The per-record report needs the reference status and MIDR storey
                 of every level, including the collapse run.
    INPUTS:      order - record labels.
    PROCESS:     read REFERENCE_DIR/ida_summary.csv; keep the requested records.
    OUTPUTS:     DataFrame (empty when the reference is missing).
    ASSUMPTIONS: none.
    """
    path = REFERENCE_DIR / "ida_summary.csv"
    if not path.is_file():
        return pd.DataFrame()
    table = pd.read_csv(path)
    table["collapsed"] = table["collapsed"].astype(str).str.lower().eq("true")
    return table[table.gm_id.isin(order)]


def plot_record(runs, ref, gm_id, path, backbone_set):
    """<GM>/comparison_rom_vs_reference.png: MIDR and roof drift against Sa for one record.

    PURPOSE:     Per-record ROM-versus-reference IDA comparison, kept in the
                 record's own results folder.
    INPUTS:      runs - this record's ROM rows; ref - entry of read_reference (or
                 None); gm_id - str; path - PNG Path; backbone_set - str.
    PROCESS:     two panels (MIDR, peak roof drift ratio), Sa(T1) on y:
                 reference converged runs (dashed grey), reference collapse Sa
                 (dotted horizontal), first reference level beyond a ROM backbone
                 end (open diamond, MIDR panel), ROM curve with its stopped run
                 (draw_rom_curve). Note with the three Sa levels.
    OUTPUTS:     None; writes the PNG at 200 dpi.
    ASSUMPTIONS: The x value of a stopped ROM run is censored.
    """
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.2), sharey=True)
    note = ["ROM " + rom_stop_text(runs)]
    if ref is not None and math.isfinite(ref["exit_sa_g"]):
        note.append(f"ref. passes ROM {ref['exit_label']} end at {ref['exit_sa_g']:.2f} g")
    if ref is not None and math.isfinite(ref["collapse_sa_g"]):
        note.append(f"ref. collapses at {ref['collapse_sa_g']:.2f} g")
    y_max = max(runs.sa_target_g.max(), ref["collapse_sa_g"] if ref and math.isfinite(ref["collapse_sa_g"])
                else 0, ref["curve"].sa_target_g.max() if ref is not None and len(ref["curve"]) else 0) + 0.1
    # INPUT:      two responses (column, label); OPERATION: draw one panel
    # OUTPUT:     two panels; STOPS WHEN: both drawn
    for ax, (column, xlabel) in zip(axes, (("midr_pct", "MIDR, maximum interstorey drift ratio (%)"),
                                            ("roof_drift_pct", "Peak roof drift ratio (%)"))):
        style_axes(ax)
        xs = [runs[column].max()]
        if ref is not None and len(ref["curve"]):
            c = ref["curve"]
            xs.append(c[column].max())
            ax.plot(c[column], c.sa_target_g, "--", color=INK2, lw=1.2, marker=".", ms=7,
                    label="Reference (OpenSees), converged runs")
        x_max = math.ceil(np.nanmax(xs) + 0.5)
        if ref is not None and math.isfinite(ref["collapse_sa_g"]):
            x0 = ref["curve"][column].iloc[-1] if len(ref["curve"]) else 0.0
            ax.plot([x0, x_max], [ref["collapse_sa_g"]] * 2, ":", color=INK2, lw=1.2,
                    label="Reference collapse")
        if column == "midr_pct" and ref is not None and math.isfinite(ref["exit_sa_g"]):
            ax.plot(ref["exit_midr_pct"], ref["exit_sa_g"], "d", ms=8, mfc="none", mec=INK, mew=1.2,
                    label="Reference first passes a ROM backbone end")
        draw_rom_curve(ax, runs, column, SERIES[0], MARKERS[0],
                       label=f"Python ROM ({backbone_set.replace('_', ' ')})")  # main update: ROM curve
        ax.plot([], [], "x", color=CRITICAL, ms=8, mew=1.8, label="ROM stopped: backbone end")
        ax.set_xlim(0, x_max)
        ax.set_ylim(0, y_max)
        ax.set_xlabel(xlabel, color=INK2)
    axes[0].set_ylabel("$S_a$($T_1$ = 1.84 s, 5%) (g)", color=INK2)
    axes[0].text(0.03, 0.97, "\n".join(note), transform=axes[0].transAxes, fontsize=8,
                 color=INK2, va="top", ha="left")
    axes[1].legend(frameon=False, fontsize=8, loc="lower right", labelcolor=INK2)
    name = runs.record.iloc[0].split(".AT2")[0]
    fig.suptitle(f"{gm_id}" + ("" if gm_id == name else f"  ({name})") +
                 f": Python ROM against the reference IDA, Sa(T1) unscaled {runs.sa_unscaled_g.iloc[0]:.3f} g",
                 color=INK, fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=200, facecolor="white")
    plt.close(fig)


def write_record_report(runs, ref_rows, ref, gm_id, path, backbone_set):
    """<GM>/midr_storey_report.txt: is the MIDR in the same storey in both models?

    PURPOSE:     Per-record text report, level by level.
    INPUTS:      runs - this record's ROM rows; ref_rows - this record's reference
                 rows (all statuses); ref - entry of read_reference (or None);
                 gm_id - str; path - Path of the TXT; backbone_set - str.
    PROCESS:     header (record, unscaled Sa, ROM stop, reference collapse and
                 exit); one line per Sa level of either model: status, MIDR (%)
                 and its storey for each model, 'same' / 'different' when both
                 completed; then the count of levels with the same storey and the
                 storeys that govern each model.
    OUTPUTS:     None; writes the TXT.
    ASSUMPTIONS: The MIDR of a stopped ROM run and of a non-converged reference
                 run is not a peak response; those levels are listed but not
                 counted in the agreement.
    """
    rom_by = {round(r.sa_target_g, 2): r for r in runs.itertuples()}
    ref_by = {round(r.sa_target_g, 2): r for r in ref_rows.itertuples()}
    levels = sorted(set(rom_by) | set(ref_by))
    lines = [f"MIDR storey report: {gm_id} ({runs.record.iloc[0]})",
             f"Python ROM backbone set: {backbone_set}; reference: OpenSees intermediate-fidelity frame",
             f"Unscaled Sa(T1 = 1.84 s, 5%) = {runs.sa_unscaled_g.iloc[0]:.4f} g",
             f"ROM: {rom_stop_text(runs)}",
             "Reference: " + (f"collapses at {ref['collapse_sa_g']:.2f} g" if ref and math.isfinite(ref["collapse_sa_g"])
                              else "no collapse in the levels run") +
             (f"; first passes the ROM {ref['exit_label']} backbone end at {ref['exit_sa_g']:.2f} g"
              if ref and math.isfinite(ref["exit_sa_g"]) else ""),
             "MIDR = largest peak interstorey drift ratio over the five storeys; storey 1 = ground storey.",
             "", f"{'Sa (g)':>7}  {'ROM status':>13} {'ROM MIDR %':>10} {'ROM S':>5}   "
                 f"{'ref status':>14} {'ref MIDR %':>10} {'ref S':>5}   same storey?",
             "-" * 92]
    same = compared = 0
    rom_storeys, ref_storeys = [], []
    # INPUT:      levels - every Sa level run by either model (g)
    # OPERATION:  one level's line; count the agreement where both completed
    # OUTPUT:     lines; same, compared; storey lists
    # STOPS WHEN: every level is written
    for sa in levels:
        a, b = rom_by.get(sa), ref_by.get(sa)
        a_ok = a is not None and a.status == "completed"
        b_ok = b is not None and b.status == "completed"
        verdict = ""
        if a_ok and b_ok:
            compared += 1
            ok = int(a.midr_storey) == int(b.midr_storey)
            same += ok  # main update: agreement count
            verdict = "same" if ok else "DIFFERENT"
            rom_storeys.append(int(a.midr_storey))
            ref_storeys.append(int(b.midr_storey))
        elif a is not None or b is not None:
            verdict = "- (a model did not complete this level)"
        fa = (f"{a.status:>13} {a.midr_pct:10.3f} {int(a.midr_storey):>5}" if a is not None
              else f"{'not run':>13} {'':>10} {'':>5}")
        fb = (f"{b.status:>14} {(f'{b.midr_pct:10.3f}' if b.midr_pct < 1000 else f'{'diverged':>10}')} "
              f"{int(b.midr_storey):>5}" if b is not None else f"{'not run':>14} {'':>10} {'':>5}")
        lines.append(f"{sa:7.2f}  {fa}   {fb}   {verdict}")
    lines += ["-" * 92, ""]
    if compared:
        lines.append(f"Levels completed by both models: {compared}; MIDR in the same storey: {same} "
                     f"({100 * same / compared:.0f} %), different: {compared - same}.")
        # INPUT:      storey lists; OPERATION: count one storey (dict comprehension)
        # OUTPUT:     counts; STOPS WHEN: storeys 1..5 counted
        for label, lst in (("ROM", rom_storeys), ("Reference", ref_storeys)):
            counts = {s: lst.count(s) for s in range(1, 6) if lst.count(s)}  # main update
            lines.append(f"{label} MIDR storey over those levels: " +
                         ", ".join(f"S{s} x{n}" for s, n in counts.items()))
    else:
        lines.append("No level was completed by both models.")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def make_outputs(out_dir, order, backbone_set):
    """Rebuild ida_summary.csv, the figures and the comparison table.

    PURPOSE:     Final step of a run, and the whole of --plot-only.
    INPUTS:      out_dir - Path; order - record labels; backbone_set - str.
    PROCESS:     read_stored_summary -> ida_summary.csv; ROM backbone ends;
                 read_reference; figures; comparison_summary.csv; print the
                 ROM stop of every record.
    OUTPUTS:     None; files in out_dir.
    ASSUMPTIONS: Runs are stored under out_dir.
    """
    summary = read_stored_summary(out_dir, order)
    if summary.empty:
        print("No stored runs to summarise.")
        return
    summary.to_csv(out_dir / "ida_summary.csv", index=False)
    order = [g for g in order if g in set(summary.gm_id)]
    backbone = rom.load_backbone(backbone_set)
    # INPUT:      backbone (5 storeys); OPERATION: one storey's ends
    # OUTPUT:     ends (mm); STOPS WHEN: storey 5
    ends = (np.array([b.d_neg[0] for b in backbone]),
            np.array([b.d_pos[-1] for b in backbone]))  # main update: backbone ends
    reference = read_reference(ends, order)
    plot_all_rom(summary, order, ends, out_dir)
    plot_comparison(summary, reference, order, "midr_pct",
                    "MIDR, maximum interstorey drift ratio (%)", True,
                    out_dir / "midr_vs_sa_rom_vs_reference.png", backbone_set)
    plot_comparison(summary, reference, order, "roof_drift_pct", "Peak roof drift ratio (%)",
                    False, out_dir / "roof_drift_vs_sa_rom_vs_reference.png", backbone_set)
    table = comparison_table(summary, reference, order)
    table.to_csv(out_dir / "comparison_summary.csv", index=False, float_format="%.4g")
    plot_capacity(table, out_dir / "capacity_rom_vs_reference.png", backbone_set)
    ref_rows = read_reference_rows(order)
    # INPUT:      order - record labels
    # OPERATION:  write one record's comparison figure and MIDR storey report
    # OUTPUT:     <out_dir>/<GM>/comparison_rom_vs_reference.png, midr_storey_report.txt
    # STOPS WHEN: every record is written
    for gm_id in order:
        runs = summary[summary.gm_id == gm_id].sort_values("sa_target_g")
        rr = ref_rows[ref_rows.gm_id == gm_id] if len(ref_rows) else ref_rows
        (out_dir / gm_id).mkdir(exist_ok=True)
        plot_record(runs, reference.get(gm_id), gm_id,
                    out_dir / gm_id / "comparison_rom_vs_reference.png", backbone_set)
        write_record_report(runs, rr, reference.get(gm_id), gm_id,
                            out_dir / gm_id / "midr_storey_report.txt", backbone_set)  # main update
    print(f"{len(summary)} runs, {len(order)} records; reference found for {len(reference)}")
    # INPUT:      table rows; OPERATION: print one record's result
    # OUTPUT:     console lines; STOPS WHEN: every record is printed
    for r in table.itertuples():
        print(f"  {r.gm_id:32s} ROM {r.rom_stop:34s} ref collapse {r.ref_collapse_sa_g:5.2f} g, "
              f"exit {r.ref_exit_sa_g:5.2f} g")  # main update: one line


def main():
    """Run the parallel ROM IDA (unless --plot-only) and write the outputs.

    PURPOSE:     Entry point.
    INPUTS:      --set (backbone set, default storey_targeted_patterns),
                 --workers (default 12), --plot-only, --records (subset of
                 labels), --out (results folder).
    PROCESS:     ida_record_catalog(ground_motions/); one worker process per
                 record (run_record); then make_outputs.
    OUTPUTS:     None; files in results_ida_python_rom_<set>/.
    ASSUMPTIONS: A record whose worker raises is reported and skipped.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--set", default=DEFAULT_SET, dest="backbone_set")
    parser.add_argument("--workers", type=int, default=WORKERS)
    parser.add_argument("--plot-only", action="store_true")
    parser.add_argument("--records", nargs="+", default=None,
                        help="only these record labels (default: every record)")
    parser.add_argument("--out", default=None,
                        help="results folder (default results_ida_python_rom_<set>)")
    args = parser.parse_args()
    out_dir = Path(args.out) if args.out else HERE / f"results_ida_python_rom_{args.backbone_set}"
    out_dir.mkdir(parents=True, exist_ok=True)
    catalog = ida_record_catalog(GM_DIR, T1_S, ZETA)
    if args.records:
        # INPUT:      catalog; OPERATION: keep one requested record (dict comprehension)
        # OUTPUT:     catalog subset; STOPS WHEN: every record is checked
        catalog = {g: v for g, v in catalog.items() if g in set(args.records)}  # main update
    order = list(catalog)
    print(f"Python ROM IDA: set {args.backbone_set}, {len(order)} records, "
          f"{len(SA_LEVELS_G)} levels, {args.workers} workers -> {out_dir}", flush=True)
    if not args.plot_only:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            # INPUT:      catalog - gm_id -> (path, Sa)
            # OPERATION:  submit one record's IDA (dict comprehension)
            # OUTPUT:     futures - future -> gm_id
            # STOPS WHEN: every record is submitted
            futures = {pool.submit(run_record, g, p, sa, args.backbone_set, out_dir): g
                       for g, (p, sa) in catalog.items()}  # main update: one job
            # INPUT:      futures in finishing order
            # OPERATION:  report one finished record
            # OUTPUT:     console line
            # STOPS WHEN: every record has finished or failed
            for i, future in enumerate(as_completed(futures), start=1):
                gm_id = futures[future]
                try:
                    rows = future.result()
                except Exception as exc:  # keep the other records going
                    print(f"[{i}/{len(futures)}] {gm_id}: FAILED ({exc!r})", flush=True)
                    continue
                print(f"[{i}/{len(futures)}] {gm_id}: {rom_stop_text(pd.DataFrame(rows))}",
                      flush=True)
    make_outputs(out_dir, order, args.backbone_set)
    print(f"Saved to {out_dir}")


if __name__ == "__main__":
    main()
