"""Summarise the ROM-vs-reference NLTHA comparison of the five project records.

    python summarize_five_records_nltha_ID2433.py

Reads, for each record (El Centro N-S, RSN953 MUL009 / MUL279, RSN900 YER270 /
YER360, all at scale 1):
  results/simulink/<record>_scale_1/rom_hybrid/comparison/comparison_metrics.csv
      ROM (current backbone) and reference peaks, written by
      compare_workspace_nltha_to_intermediate_ID2433.py;
  results/simulink/<record>_scale_1/rom_hybrid/summary.json   ROM run status;
  results/simulink/archive/old_hybrid_backbone_before_20261014/<old run>/response.csv
      the same record run with the hybrid backbone before its Story 4-5
      update on 2026-10-14 (kept for the before/after comparison);
  results/simulink/<record>_scale_1/rom_storey_targeted_patterns/comparison/...
      the same record with the storey-targeted backbone set, when it exists
      (run_five_records_nltha_ID2433('BackboneSet', 'storey_targeted_patterns')).

Writes results/simulink/five_records_summary/:
  peak_drift_summary.csv     per record and storey: reference, current ROM, old
                             ROM and storey-targeted ROM peak drift (mm and %),
                             errors, correlation
  record_error_summary.csv   per record: mean |peak error| and worst storey of
                             each ROM version
  peak_drift_profiles.png    peak drift ratio per storey, one panel per record
Units: mm, %; drift ratio = peak |interstorey displacement| / storey height.
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "simulink"      # one folder per earthquake record
ARCHIVE = RESULTS / "archive" / "old_hybrid_backbone_before_20261014"
OUT = RESULTS / "five_records_summary"
# Record run tag -> (panel title, old-hybrid run folder in ARCHIVE).
RECORDS = {
    "elCentro_scale_1": ("El Centro N-S", "nltha_workspace_hybrid_frame_modal_20260930"),
    "RSN953_NORTHR_MUL009_scale_1": ("RSN953 Northridge MUL009",
                                     "nltha_rom_RSN953_NORTHR_MUL009_scale_1"),
    "RSN953_NORTHR_MUL279_scale_1": ("RSN953 Northridge MUL279",
                                     "nltha_rom_RSN953_NORTHR_MUL279_scale_1"),
    "RSN900_LANDERS_YER270_scale_1": ("RSN900 Landers YER270",
                                      "nltha_rom_RSN900_LANDERS_YER270_scale_1"),
    "RSN900_LANDERS_YER360_scale_1": ("RSN900 Landers YER360",
                                      "nltha_rom_RSN900_LANDERS_YER360_scale_1"),
}
STOREYS = (1, 2, 3, 4, 5)
STOREY_HEIGHTS_MM = {1: 4500.0, 2: 3900.0, 3: 3900.0, 4: 3900.0, 5: 3900.0}
# Backbone set of the optional third ROM series (folder suffix of its runs).
TARGETED_SET = "storey_targeted_patterns"
# Colours: categorical slots 1-3 of the project palette (current, old,
# storey-targeted ROM); reference in secondary ink. Line style and marker also
# differ per series, so identity never rests on colour alone.
CURRENT = dict(color="#2a78d6", linestyle="-", marker="o", linewidth=2, markersize=6)
OLD = dict(color="#eb6834", linestyle=":", marker="s", linewidth=2, markersize=6)
TARGETED = dict(color="#1baf7a", linestyle="-.", marker="^", linewidth=2, markersize=7)
REFERENCE = dict(color="#52514e", linestyle="--", marker="D", linewidth=1.5, markersize=5)
INK, MUTED, GRID = "#0b0b0b", "#898781", "#e1e0d9"


def old_peaks(folder):
    """Peak |interstorey displacement| of an archived ROM run.

    PURPOSE:     Get the old-hybrid peaks for the before/after comparison.
    INPUTS:      folder - str, run folder name inside ARCHIVE.
    PROCESS:     Read response.csv; per storey, max |story_<s>_displacement_mm|.
    OUTPUTS:     dict {storey int: peak mm (float)}; NaN for every storey if
                 the archived run is missing.
    ASSUMPTIONS: The ROM displacement columns are relative to the gravity
                 state, as in the comparison script.
    """
    path = ARCHIVE / folder / "response.csv"
    if not path.is_file():
        return {s: np.nan for s in STOREYS}
    data = pd.read_csv(path)
    # INPUT:      data - ROM response, one column per storey displacement (mm)
    # OPERATION:  largest absolute value of one storey's history
    # OUTPUT:     {storey: peak mm}
    # STOPS WHEN: all five storeys are reduced
    return {s: float(data[f"story_{s}_displacement_mm"].abs().max())
            for s in STOREYS}  # main update: old peak per storey


def targeted_metrics(tag):
    """Comparison metrics and status of the storey-targeted run of one record.

    PURPOSE:     Optional third ROM series.
    INPUTS:      tag - str, record run tag, e.g. 'elCentro_scale_1'.
    PROCESS:     Read results/simulink/<tag>/rom_<TARGETED_SET>/comparison/
                 comparison_metrics.csv and its summary.json.
    OUTPUTS:     (metrics DataFrame indexed by 'response', status str), or
                 (None, '') when that run or its comparison is missing.
    ASSUMPTIONS: Same file layout as the current-hybrid runs.
    """
    run = RESULTS / tag / f"rom_{TARGETED_SET}"
    path = run / "comparison" / "comparison_metrics.csv"
    if not path.is_file():
        return None, ""
    summary = json.loads((run / "summary.json").read_text(encoding="utf-8"))
    return pd.read_csv(path).set_index("response"), summary.get("status", "")


def collect():
    """Assemble the per-storey peak table of all five records.

    PURPOSE:     One table with reference, current ROM, old ROM and (when run)
                 storey-targeted ROM peaks.
    INPUTS:      none (RECORDS, RESULTS, ARCHIVE).
    PROCESS:     For each record read comparison_metrics.csv (rows 'Story s')
                 and summary.json of the current run, the archived old run's
                 peaks and the storey-targeted run's metrics; drift ratio =
                 peak / storey height x 100; errors relative to the reference.
    OUTPUTS:     DataFrame, one row per record and storey (25 rows); the
                 storey-targeted columns are NaN where that run is missing.
    ASSUMPTIONS: Raises FileNotFoundError if a current comparison is missing.
    """
    rows = []
    # INPUT:      RECORDS - run tag -> (title, old folder)
    # OPERATION:  read one record's metrics and add five storey rows
    # OUTPUT:     rows - list of dicts
    # STOPS WHEN: every record is read
    for tag, (title, old_folder) in RECORDS.items():
        run = RESULTS / tag / "rom_hybrid"
        metrics = pd.read_csv(run / "comparison" / "comparison_metrics.csv").set_index("response")
        summary = json.loads((run / "summary.json").read_text(encoding="utf-8"))
        old = old_peaks(old_folder)
        targeted, targeted_status = targeted_metrics(tag)
        # INPUT:      STOREYS, metrics, old, targeted
        # OPERATION:  one storey's peaks, drift ratios and errors
        # OUTPUT:     appended row
        # STOPS WHEN: storey 5 is added
        for s in STOREYS:
            m = metrics.loc[f"Story {s}"]
            h = STOREY_HEIGHTS_MM[s]
            ref, cur, prev = m.intermediate_peak_abs_mm, m.simulink_peak_abs_mm, old[s]
            tgt = np.nan if targeted is None else targeted.loc[f"Story {s}"].simulink_peak_abs_mm
            tgt_r = np.nan if targeted is None else targeted.loc[f"Story {s}"].history_correlation
            rows.append({
                "record": tag, "title": title, "storey": s,
                "rom_status": summary.get("status", ""),
                "rom_end_time_s": summary.get("end_time_s", np.nan),
                "targeted_status": targeted_status,
                "reference_peak_mm": ref, "rom_peak_mm": cur, "old_rom_peak_mm": prev,
                "targeted_rom_peak_mm": tgt,
                "reference_drift_pct": 100 * ref / h, "rom_drift_pct": 100 * cur / h,
                "old_rom_drift_pct": 100 * prev / h, "targeted_rom_drift_pct": 100 * tgt / h,
                "rom_peak_error_pct": 100 * (cur - ref) / ref,
                "old_rom_peak_error_pct": 100 * (prev - ref) / ref,
                "targeted_rom_peak_error_pct": 100 * (tgt - ref) / ref,
                "rom_history_correlation": m.history_correlation,
                "targeted_rom_history_correlation": tgt_r,
            })  # main update: one storey row
    return pd.DataFrame(rows)


def record_errors(table):
    """Per-record error summary, current against old ROM.

    PURPOSE:     One line per record for a quick before/after judgement.
    INPUTS:      table - DataFrame from collect().
    PROCESS:     mean |peak error| over the five storeys and the storey with
                 the largest |error|, for each ROM version present.
    OUTPUTS:     DataFrame, one row per record.
    ASSUMPTIONS: none.
    """
    def worst(errors, storeys):
        """Storey number of the largest |error|, or NaN if all are NaN."""
        return int(storeys.iloc[errors.argmax()]) if errors.notna().any() else np.nan

    out = []
    # INPUT:      table grouped by record
    # OPERATION:  reduce one record's five storey errors
    # OUTPUT:     out - list of dicts
    # STOPS WHEN: every record is reduced
    for tag, g in table.groupby("record", sort=False):
        cur, old = g.rom_peak_error_pct.abs(), g.old_rom_peak_error_pct.abs()
        tgt = g.targeted_rom_peak_error_pct.abs()
        out.append({
            "record": tag, "rom_status": g.rom_status.iloc[0],
            "mean_abs_peak_error_pct": cur.mean(),
            "worst_storey": worst(cur, g.storey),
            "worst_abs_peak_error_pct": cur.max(),
            "old_mean_abs_peak_error_pct": old.mean(),
            "old_worst_storey": worst(old, g.storey),
            "old_worst_abs_peak_error_pct": old.max(),
            "targeted_status": g.targeted_status.iloc[0],
            "targeted_mean_abs_peak_error_pct": tgt.mean(),
            "targeted_worst_storey": worst(tgt, g.storey),
            "targeted_worst_abs_peak_error_pct": tgt.max(),
            "mean_history_correlation": g.rom_history_correlation.mean(),
            "targeted_mean_history_correlation": g.targeted_rom_history_correlation.mean(),
        })  # main update: one record
    return pd.DataFrame(out)


def plot(table):
    """Peak drift-ratio profiles, one panel per record.

    PURPOSE:     Show, storey by storey, how the current and the old ROM
                 compare with the reference.
    INPUTS:      table - DataFrame from collect().
    PROCESS:     x = peak drift ratio (%), y = storey; reference, current ROM,
                 old ROM; shared x-axis; one legend below the panels.
    OUTPUTS:     None; writes OUT / peak_drift_profiles.png at 200 dpi.
    ASSUMPTIONS: Five records (one row of five panels).
    """
    fig, axes = plt.subplots(1, len(RECORDS), figsize=(17, 5.2), sharey=True, sharex=True)
    xmax = np.nanmax(table[["reference_drift_pct", "rom_drift_pct", "old_rom_drift_pct",
                            "targeted_rom_drift_pct"]].to_numpy()) * 1.12
    has_targeted = table.targeted_rom_drift_pct.notna().any()
    # INPUT:      axes, RECORDS
    # OPERATION:  draw one record's three profiles
    # OUTPUT:     five panels
    # STOPS WHEN: every record is drawn
    for ax, (tag, (title, _)) in zip(axes, RECORDS.items()):
        g = table[table.record == tag].sort_values("storey")
        ax.plot(g.reference_drift_pct, g.storey, label="Reference (OpenSees frame)", **REFERENCE)
        ax.plot(g.old_rom_drift_pct, g.storey, label="ROM, old hybrid (before 14 Oct)", **OLD)
        if has_targeted:
            ax.plot(g.targeted_rom_drift_pct, g.storey, label="ROM, storey-targeted set",
                    **TARGETED)
        ax.plot(g.rom_drift_pct, g.storey, label="ROM, current hybrid", **CURRENT)  # main update: current ROM
        ax.set_title(title, color=INK, fontsize=10)
        ax.set_xlim(0, xmax)
        ax.set_yticks(STOREYS, [f"S{s}" for s in STOREYS])
        ax.grid(True, color=GRID, linewidth=0.8)
        ax.tick_params(colors=MUTED, labelsize=9)
        # INPUT:      ax.spines - the four axis lines
        # OPERATION:  hide top/right, mute bottom/left
        # OUTPUT:     recessive axes
        # STOPS WHEN: all four spines are styled
        for side, spine in ax.spines.items():
            spine.set_visible(side in ("left", "bottom"))  # main update: spine style
            spine.set_color(MUTED)
    axes[0].set_ylabel("Storey", color=INK)
    fig.supxlabel("Peak interstorey drift ratio (%)", color=INK, fontsize=10, y=0.075)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.0),
               ncol=len(labels), frameon=False, fontsize=9)
    fig.suptitle("ID2433 NLTHA, five records at scale 1: ROM against the reference",
                 color=INK, fontsize=12)
    fig.tight_layout(rect=(0, 0.11, 1, 0.95))
    fig.savefig(OUT / "peak_drift_profiles.png", dpi=200, facecolor="white")
    plt.close(fig)


def main():
    """Write the five-record summary tables and figure.

    PURPOSE:     Entry point.
    INPUTS:      none.
    PROCESS:     collect -> record_errors -> CSVs -> plot; print the record table.
    OUTPUTS:     None; files in OUT.
    ASSUMPTIONS: All five current runs and comparisons exist.
    """
    OUT.mkdir(parents=True, exist_ok=True)
    table = collect()
    table.to_csv(OUT / "peak_drift_summary.csv", index=False)
    errors = record_errors(table)
    errors.to_csv(OUT / "record_error_summary.csv", index=False)
    plot(table)
    print(errors.round(2).to_string(index=False))
    print(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
