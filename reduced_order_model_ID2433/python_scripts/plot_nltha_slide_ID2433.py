"""Slide figure and table: ROM against the reference at recorded amplitude (scale 1), 43 records.

Reads results/python/all_records_nltha_storey_targeted_patterns.csv (peak storey drift of
both models for every record at scale 1, written by run_all_records_nltha_ID2433.py).
Writes deliverables/presentation/nltha_scale1.png (and .svg), nltha_scale1_table.csv, and
nltha_midr_combined.png (and .svg): (a) MIDR of every record, both models, sorted by the
reference MIDR (record-to-record variation); (b) the 215 storey peaks.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
CSV = ROOT / "results" / "python" / "all_records_nltha_storey_targeted_patterns.csv"
OUT = ROOT / "deliverables" / "presentation"
COLOURS = {1: "#1f5fa8", 2: "#d9622b", 3: "#2a9d6f", 4: "#c9a227", 5: "#b5508f"}


def load():
    """Peak storey drifts of both models at scale 1.

    PURPOSE:     Data of the NLTHA slide.
    INPUTS:      None (reads CSV: run_tag, storey, rom_drift_pct, reference_drift_pct,
                 difference_pct = 100 (ROM / reference - 1)).
    PROCESS:     Keep the scale-1 runs.
    OUTPUTS:     DataFrame, one row per record and storey (215 rows for 43 records).
    ASSUMPTIONS: difference_pct is signed, in %.
    """
    d = pd.read_csv(CSV)
    return d[d.run_tag.str.endswith("_scale_1")].copy()


def summary(d):
    """Mean and median errors by storey, overall, and for MIDR.

    PURPOSE:     Numbers for the slide table and tiles.
    INPUTS:      d - table from load().
    PROCESS:     error = |difference_pct|; per storey and overall: median and mean error,
                 mean signed difference (bias); share of peaks within 20 %. MIDR per record =
                 largest storey drift of each model; its error and whether both models pick
                 the same storey.
    OUTPUTS:     (by_storey DataFrame, dict of overall numbers).
    ASSUMPTIONS: Storey heights are already in the drift ratios of the CSV.
    """
    e = d.difference_pct
    rows = []
    # INPUT:      storeys 1..5 of d
    # OPERATION:  error statistics of one storey
    # OUTPUT:     rows - one dict per storey
    # STOPS WHEN: storey 5 is done
    for s, g in d.groupby("storey"):
        rows.append({"storey": int(s), "median_abs": g.difference_pct.abs().median(),
                     "mean_abs": g.difference_pct.abs().mean(), "bias": g.difference_pct.mean()})  # main update
    by_storey = pd.DataFrame(rows)
    # INPUT:      d grouped by record
    # OPERATION:  MIDR and its storey of each model for one record
    # OUTPUT:     rec - one row per record
    # STOPS WHEN: every record is done
    rec = d.groupby("run_tag").apply(lambda x: pd.Series({
        "mr": x.rom_drift_pct.max(), "mf": x.reference_drift_pct.max(),
        "sr": x.storey[x.rom_drift_pct.idxmax()], "sf": x.storey[x.reference_drift_pct.idxmax()]}))
    em = 100 * (rec.mr / rec.mf - 1)
    overall = {"records": len(rec), "peaks": len(d), "median_abs": e.abs().median(), "mean_abs": e.abs().mean(),
               "bias": e.mean(), "within20": 100 * (e.abs() <= 20).mean(),
               "midr_median_abs": em.abs().median(), "midr_mean_abs": em.abs().mean(),
               "same_storey": 100 * (rec.sr == rec.sf).mean(),
               "ref_midr_min": rec.mf.min(), "ref_midr_max": rec.mf.max()}
    return by_storey, overall


def main():
    """Draw the scatter, save the storey table, print the numbers.

    PURPOSE:     Figure for the 'NLTHA at recorded amplitude' slide.
    INPUTS:      None.
    PROCESS:     load, summary; log-log scatter of ROM against reference peak drift, one
                 colour per storey, with the 1:1 line and +/-20 % lines.
    OUTPUTS:     nltha_scale1.png / .svg, nltha_scale1_table.csv in OUT.
    ASSUMPTIONS: Error = ROM / reference - 1.
    """
    d = load()
    by_storey, overall = summary(d)
    print(by_storey.round(1).to_string())
    print({k: round(v, 2) if isinstance(v, float) else v for k, v in overall.items()})
    OUT.mkdir(parents=True, exist_ok=True)
    by_storey.to_csv(OUT / "nltha_scale1_table.csv", index=False)

    plt.rcParams.update({"font.size": 14, "axes.titlesize": 16, "axes.labelsize": 15,
                         "axes.titlelocation": "left"})
    fig, ax = plt.subplots(figsize=(7, 6.2))
    lim = (0.15, 8)
    xs = np.array(lim)
    ax.plot(xs, xs, color="#6b6a62", lw=1.2)
    ax.plot(xs, 1.2 * xs, color="#6b6a62", lw=0.8, ls=":")
    ax.plot(xs, 0.8 * xs, color="#6b6a62", lw=0.8, ls=":")
    # INPUT:      d grouped by storey
    # OPERATION:  scatter one storey's 43 peaks
    # OUTPUT:     five coloured point sets
    # STOPS WHEN: storey 5 is drawn
    for s, g in d.groupby("storey"):
        ax.scatter(g.reference_drift_pct, g.rom_drift_pct, s=34, color=COLOURS[int(s)], alpha=0.85,
                   lw=0, label=f"Storey {int(s)}")  # main update: one storey
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(*lim); ax.set_ylim(*lim)
    ticks = [0.2, 0.5, 1, 2, 4]
    ax.set_xticks(ticks, [f"{t:g}" for t in ticks]); ax.set_yticks(ticks, [f"{t:g}" for t in ticks])
    ax.minorticks_off()
    ax.set_xlabel("Reference peak storey drift (%)")
    ax.set_ylabel("ROM peak storey drift (%)")
    ax.set_title(f"{overall['peaks']} storey peaks, 1:1 and ±20 %")
    ax.legend(loc="upper left", frameon=False, fontsize=13)
    ax.grid(True, color="#e3e2dc", lw=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    # INPUT:      file suffixes
    # OPERATION:  save one format
    # OUTPUT:     image file in OUT
    # STOPS WHEN: both formats are written
    for ext in ("png", "svg"):
        fig.savefig(OUT / f"nltha_scale1.{ext}", dpi=200)  # main update: file
    print(OUT / "nltha_scale1.png")


def per_record(d):
    """MIDR of each record for both models at scale 1.

    PURPOSE:     Data of the record-to-record variation panel.
    INPUTS:      d - table from load().
    PROCESS:     MIDR = largest storey drift ratio of each model in each record; sort by
                 the reference MIDR.
    OUTPUTS:     DataFrame indexed by run_tag with columns mr (ROM, %), mf (reference, %),
                 sorted by mf.
    ASSUMPTIONS: Five storeys per record.
    """
    g = d.groupby("run_tag")
    return pd.DataFrame({"mr": g.rom_drift_pct.max(), "mf": g.reference_drift_pct.max()}).sort_values("mf")


def draw_storey_scatter(ax, d):
    """Scatter of ROM against reference peak storey drift, one colour per storey.

    PURPOSE:     Panel shared by the two NLTHA figures.
    INPUTS:      ax - Axes; d - table from load().
    PROCESS:     Log-log scatter with the 1:1 line and +/-20 % lines.
    OUTPUTS:     None (draws on ax).
    ASSUMPTIONS: Drifts between 0.15 % and 8 %.
    """
    lim = (0.15, 8)
    xs = np.array(lim)
    ax.plot(xs, xs, color="#6b6a62", lw=1.2)
    ax.plot(xs, 1.2 * xs, color="#6b6a62", lw=0.8, ls=":")
    ax.plot(xs, 0.8 * xs, color="#6b6a62", lw=0.8, ls=":")
    # INPUT:      d grouped by storey
    # OPERATION:  scatter one storey's peaks
    # OUTPUT:     five coloured point sets
    # STOPS WHEN: storey 5 is drawn
    for s, g in d.groupby("storey"):
        ax.scatter(g.reference_drift_pct, g.rom_drift_pct, s=26, color=COLOURS[int(s)], alpha=0.85,
                   lw=0, label=f"Storey {int(s)}")  # main update: one storey
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(*lim); ax.set_ylim(*lim)
    ticks = [0.2, 0.5, 1, 2, 4]
    ax.set_xticks(ticks, [f"{t:g}" for t in ticks]); ax.set_yticks(ticks, [f"{t:g}" for t in ticks])
    ax.minorticks_off()
    ax.set_xlabel("Reference peak storey drift (%)")
    ax.set_ylabel("ROM peak storey drift (%)")
    ax.legend(loc="upper left", frameon=False, fontsize=12)


def combined():
    """Two-panel figure: MIDR record by record, and the storey peaks.

    PURPOSE:     One slide showing the MIDR variation across records and the storey match.
    INPUTS:      None.
    PROCESS:     (a) per_record; reference MIDR (black dots) and ROM MIDR (blue squares) for
                 each record, sorted by the reference, joined by a thin line; El Centro and
                 Duzce BOL000 labelled; (b) draw_storey_scatter.
    OUTPUTS:     nltha_midr_combined.png / .svg in OUT.
    ASSUMPTIONS: Run tags 'elCentro_scale_1' and 'RSN1602_DUZCE_BOL000_scale_1' exist.
    """
    d = load()
    rec = per_record(d)
    x = np.arange(1, len(rec) + 1)
    plt.rcParams.update({"font.size": 14, "axes.titlesize": 16, "axes.labelsize": 15,
                         "axes.titlelocation": "left"})
    fig, (a, b) = plt.subplots(1, 2, figsize=(13.5, 5.3), gridspec_kw={"width_ratios": [1.55, 1]})
    a.vlines(x, rec.mf, rec.mr, color="#b5b4ad", lw=1)
    a.plot(x, rec.mf, "o", color="#2b2a26", ms=6, label="Reference (OpenSees)")
    a.plot(x, rec.mr, "s", color="#2a78d6", ms=5, label="ROM (Python)")
    # INPUT:      labelled records (run tag, text)
    # OPERATION:  annotate one record above its points
    # OUTPUT:     two labels on panel (a)
    # STOPS WHEN: both records are labelled
    for tag, text in (("elCentro_scale_1", "El Centro"), ("RSN1602_DUZCE_BOL000_scale_1", "Duzce BOL000")):
        if tag in rec.index:
            i = list(rec.index).index(tag)
            a.annotate(text, xy=(x[i], max(rec.mf.iloc[i], rec.mr.iloc[i])), xytext=(x[i] - 6, rec.mf.iloc[i] + 1.3),
                       fontsize=12, color="#555555",
                       arrowprops=dict(arrowstyle="-", color="#888888", lw=0.8))  # main update: label
    a.set_xlabel(f"Records sorted by reference MIDR (1 to {len(rec)})")
    a.set_ylabel("MIDR (%)")
    a.set_title("(a) MIDR of every record at scale 1")
    a.set_xlim(0, len(rec) + 1)
    a.set_ylim(0, rec[["mf", "mr"]].max().max() * 1.15)
    a.legend(loc="upper left", frameon=False, fontsize=12)
    draw_storey_scatter(b, d)
    b.set_title(f"(b) {len(d)} storey peaks, 1:1 and ±20 %")
    # INPUT:      both panels
    # OPERATION:  shared light styling
    # OUTPUT:     styled axes
    # STOPS WHEN: both are styled
    for ax in (a, b):
        ax.grid(True, color="#e3e2dc", lw=0.6)  # main update: grid
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    fig.tight_layout()
    # INPUT:      file suffixes
    # OPERATION:  save one format
    # OUTPUT:     image file in OUT
    # STOPS WHEN: both formats are written
    for ext in ("png", "svg"):
        fig.savefig(OUT / f"nltha_midr_combined.{ext}", dpi=200)  # main update: file
    print(OUT / "nltha_midr_combined.png")


if __name__ == "__main__":
    main()
    combined()
