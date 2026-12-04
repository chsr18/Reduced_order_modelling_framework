"""Two-panel slide figure: Python ROM against the reference IDA of ID2433 (42 records).

(a) IDA curves of all 42 records for both models, with the standard median curves
    (collapse / ROM stop counted as infinite drift);
(b) ROM MIDR against reference MIDR for every level both models completed (579),
    coloured by whether the ROM finds the same critical storey (near ties counted).

Writes deliverables/presentation/validation_ida.png (and .svg).
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT = Path(__file__).resolve().parents[2]
ROM_CSV = (PROJECT / "calibration_ROM_IDA" / "results_ida_python_rom_storey_targeted_patterns"
           / "ida_summary.csv")
REF_CSV = PROJECT / "intermidiate_fidelity_ID2433_lumped_plasticity" / "ida_results" / "ida_summary.csv"
OUT = PROJECT / "reduced_order_model_ID2433" / "deliverables" / "presentation"
REF_C, ROM_C = "#2b2a26", "#2a78d6"
# Draw the 95 % CI bands and the 90 % prediction band (off until the dispersion analysis is reviewed)
SHOW_BANDS = False
MATCH_C, MISS_C = "#2a78d6", "#eb6834"



def load_common_levels():
    """Join the ROM and reference IDA tables on the levels both models completed.

    PURPOSE:     Build the one-to-one comparison set used for every accuracy number.
    INPUTS:      None (reads ROM_CSV and REF_CSV; drifts in %, Sa in g).
    PROCESS:     Keep ROM rows with status 'completed' and not failed, reference rows
                 with status 'completed' and not collapsed; merge on record and Sa level
                 (rounded to 0.01 g). Flag the critical-storey agreement: exact, or a near
                 tie when the other model's drift in that storey is within 10 % of its MIDR.
    OUTPUTS:     DataFrame, one row per common level, with suffixes _r (ROM) and _f (frame
                 reference), plus columns same_storey (bool) and same_or_tie (bool).
    ASSUMPTIONS: Sa levels are multiples of 0.05 g in both tables.
    """
    r = pd.read_csv(ROM_CSV)
    f = pd.read_csv(REF_CSV)
    r = r[(r.status == "completed") & (~r.failed.astype(bool))].copy()
    f = f[(f.status == "completed") & (~f.collapsed.astype(bool))].copy()
    r["sa"] = r.sa_target_g.round(2)
    f["sa"] = f.sa_target_g.round(2)
    m = r.merge(f, on=["gm_id", "sa"], suffixes=("_r", "_f"))
    # Vectorised loops over all common levels:
    # INPUT:      per-storey drifts idr_storey_k_pct (%), MIDR and its storey of each model
    # OPERATION:  read each model's drift in the other model's critical storey
    # OUTPUT:     ref_at_rom, rom_at_ref (%), one value per row
    # STOPS WHEN: every row is evaluated
    idx = np.arange(len(m))
    ref_at_rom = m[[f"idr_storey_{k}_pct_f" for k in range(1, 6)]].to_numpy()[idx, m.midr_storey_r.astype(int) - 1]
    rom_at_ref = m[[f"idr_storey_{k}_pct_r" for k in range(1, 6)]].to_numpy()[idx, m.midr_storey_f.astype(int) - 1]
    m["same_storey"] = m.midr_storey_r == m.midr_storey_f
    m["same_or_tie"] = (ref_at_rom >= 0.9 * m.midr_pct_f) | (rom_at_ref >= 0.9 * m.midr_pct_r)
    return m


def load_curves(path, bad_col):
    """Read one model's IDA table as a MIDR matrix, records x Sa levels.

    PURPOSE:     IDA curves of every record, with collapse / stop as infinite drift.
    INPUTS:      path    - ida_summary.csv of the model (MIDR in %, Sa in g)
                 bad_col - 'collapsed' (reference) or 'failed' (ROM backbone end)
    PROCESS:     A level is 'bad' if its status is not 'completed' or bad_col is True.
                 Each record's MIDR is kept at completed levels; at the first bad level and
                 every level above it, MIDR = inf (the standard IDA convention for
                 collapse). Levels never run below the first bad level stay NaN.
    OUTPUTS:     DataFrame, index gm_id (42), columns Sa levels 0.05 ... 2.00 g, MIDR in %.
    ASSUMPTIONS: Each record has exactly one bad level, its last (checked for both tables).
    """
    d = pd.read_csv(path)
    d["sa"] = d.sa_target_g.round(2)
    d["bad"] = (d.status != "completed") | d[bad_col].astype(bool)
    levels = np.round(np.arange(0.05, 2.0001, 0.05), 2)
    mat = d[~d.bad].pivot(index="gm_id", columns="sa", values="midr_pct").reindex(columns=levels)
    first_bad = d[d.bad].groupby("gm_id").sa.min()
    # INPUT:      first_bad - Sa (g) of each record's collapse / stop
    # OPERATION:  set MIDR = inf at and above that level
    # OUTPUT:     mat with inf beyond collapse
    # STOPS WHEN: every record is processed
    for gm, sa_bad in first_bad.items():
        mat.loc[gm, mat.columns >= sa_bad - 1e-9] = np.inf  # main update: collapsed levels
    return mat


def standard_median(mat):
    """Record-to-record median IDA curve with collapse counted as infinite drift.

    PURPOSE:     Median MIDR at each Sa (Vamvatsikos and Cornell 2002 stripe statistics).
    INPUTS:      mat - records x Sa matrix from load_curves (%, inf = collapsed/stopped).
    PROCESS:     np.median across records at each Sa; it becomes inf once half or more of
                 the records have collapsed, so the curve ends there.
    OUTPUTS:     Series indexed by Sa (g), finite levels only, MIDR in %.
    ASSUMPTIONS: No record has a missing level below its collapse level.
    """
    med = pd.Series(np.median(mat.to_numpy(), axis=0), index=mat.columns)
    return med[np.isfinite(med)]


def median_ci(mat, n_boot=2000, seed=1):
    """95 % bootstrap confidence band of the median IDA curve.

    PURPOSE:     Confidence bounds on the median curve from the finite number of records.
    INPUTS:      mat - records x Sa matrix from load_curves (%, inf = collapsed/stopped);
                 n_boot - number of bootstrap samples; seed - random seed.
    PROCESS:     Resample the records (rows) with replacement n_boot times; take the
                 median at each Sa of each sample; 2.5 and 97.5 percentiles across samples.
    OUTPUTS:     DataFrame indexed by Sa (g) with columns lo, hi (MIDR %, may be inf where
                 a resample reaches 50 % collapse).
    ASSUMPTIONS: Records are independent; levels of one record stay together.
    """
    rng = np.random.default_rng(seed)
    x = mat.to_numpy()
    k = x.shape[0]
    meds = np.empty((n_boot, x.shape[1]))
    # INPUT:      x - records x Sa matrix; k records
    # OPERATION:  median curve of one resample of the records
    # OUTPUT:     meds[i] - one bootstrap median curve (%)
    # STOPS WHEN: n_boot resamples are done
    for i in range(n_boot):
        meds[i] = np.median(x[rng.integers(0, k, k)], axis=0)  # main update: resampled median
    return pd.DataFrame({"lo": np.percentile(meds, 2.5, axis=0), "hi": np.percentile(meds, 97.5, axis=0)},
                        index=mat.columns)


RANGES = [(0, 2, "< 2 %"), (2, 4, "2 – 4 %"), (4, 99, "> 4 %"), (0, 99, "All")]


def ratio_table(m, n_boot=2000, seed=1):
    """Predictability of the ROM: ROM / reference MIDR ratio by drift range.

    PURPOSE:     Bias with a confidence interval, dispersion, and prediction interval.
    INPUTS:      m - common-level table from load_common_levels; n_boot; seed.
    PROCESS:     r = MIDR_ROM / MIDR_ref. For each reference-MIDR range: median of r;
                 95 % CI of that median by resampling records (levels of a record kept
                 together); beta = std of ln r; 5 and 95 percentiles of r (90 % prediction
                 interval of one run).
    OUTPUTS:     DataFrame, one row per range: label, lo, hi (%), runs, median, mean,
                 median_abs_err_pct, mean_abs_err_pct, ci_lo, ci_hi, beta, p05, p95.
    ASSUMPTIONS: Records are independent samples of ground motion.
    """
    rng = np.random.default_rng(seed)
    r = m.midr_pct_r / m.midr_pct_f
    rows = []
    # INPUT:      RANGES - (lower, upper, label) of reference MIDR (%)
    # OPERATION:  statistics of r in one range
    # OUTPUT:     rows - one dict per range
    # STOPS WHEN: every range is done
    for lo, hi, label in RANGES:
        sel = (m.midr_pct_f >= lo) & (m.midr_pct_f < hi)
        groups = [g.to_numpy() for _, g in r[sel].groupby(m.gm_id[sel])]
        k = len(groups)
        boot = [np.median(np.concatenate([groups[j] for j in rng.integers(0, k, k)])) for _ in range(n_boot)]
        rows.append({"label": label, "lo": lo, "hi": hi, "runs": int(sel.sum()),
                     "median": float(np.median(r[sel])), "mean": float(r[sel].mean()),
                     "median_abs_err_pct": float(100 * (r[sel] - 1).abs().median()),
                     "mean_abs_err_pct": float(100 * (r[sel] - 1).abs().mean()), "ci_lo": float(np.percentile(boot, 2.5)),
                     "ci_hi": float(np.percentile(boot, 97.5)), "beta": float(np.log(r[sel]).std()),
                     "p05": float(r[sel].quantile(0.05)), "p95": float(r[sel].quantile(0.95))})  # main update
    return pd.DataFrame(rows)


def main():
    """Draw and save the two-panel validation figure.

    PURPOSE:     Slide figure for the validation slide.
    INPUTS:      None.
    PROCESS:     load_common_levels, load_curves, standard_median; panel (a) IDA curves + medians;
                 median_ci (95 % CI bands), ratio_table (bias, CI, beta, 90 % PI); panel (b)
                 log-log scatter with 1:1 and the 90 % prediction band, coloured by storey match.
    OUTPUTS:     validation_ida.png / .svg and validation_ratio_table.csv in OUT; prints the numbers.
    ASSUMPTIONS: MIDR error = ROM / reference - 1.
    """
    m = load_common_levels()
    err = m.midr_pct_r / m.midr_pct_f - 1
    print(f"levels {len(m)}, records {m.gm_id.nunique()}, MIDR median |err| {100 * err.abs().median():.1f} %, "
          f"same storey {100 * m.same_storey.mean():.0f} %, incl. ties {100 * m.same_or_tie.mean():.0f} %")
    ref, rom = load_curves(REF_CSV, "collapsed"), load_curves(ROM_CSV, "failed")
    med_f, med_r = standard_median(ref), standard_median(rom)
    common = med_r.index.intersection(med_f.index)
    diff = 100 * (med_r[common] / med_f[common] - 1)
    print("median ROM/ref - 1 (%):", diff.round(1).to_dict())
    ci_f, ci_r = median_ci(ref), median_ci(rom)
    tab = ratio_table(m)
    print(tab.round(3).to_string())
    OUT.mkdir(parents=True, exist_ok=True)
    tab.to_csv(OUT / "validation_ratio_table.csv", index=False)

    plt.rcParams.update({"font.size": 14, "axes.titlesize": 16, "axes.labelsize": 15,
                         "axes.titlelocation": "left"})
    fig, (a, b) = plt.subplots(1, 2, figsize=(13, 5.6))

    # (a) all 42 IDA curves of each model, with the standard medians on top
    # INPUT:      ref, rom - records x Sa MIDR matrices (%, inf beyond collapse)
    # OPERATION:  draw one record's curve up to its last finite level
    # OUTPUT:     84 thin lines on panel (a)
    # STOPS WHEN: every record of both models is drawn
    for mat, col, alpha in ((ref, "#9a998f", 0.25 if SHOW_BANDS else 0.45), (rom, "#8fbcef", 0.3 if SHOW_BANDS else 0.55)):
        for _, row in mat.iterrows():
            ok = np.isfinite(row.to_numpy())
            a.plot(row.to_numpy()[ok], row.index[ok], color=col, lw=0.8, alpha=alpha)  # main update: curve
    # 95 % confidence bands of the two medians (only where the bounds are finite)
    # INPUT:      (median, bootstrap band, colour) of each model
    # OPERATION:  shade the band of one median curve
    # OUTPUT:     two shaded bands on panel (a)
    # STOPS WHEN: both models are shaded
    for med, ci, col in ((med_f, ci_f, REF_C), (med_r, ci_r, ROM_C)) if SHOW_BANDS else ():
        band = ci.loc[med.index]
        fin = np.isfinite(band.lo) & np.isfinite(band.hi)
        a.fill_betweenx(band.index[fin], band.lo[fin], band.hi[fin], color=col, alpha=0.35, lw=0)  # main update
    a.plot(med_f.to_numpy(), med_f.index, "-o", color=REF_C, ms=4, lw=2.6, label="Reference median")
    a.plot(med_r.to_numpy(), med_r.index, "--o", color=ROM_C, ms=4, lw=2.6, label="ROM median")
    if SHOW_BANDS:
        a.fill_between([], [], [], color="#7a796f", alpha=0.35, lw=0, label="95 % CI of each median")
    a.plot([], [], color="#9a998f", lw=1, label="Reference, 42 records")
    a.plot([], [], color="#8fbcef", lw=1, label="ROM, 42 records")
    a.set_xlabel("MIDR (%)")
    a.set_ylabel(r"$S_a(T_1)$ (g)")
    a.set_title("(a) IDA curves, medians with 95 % CI" if SHOW_BANDS else "(a) IDA curves and median curves")
    a.set_xlim(0, 10)
    a.set_ylim(0, 1.9)
    a.legend(loc="upper right", frameon=False, fontsize=12)

    # (b) one-to-one comparison
    lim = (0.15, 12)
    b.axvspan(4, lim[1], color="#f4f3ef", zorder=0)
    b.text(4.3, 0.2, "> 4 % drift", color="#6b6a62", fontsize=13)
    xs = np.array(lim)
    b.plot(xs, xs, color="#6b6a62", lw=1.2)
    # 90 % prediction band of ROM / reference in each drift range
    # INPUT:      tab - ratio statistics per range (first three rows = the ranges)
    # OPERATION:  shade p05..p95 times the reference drift over one range
    # OUTPUT:     three band segments on panel (b)
    # STOPS WHEN: every range is shaded
    for k, row in tab.iloc[:3].iterrows() if SHOW_BANDS else ():
        xr = np.geomspace(max(row.lo, lim[0]), min(row.hi, lim[1]), 20)
        b.fill_between(xr, row.p05 * xr, row.p95 * xr, color="#2a78d6", alpha=0.12, lw=0,
                       label="90 % prediction band" if k == 0 else None)  # main update: band
    b.axvline(2, color="#b5b4ad", lw=0.6, ls=":")
    if not SHOW_BANDS:
        b.plot(xs, 1.2 * xs, color="#6b6a62", lw=0.8, ls=":")
        b.plot(xs, 0.8 * xs, color="#6b6a62", lw=0.8, ls=":")
    ok = m.same_or_tie
    b.scatter(m.midr_pct_f[ok], m.midr_pct_r[ok], s=14, color=MATCH_C, alpha=0.7, lw=0,
              label=f"same critical storey ({100 * ok.mean():.0f} %)")
    b.scatter(m.midr_pct_f[~ok], m.midr_pct_r[~ok], s=18, color=MISS_C, alpha=0.85, lw=0,
              label="different storey")
    b.set_xscale("log"); b.set_yscale("log")
    b.set_xlim(*lim); b.set_ylim(*lim)
    ticks = [0.2, 0.5, 1, 2, 4, 10]
    b.set_xticks(ticks, [f"{t:g}" for t in ticks]); b.set_yticks(ticks, [f"{t:g}" for t in ticks])
    b.minorticks_off()
    b.set_xlabel("Reference MIDR (%)")
    b.set_ylabel("ROM MIDR (%)")
    b.set_title(f"(b) {len(m)} IDA levels, 90 % prediction band" if SHOW_BANDS
                else f"(b) {len(m)} IDA levels, 1:1 and ±20 %")
    b.legend(loc="upper left", frameon=False, fontsize=13, markerscale=2)

    # INPUT:      both axes
    # OPERATION:  shared light styling
    # OUTPUT:     styled axes
    # STOPS WHEN: both panels are styled
    for ax in (a, b):
        ax.grid(True, color="#e3e2dc", lw=0.6)  # main update: grid
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    # INPUT:      file suffixes
    # OPERATION:  save one format
    # OUTPUT:     image file in OUT
    # STOPS WHEN: both formats are written
    for ext in ("png", "svg"):
        fig.savefig(OUT / f"validation_ida.{ext}", dpi=200)  # main update: file
    print(OUT / "validation_ida.png")


if __name__ == "__main__":
    main()
