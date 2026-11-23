"""IDA check of the coupled-storey ROM against the OpenSees reference IDA.

For every run of the reference IDA (intermidiate_fidelity_ID2433_lumped_plasticity/ida_results/
ida_summary.csv: every record in Building ID2433/ground_motions/, Sa(T1 = 1.84 s) in
0.05 g steps up to the first collapse) the Python ROM is run at the same scale
factor, on the same record file (the project's shared ground_motions/), with
each model configuration (label = coupling mode + backbone set), by default
  none            current ROM, storey_targeted_patterns
  resrom          coupled (Patsialis & Taflanidis 2020, Eq. B.4), same backbone
  resrom_C1       coupled, backbones recalibrated for resrom (C1)
  resrom_C1_E1    as C1, plus Storey 2 extended past 5 % (E1)
(--configs label=mode:set,... to choose others; missing sets are skipped).

Same measures as the reference script (ida_intermediate_fidelity_id2433.py):
peak storey drift ratio = peak |drift| / storey height (4500, 3900 x 4 mm),
MIDR = largest of them, collapse = run stopped (non-convergence for OpenSees;
backbone end or hysteresis error for the ROM) or MIDR >= 10 %.

Writes results/python/ida_coupled_test/:
  ida_rom_runs.csv          every ROM run (mode, record, Sa, storey IDRs, MIDR, status)
  ida_comparison.csv        reference vs ROM per run and storey (ratio ROM/ref)
  collapse_sa.csv           first collapse Sa per record and model
  midr_vs_sa.png            MIDR vs Sa, one panel per record
  idr_ratio_vs_sa.png       ROM/OpenSees storey IDR ratio vs Sa, one panel per storey

    python compare_ida_coupled_ID2433.py [--configs none=none:storey_targeted_patterns,...]
"""

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rom_id2433_coupled as rom  # noqa: E402

REFERENCE_DIR = rom.ROOT.parent / "intermidiate_fidelity_ID2433_lumped_plasticity"
REFERENCE_IDA = REFERENCE_DIR / "ida_results" / "ida_summary.csv"
REFERENCE_GM_DIR = rom.GROUND_MOTION_DIR   # shared record folder, the files the reference IDA ran
SIMULINK_IDA = (rom.ROOT.parent / "calibration_ROM_IDA" / "results_ida_rom_storey_targeted_patterns"
                / "ida_summary.csv")
OUT = rom.RESULTS / "ida_coupled_test"
DEFAULT_CONFIGS = ("none=none:storey_targeted_patterns", "resrom=resrom:storey_targeted_patterns",
                   "resrom_C1=resrom:resrom_C1", "resrom_C1_E1=resrom:resrom_C1_E1")
STOREY_HEIGHTS_MM = np.array([4500.0, 3900.0, 3900.0, 3900.0, 3900.0])
COLLAPSE_DRIFT_PCT = 10.0
STYLE_CYCLE = (("#2a78d6", "s"), ("#eb6834", "^"), ("#1baf7a", "D"), ("#eda100", "v"),
               ("#e87ba4", "P"))


def run_level(job):
    """One ROM run at one IDA level, reduced to the reference's measures.

    PURPOSE:     Worker of the IDA grid.
    INPUTS:      job - (gm_id, record file, sa_target_g, scale_factor, label, mode, set).
    PROCESS:     read the record from REFERENCE_GM_DIR (the file the reference
                 IDA ran), or by name through rom.read_ground_motion when it is
                 not there; simulate with the requested coupling; peak |drift| per storey
                 over the run (up to the stop for a failed run); IDR % =
                 100 peak / storey height; MIDR and its storey; collapsed if the
                 run stopped early or MIDR >= COLLAPSE_DRIFT_PCT.
    OUTPUTS:     dict (one row).
    ASSUMPTIONS: A stopped run's peaks are censored (values at termination).
    """
    gm_id, record, sa, scale, label, mode, backbone_set = job
    backbone = rom.load_backbone(backbone_set)
    record_path = REFERENCE_GM_DIR / record
    gm = rom.read_ground_motion(record_path if record_path.is_file() else record, scale)
    res = rom.simulate(backbone, gm, coupling=rom.build_coupling(mode, backbone))
    idr = 100 * np.abs(res["interstory_displacement"]).max(axis=0) / STOREY_HEIGHTS_MM
    row = {"mode": label, "gm_id": gm_id, "sa_target_g": sa, "scale_factor": scale,
           "status": res["status"], "end_time_s": float(res["time_s"][-1])}
    # INPUT:      idr - 5 peak drift ratios (%)
    # OPERATION:  store storey s's ratio in its column
    # OUTPUT:     row["idr_storey_<s>_pct"]
    # STOPS WHEN: s = 5
    for s in range(5):
        row[f"idr_storey_{s + 1}_pct"] = float(idr[s])  # main update: one storey
    row["midr_pct"] = float(idr.max())
    row["midr_storey"] = int(idr.argmax()) + 1
    row["collapsed"] = res["status"] != "completed" or idr.max() >= COLLAPSE_DRIFT_PCT
    return row


def first_collapse(df, model_col="model"):
    """First collapse Sa of each record and model.

    PURPOSE:     Collapse capacity in the IDA sense (first collapsed level).
    INPUTS:      df - rows with gm_id, sa_target_g, collapsed and model_col.
    PROCESS:     Smallest sa_target_g with collapsed = True per (gm_id, model);
                 NaN if no level collapsed.
    OUTPUTS:     DataFrame, index gm_id, one column per model (g).
    ASSUMPTIONS: Levels follow the reference grid.
    """
    hit = df[df["collapsed"]].groupby(["gm_id", model_col])["sa_target_g"].min()
    return hit.unstack(model_col)


def main():
    """Run the grid, compare with the reference and write tables and figures.

    PURPOSE:     IDA check of the coupled ROM before any Simulink port.
    INPUTS:      --configs (see the module docstring).
    PROCESS:     1) Every reference level x configuration through run_level (process pool).
                 2) Cross-check mode 'none' MIDR against the Simulink ROM IDA
                    of the same backbone, where it exists.
                 3) Merge with the reference on (gm_id, sa_target_g): per storey
                    ratio ROM/OpenSees on runs where neither collapsed.
                 4) Error by intensity band; first collapse Sa; two figures.
    OUTPUTS:     Files listed in the module docstring; prints the tables.
    ASSUMPTIONS: The reference IDA stops at each record's first collapse.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--configs", default=",".join(DEFAULT_CONFIGS))
    args = parser.parse_args()
    configs = []
    # INPUT:      label=mode:set items of --configs
    # OPERATION:  parse one item; skip a set that does not exist
    # OUTPUT:     configs - list of (label, mode, set)
    # STOPS WHEN: every item is parsed
    for item in args.configs.split(","):
        label, spec = item.split("=")
        mode, backbone_set = spec.split(":")
        try:
            rom.backbone_folder(backbone_set)
        except FileNotFoundError:
            print(f"skipping {label}: backbone set {backbone_set} not found")
            continue
        configs.append((label, mode, backbone_set))  # main update: one configuration
    labels = [c[0] for c in configs]
    style = {"OpenSees": ("#5f5e57", "o", "-")}
    style.update({lab: (*STYLE_CYCLE[i % len(STYLE_CYCLE)], "--") for i, lab in enumerate(labels)})

    ref = pd.read_csv(REFERENCE_IDA)
    ref["collapsed"] = ref["collapsed"].astype(str).str.lower() == "true"
    jobs = [(r.gm_id, r.record, r.sa_target_g, r.scale_factor, *c)
            for r in ref.itertuples() for c in configs]
    with ProcessPoolExecutor(max_workers=6) as pool:
        runs = pd.DataFrame(list(pool.map(run_level, jobs)))
    OUT.mkdir(parents=True, exist_ok=True)
    runs.to_csv(OUT / "ida_rom_runs.csv", index=False)

    if SIMULINK_IDA.is_file() and "none" in labels:
        sim = pd.read_csv(SIMULINK_IDA)
        # The Simulink IDA labels its records GM-A1..GM-B2; the reference (and so
        # `runs`) uses the file stem. Relabel the Simulink rows by file stem.
        sim["gm_id"] = sim["record"].str.replace(r"\.at2$", "", case=False, regex=True)
        sim = sim[["gm_id", "sa_target_g", "midr_pct"]]
        chk = runs[runs["mode"] == "none"].merge(sim, on=["gm_id", "sa_target_g"],
                                                 suffixes=("_py", "_simulink"))
        print(f"Python 'none' vs Simulink ROM IDA: {len(chk)} common runs, median MIDR ratio "
              f"{np.median(chk.midr_pct_py / chk.midr_pct_simulink):.3f}, "
              f"max |diff| {np.abs(chk.midr_pct_py - chk.midr_pct_simulink).max():.3f} %")

    cols = [f"idr_storey_{s}_pct" for s in range(1, 6)] + ["midr_pct"]
    merged = runs.merge(ref[["gm_id", "sa_target_g", "collapsed"] + cols],
                        on=["gm_id", "sa_target_g"], suffixes=("", "_ref"))
    ok = merged[~merged["collapsed"] & ~merged["collapsed_ref"]].copy()
    # INPUT:      ROM and reference IDR columns of the non-collapsed runs
    # OPERATION:  ratio ROM / OpenSees for one storey (and MIDR)
    # OUTPUT:     ok["ratio_<col>"]
    # STOPS WHEN: every column is done
    for c in cols:
        ok[f"ratio_{c}"] = ok[c] / ok[f"{c}_ref"]  # main update: ratio column
    ok.to_csv(OUT / "ida_comparison.csv", index=False)

    bands = pd.cut(ok["sa_target_g"], [0, 0.15, 0.4, 0.8, 2.0],
                   labels=["Sa<=0.15 g (elastic)", "0.2-0.4 g", "0.45-0.8 g", ">0.8 g"])
    err = ok.assign(band=bands)
    # INPUT:      ratio columns
    # OPERATION:  |ratio - 1| in % per storey, vectorised over rows
    # OUTPUT:     err["abserr_<col>"]
    # STOPS WHEN: every column is done
    for c in cols:
        err[f"abserr_{c}"] = 100 * (err[f"ratio_{c}"] - 1).abs()
    table = err.groupby(["band", "mode"], observed=True)[[f"abserr_{c}" for c in cols]].mean()
    table.columns = [f"S{s}" for s in range(1, 6)] + ["MIDR"]
    table["n_runs"] = err.groupby(["band", "mode"], observed=True).size()
    table.round(1).to_csv(OUT / "ida_error_by_band.csv")
    bias = err.groupby(["band", "mode"], observed=True)[[f"ratio_{c}" for c in cols]].median()
    bias.columns = [f"S{s}" for s in range(1, 6)] + ["MIDR"]

    both = pd.concat([ref.assign(model="OpenSees"), runs.rename(columns={"mode": "model"})])
    collapse = first_collapse(both).reindex(columns=["OpenSees"] + labels)
    collapse.to_csv(OUT / "collapse_sa.csv")

    # Figure 1: MIDR vs Sa per record, one panel per record (up to 6 per row).
    gm_ids = sorted(ref["gm_id"].unique())
    n_cols = min(len(gm_ids), 6)
    n_rows = -(-len(gm_ids) // n_cols)                      # ceiling division
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(4.5 * n_cols, 4.8 * n_rows),
                             sharey=True, squeeze=False)
    axes = axes.ravel()
    # INPUT:      axes beyond the number of records
    # OPERATION:  hide one unused panel
    # OUTPUT:     unused panels switched off
    # STOPS WHEN: every unused panel is hidden
    for ax in axes[len(gm_ids):]:
        ax.set_visible(False)  # main update: unused panel hidden
    # INPUT:      both - reference and ROM rows
    # OPERATION:  one panel per record, one curve per model, collapse as an x
    # OUTPUT:     axes
    # STOPS WHEN: every record drawn
    for ax, gm_id in zip(axes, gm_ids):
        for model, (color, marker, ls) in style.items():
            d = both[(both.gm_id == gm_id) & (both.model == model)].sort_values("sa_target_g")
            y = d["midr_pct"].where(~d["collapsed"], COLLAPSE_DRIFT_PCT).clip(upper=COLLAPSE_DRIFT_PCT)
            ax.plot(y, d["sa_target_g"], color=color, ls=ls, lw=1.8, marker=marker, ms=4,
                    label=model if model == "OpenSees" else f"ROM {model}")
            c = d[d["collapsed"]]
            if len(c):
                ax.plot(COLLAPSE_DRIFT_PCT, c["sa_target_g"].min(), "x", color=color, ms=12, mew=2.5)
        ax.set_title(f"{gm_id}: {ref[ref.gm_id == gm_id].record.iloc[0].split('.')[0]}",
                     loc="left", fontsize=10)
        ax.set_xlabel("MIDR (%)  [x = first collapse]")
        ax.set_xlim(0, COLLAPSE_DRIFT_PCT + 0.5)
        ax.grid(True, color="#e3e2dc", lw=0.6)
    # INPUT:      first panel of every row
    # OPERATION:  label the Sa axis of one row
    # OUTPUT:     y labels
    # STOPS WHEN: every row labelled
    for ax in axes[::n_cols]:
        ax.set_ylabel("Sa(T1 = 1.84 s) (g)")  # main update: one row's label
    axes[0].legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT / "midr_vs_sa.png", dpi=140)
    plt.close(fig)

    # Figure 2: storey IDR ratio ROM/OpenSees vs Sa.
    fig, axes = plt.subplots(1, 5, figsize=(20, 4.6), sharey=True)
    # INPUT:      ok - non-collapsed merged runs
    # OPERATION:  one panel per storey, ratio vs Sa for each mode (all records)
    # OUTPUT:     axes
    # STOPS WHEN: storey 5 drawn
    for s, ax in enumerate(axes, start=1):
        ax.axhspan(0.85, 1.15, color="#f0efec", zorder=0)
        ax.axhline(1.0, color="#8a897f", lw=0.8)
        for mode in labels:
            color, marker, _ = style[mode]
            d = ok[ok["mode"] == mode]
            ax.scatter(d["sa_target_g"], d[f"ratio_idr_storey_{s}_pct"], color=color,
                       marker=marker, s=22, alpha=0.8, label=f"ROM {mode}")
        ax.set_title(f"Storey {s}", loc="left")
        ax.set_xlabel("Sa(T1) (g)")
        ax.grid(True, color="#e3e2dc", lw=0.6)
    axes[0].set_ylabel("Peak IDR, ROM / OpenSees (-)   [shaded: ±15 %]")
    axes[0].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(OUT / "idr_ratio_vs_sa.png", dpi=140)
    plt.close(fig)

    pd.set_option("display.width", 220)
    print("\nmean |ROM/OpenSees - 1| (%), non-collapsed runs:\n", table.round(1))
    print("\nmedian ratio ROM/OpenSees (bias):\n", bias.round(2))
    print("\nfirst collapse Sa (g):\n", collapse)
    print("\nROM collapse causes:\n", runs[runs.collapsed].groupby(["mode", "gm_id"])
          [["sa_target_g", "status", "midr_storey"]].first())
    print(f"\nSaved to {OUT}")


if __name__ == "__main__":
    main()
