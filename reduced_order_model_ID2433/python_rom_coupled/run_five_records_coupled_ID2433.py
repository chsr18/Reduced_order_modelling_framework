"""Run the coupled-storey test ROM on the five project records and summarise the errors.

For each record (scale 1) and each coupling mode (none, resrom, additive) the
ROM is run with rom_id2433_coupled.py, its results folder and comparison/ are
written under results/python/<record>_scale_1/rom_<set>_coupled_<mode>/, and
the storey drifts are compared with the OpenSees reference.

Writes results/python/coupled_test_summary/<set>/:
  storey_errors.csv        record x mode x storey: peak error %, RMS mm, correlation
  mode_summary.csv         mean |peak error| % and mean correlation per mode and storey
  peak_error_by_storey.png mean |peak error| per storey, one line per mode

    python run_five_records_coupled_ID2433.py [--set storey_targeted_patterns] [--modes none,resrom]
        [--no-compare]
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

RECORDS = ("elCentro.at2", "RSN900_LANDERS_YER270.AT2", "RSN900_LANDERS_YER360.AT2",
           "RSN953_NORTHR_MUL009.AT2", "RSN953_NORTHR_MUL279.AT2")
SUMMARY_DIR = rom.RESULTS / "coupled_test_summary"
MODE_COLORS = {"none": "#2a78d6", "resrom": "#eb6834", "additive": "#1baf7a"}
MODE_MARKERS = {"none": "o", "resrom": "s", "additive": "^"}


def run_one(job):
    """One ROM run, its results folder and its drift errors against OpenSees.

    PURPOSE:     Worker for the record x mode grid.
    INPUTS:      job - (record file name, coupling mode, backbone set, compare flag).
    PROCESS:     load_backbone -> build_coupling -> simulate -> write_run
                 (-> compare_with_reference); ROM drifts interpolated at the
                 reference times; per storey: peak error (%) = 100 (max|ROM| /
                 max|ref| - 1), RMS difference (mm), correlation.
    OUTPUTS:     list of 5 dict rows (one per storey).
    ASSUMPTIONS: The reference exists in results/simulink/<tag>/reference_opensees.
    """
    record, mode, backbone_set, compare = job
    gm = rom.read_ground_motion(record, 1.0)
    backbone = rom.load_backbone(backbone_set)
    result = rom.simulate(backbone, gm, coupling=rom.build_coupling(mode, backbone))
    folder = rom.write_run(rom.run_folder_name(gm, backbone_set, mode), result, gm, backbone_set)
    if compare:
        rom.compare_with_reference(folder, gm, f"{backbone_set} coupled {mode}")
    ref = pd.read_csv(rom.SIMULINK_RESULTS / gm.run_tag / "reference_opensees"
                      / "interstorey_displacement_from_gravity.csv")
    t = ref["time_s"].to_numpy()
    keep = t <= result["time_s"][-1]
    rows = []
    # INPUT:      reference and ROM drift of storey s (mm)
    # OPERATION:  peak, RMS and correlation comparison of one storey
    # OUTPUT:     rows[s]
    # STOPS WHEN: s = 4 (storey 5)
    for s in range(rom.NUMBER_OF_STOREYS):
        r = ref[f"storey_{s + 1}_drift_mm"].to_numpy()[keep]
        m = np.interp(t[keep], result["time_s"], result["interstory_displacement"][:, s])
        rows.append({"record": gm.record_name, "mode": mode, "storey": s + 1,
                     "status": result["status"],
                     "peak_rom_mm": float(np.abs(m).max()), "peak_ref_mm": float(np.abs(r).max()),
                     "peak_err_pct": 100 * (np.abs(m).max() / np.abs(r).max() - 1),
                     "rms_mm": float(np.sqrt(np.mean((m - r) ** 2))),
                     "corr": float(np.corrcoef(m, r)[0, 1])})  # main update: one storey
    return rows


def main():
    """Run the grid, then write the summary tables and figure.

    PURPOSE:     One command for the coupled-storey test.
    INPUTS:      --set (backbone set, default storey_targeted_patterns),
                 --modes (comma list, default all COUPLING_MODES),
                 --no-compare (skip the per-run comparison/ folders).
    PROCESS:     ProcessPoolExecutor over RECORDS x COUPLING_MODES; concatenate
                 rows; mean |peak error| and mean correlation per mode and storey.
    OUTPUTS:     Files listed in the module docstring; prints the tables.
    ASSUMPTIONS: frame_condensed_K.csv exists (condense_frame_stiffness_ID2433.py).
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--set", default="storey_targeted_patterns", dest="backbone_set")
    parser.add_argument("--modes", default=",".join(rom.COUPLING_MODES))
    parser.add_argument("--no-compare", action="store_true")
    args = parser.parse_args()
    modes = [m for m in args.modes.split(",") if m]
    out_dir = SUMMARY_DIR / args.backbone_set
    jobs = [(r, m, args.backbone_set, not args.no_compare)
            for r in RECORDS for m in modes]
    with ProcessPoolExecutor(max_workers=6) as pool:
        rows = [row for part in pool.map(run_one, jobs) for row in part]
    df = pd.DataFrame(rows)
    out_dir.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_dir / "storey_errors.csv", index=False)

    df["abs_err"] = df["peak_err_pct"].abs()
    by_storey = df.pivot_table(index="storey", columns="mode", values="abs_err")
    corr = df.pivot_table(index="storey", columns="mode", values="corr")
    overall = df.groupby("mode")[["abs_err", "rms_mm", "corr"]].mean()
    summary = pd.concat({"mean_abs_peak_err_pct": by_storey, "mean_corr": corr}, axis=1)
    summary.to_csv(out_dir / "mode_summary.csv")

    fig, ax = plt.subplots(figsize=(8, 5))
    # INPUT:      by_storey - mean |peak error| per storey and mode
    # OPERATION:  one line per coupling mode
    # OUTPUT:     lines on ax
    # STOPS WHEN: every mode is drawn
    for mode in modes:
        ax.plot(by_storey.index, by_storey[mode], color=MODE_COLORS[mode], lw=2,
                marker=MODE_MARKERS[mode], ms=8,
                label=f"{mode} (all storeys {overall.loc[mode, 'abs_err']:.1f} %)")
    ax.set_xticks(by_storey.index)
    ax.set_xlabel("Storey")
    ax.set_ylabel("Mean |peak drift error| vs OpenSees (%)")
    ax.set_title(f"Coupled-storey ROM test, 5 records, set {args.backbone_set}", loc="left")
    ax.grid(True, color="#e3e2dc", lw=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out_dir / "peak_error_by_storey.png", dpi=150)
    plt.close(fig)

    pd.set_option("display.width", 200)
    print(df.pivot_table(index=["record", "storey"], columns="mode", values="peak_err_pct")
          [modes].round(1))
    print("\nmean |peak error| % by storey:\n", by_storey[modes].round(1))
    print("\nmean correlation by storey:\n", corr[modes].round(3))
    print("\noverall:\n", overall.round(3))
    print("\nstatus:", df.groupby("mode")["status"].unique().to_dict())
    print(f"\nSaved to {out_dir}")


if __name__ == "__main__":
    main()
