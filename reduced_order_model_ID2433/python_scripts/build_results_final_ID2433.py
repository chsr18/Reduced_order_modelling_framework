"""Collect the final ROM plots for every PEER record into results_final/.

    python build_results_final_ID2433.py

Reads, for each solver (python, simulink), every record run at scale 1 (any
results/<solver>/<record>_scale_1/ folder; El Centro left out on purpose)
and each of the two current backbone sets (hybrid = input_data, and
storey_targeted_patterns), whichever of them exist:
  results/<solver>/<record>_scale_1/rom_<set>/comparison/
      full_response_overlay.png, history_difference.png,
      peak_displacement_comparison.png   ROM against the OpenSees reference
      comparison_metrics.csv             ROM and reference peaks per storey
  written by compare_workspace_nltha_to_intermediate_ID2433.py (Simulink) and
  python_rom/validate_python_rom_ID2433.py (Python).

Writes results_final/ (rebuilt from scratch on every run):
  comparison/<solver>/<record>/<set>_<plot>.png    copies of the plots above
  drift_profiles/peak_drift_profiles_<solver>.png  peak drift ratio per storey,
      reference vs hybrid vs storey-targeted ROM, one panel per record that
      has at least one run of that solver (up to 6 panels per row)
A record or set without a run is skipped and counted, not regenerated.
Units: mm, %; drift ratio = peak |interstorey displacement| / storey height.
"""

import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = ROOT / "results_final"
SOLVERS = {"python": "Python ROM", "simulink": "Simulink ROM"}
# Short name used in output file names -> ROM run folder of that backbone set.
SETS = {"hybrid": "rom_hybrid", "storey_targeted": "rom_storey_targeted_patterns"}
EXCLUDED_TAGS = {"elCentro_scale_1"}   # El Centro is left out on purpose.


def find_records():
    """Every record run at scale 1 by either solver, with its panel title.

    PURPOSE:     Replace the fixed list of four records: any record with a ROM
                 run of either set appears in results_final/.
    INPUTS:      none (RESULTS, SOLVERS, SETS, EXCLUDED_TAGS).
    PROCESS:     folders results/<solver>/<tag> with tag ending '_scale_1' that
                 hold rom_<set>/comparison/comparison_metrics.csv for at least one
                 set; title = tag without '_scale_1', underscores as spaces.
    OUTPUTS:     dict tag -> title, sorted by tag.
    ASSUMPTIONS: none.
    """
    tags = set()
    # INPUT:      SOLVERS x SETS; OPERATION: collect the tags that have one
    #             solver's comparison of one set (set comprehension)
    # OUTPUT:     tags; STOPS WHEN: every solver and set is scanned
    for solver in SOLVERS:
        for run in SETS.values():
            tags |= {p.parents[2].name for p in (RESULTS / solver).glob(
                f"*_scale_1/{run}/comparison/comparison_metrics.csv")}  # main update
    return {t: t.removesuffix("_scale_1").replace("_", " ")
            for t in sorted(tags - EXCLUDED_TAGS)}


RECORDS = find_records()   # record run tag -> panel title
PLOTS = ("full_response_overlay.png", "history_difference.png",
         "peak_displacement_comparison.png")
STOREYS = (1, 2, 3, 4, 5)
STOREY_HEIGHTS_MM = {1: 4500.0, 2: 3900.0, 3: 3900.0, 4: 3900.0, 5: 3900.0}
# Same series styles as summarize_five_records_nltha_ID2433.py: line style and
# marker also differ, so identity never rests on colour alone.
HYBRID = dict(color="#2a78d6", linestyle="-", marker="o", linewidth=2, markersize=6)
TARGETED = dict(color="#1baf7a", linestyle="-.", marker="^", linewidth=2, markersize=7)
REFERENCE = dict(color="#52514e", linestyle="--", marker="D", linewidth=1.5, markersize=5)
INK, MUTED, GRID = "#0b0b0b", "#898781", "#e1e0d9"


def copy_comparison_plots():
    """Copy every ROM-vs-reference comparison plot into results_final/comparison.

    PURPOSE:     Gather the comparison figures of both solvers, both backbone
                 sets and the four records in one place.
    INPUTS:      none (uses RESULTS, SOLVERS, RECORDS, SETS, PLOTS).
    PROCESS:     For each solver, record and set, copy the three PNGs of
                 results/<solver>/<record>/rom_<set>/comparison/ to
                 results_final/comparison/<solver>/<record without _scale_1>/
                 as <set>_<plot name>.png. A record folder is made only when it
                 receives at least one plot.
    OUTPUTS:     list of str - one "missing: <solver>/<record>/<set>" line per
                 solver, record and set without plots (empty when complete).
    ASSUMPTIONS: The comparison runs already exist; a missing run is reported,
                 not regenerated.
    """
    missing = []
    # INPUT:      SOLVERS (2) x RECORDS x SETS (2) x PLOTS (3) PNG paths
    # OPERATION:  copy one comparison PNG to its results_final location
    # OUTPUT:     PNG files under OUT/comparison; missing - runs not found
    # STOPS WHEN: every solver/record/set/plot combination is visited
    for solver in SOLVERS:
        for tag in RECORDS:
            dest_dir = OUT / "comparison" / solver / tag.removesuffix("_scale_1")
            for short, run in SETS.items():
                found = 0
                for name in PLOTS:
                    src = RESULTS / solver / tag / run / "comparison" / name
                    if src.exists():
                        dest_dir.mkdir(parents=True, exist_ok=True)
                        shutil.copy2(src, dest_dir / f"{short}_{name}")  # main update: copied plot
                        found += 1
                if not found:
                    missing.append(f"missing: {solver}/{tag}/{short}")
    return missing


def drift_table(solver):
    """Peak drift ratio per storey of the reference and both ROM sets.

    PURPOSE:     Build the data for one solver's drift-profile figure.
    INPUTS:      solver - str, "python" or "simulink" (folder under results/).
    PROCESS:     For each record and set, read comparison/comparison_metrics.csv;
                 column simulink_peak_abs_mm is the ROM peak (both solvers use
                 this name) and intermediate_peak_abs_mm the OpenSees reference
                 peak, both in mm. Drift ratio = 100 x peak / storey height.
                 The reference is taken from the hybrid run's file.
    OUTPUTS:     pandas.DataFrame, one row per record and storey, columns
                 record, storey, reference_pct, hybrid_pct, storey_targeted_pct
                 (drift ratios in %, NaN where a run is missing). Records with
                 no run of this solver are left out.
    ASSUMPTIONS: Rows "Story 1".."Story 5" exist in every metrics file; both
                 sets were compared against the same reference run.
    """
    rows = []
    # INPUT:      RECORDS - record tags
    # OPERATION:  read both sets' metrics of one record, convert peaks to drift %
    # OUTPUT:     rows - 5 dicts per record (one per storey)
    # STOPS WHEN: every record is read
    for tag in RECORDS:
        metrics = {}
        # INPUT:      SETS - 2 backbone sets
        # OPERATION:  load one set's comparison_metrics.csv, indexed by response
        # OUTPUT:     metrics[short] - DataFrame, or None when the file is missing
        # STOPS WHEN: both sets are visited
        for short, run in SETS.items():
            path = RESULTS / solver / tag / run / "comparison" / "comparison_metrics.csv"
            metrics[short] = pd.read_csv(path).set_index("response") if path.exists() else None  # main update: metrics
        if all(m is None for m in metrics.values()):
            continue
        ref_source = metrics["hybrid"] if metrics["hybrid"] is not None else metrics["storey_targeted"]
        # INPUT:      STOREYS, STOREY_HEIGHTS_MM (mm), metrics
        # OPERATION:  drift ratio of reference and both ROM sets at one storey
        # OUTPUT:     one row appended to rows
        # STOPS WHEN: all five storeys are done
        for s in STOREYS:
            h = STOREY_HEIGHTS_MM[s]
            key = f"Story {s}"
            ref = np.nan if ref_source is None else ref_source.loc[key, "intermediate_peak_abs_mm"]
            hyb = np.nan if metrics["hybrid"] is None else metrics["hybrid"].loc[key, "simulink_peak_abs_mm"]
            tgt = (np.nan if metrics["storey_targeted"] is None
                   else metrics["storey_targeted"].loc[key, "simulink_peak_abs_mm"])
            rows.append({"record": tag, "storey": s, "reference_pct": 100 * ref / h,
                         "hybrid_pct": 100 * hyb / h, "storey_targeted_pct": 100 * tgt / h})  # main update: row
    return pd.DataFrame(rows)


def plot_drift_profiles(solver, table):
    """Draw the peak drift-ratio profiles of one solver, one panel per record.

    PURPOSE:     Show storey by storey how the hybrid and the storey-targeted
                 ROM compare with the OpenSees reference.
    INPUTS:      solver - str, "python" or "simulink";
                 table  - DataFrame from drift_table(solver).
    PROCESS:     x = peak interstorey drift ratio (%), y = storey; reference,
                 storey-targeted and hybrid series (a series with no data is not
                 drawn); shared axes; up to 6 panels per row; one legend below.
    OUTPUTS:     None; writes OUT/drift_profiles/peak_drift_profiles_<solver>.png
                 at 200 dpi (150 dpi above 12 panels).
    ASSUMPTIONS: table holds at least one record.
    """
    out_dir = OUT / "drift_profiles"
    out_dir.mkdir(parents=True, exist_ok=True)
    tags = [t for t in RECORDS if t in set(table.record)]
    n = len(tags)
    n_cols = min(n, 6) if n > 4 else n
    n_rows = -(-n // n_cols)
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(3.5 * n_cols, 4.4 * n_rows + 0.8),
                             sharey=True, sharex=True, squeeze=False)
    axes = axes.ravel()
    # INPUT:      unused panels; OPERATION: hide one
    # OUTPUT:     hidden axes; STOPS WHEN: every unused panel is hidden
    for ax in axes[n:]:
        ax.set_visible(False)  # main update: unused panel hidden
    xmax = np.nanmax(table[["reference_pct", "hybrid_pct", "storey_targeted_pct"]].to_numpy()) * 1.12
    series = (("reference_pct", "Reference (OpenSees frame)", REFERENCE),
              ("storey_targeted_pct", "ROM, storey-targeted set", TARGETED),
              ("hybrid_pct", "ROM, hybrid set", HYBRID))
    # INPUT:      axes, record tags, table
    # OPERATION:  draw one record's drift profiles and style its axes
    # OUTPUT:     finished panels
    # STOPS WHEN: every record is drawn
    for ax, tag in zip(axes, tags):
        g = table[table.record == tag].sort_values("storey")
        # INPUT:      series - (column, label, style); OPERATION: draw one series if it has data
        # OUTPUT:     lines on ax; STOPS WHEN: all three series are visited
        for col, label, style in series:
            if g[col].notna().any():
                ax.plot(g[col], g.storey, label=label, **style)  # main update: one series
        ax.set_title(RECORDS[tag], color=INK, fontsize=9 if n > 4 else 10)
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
    # INPUT:      first panel of every row; OPERATION: label its y axis
    # OUTPUT:     y labels; STOPS WHEN: every row is labelled
    for ax in axes[::n_cols]:
        ax.set_ylabel("Storey", color=INK)  # main update: one row's label
    # INPUT:      every drawn panel; OPERATION: collect its legend entries (dict keeps
    #             the first handle of each label)
    # OUTPUT:     entries - label -> handle; STOPS WHEN: every panel is read
    entries = {}
    for ax in axes[:n]:
        for h, lab in zip(*ax.get_legend_handles_labels()):
            entries.setdefault(lab, h)  # main update: one legend entry
    legend_band = 0.6 / (4.4 * n_rows + 0.8)            # legend + x label height, figure units
    fig.legend(list(entries.values()), list(entries), loc="lower center",
               bbox_to_anchor=(0.5, 0.0), ncol=len(entries), frameon=False, fontsize=9)
    fig.supxlabel("Peak interstorey drift ratio (%)", color=INK, fontsize=10, y=legend_band * 0.9)
    fig.suptitle(f"ID2433 NLTHA, {n} records at scale 1: {SOLVERS[solver]} against the reference",
                 color=INK, fontsize=12)
    fig.tight_layout(rect=(0, legend_band * 1.6, 1, 1 - 0.7 / (4.4 * n_rows + 0.8)))
    fig.savefig(out_dir / f"peak_drift_profiles_{solver}.png", dpi=200 if n <= 12 else 150,
                facecolor="white")
    plt.close(fig)


def main():
    """Rebuild results_final/ from the current ROM runs.

    PURPOSE:     Entry point.
    INPUTS:      none.
    PROCESS:     Delete results_final/, copy the comparison plots, then draw
                 one drift-profile figure per solver.
    OUTPUTS:     None; files in OUT; prints a count and any missing plots.
    ASSUMPTIONS: results_final/ holds only files this script writes, so it is
                 safe to delete and rebuild.
    """
    if OUT.exists():
        shutil.rmtree(OUT)
    missing = copy_comparison_plots()
    # INPUT:      SOLVERS - "python", "simulink"
    # OPERATION:  build one solver's drift table and figure
    # OUTPUT:     OUT/drift_profiles/peak_drift_profiles_<solver>.png
    # STOPS WHEN: both solvers are done
    for solver in SOLVERS:
        table = drift_table(solver)
        if len(table):
            plot_drift_profiles(solver, table)  # main update: figure written
    n_png = len(list(OUT.rglob("*.png")))
    print(f"Wrote {n_png} plots for {len(RECORDS)} records to {OUT}")
    print(f"{len(missing)} solver/record/set combinations have no run (not regenerated)."
          if missing else "No plots missing.")


if __name__ == "__main__":
    main()
