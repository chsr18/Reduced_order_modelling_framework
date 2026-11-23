"""Compare the ROM IDA of two backbone sets with the intermediate-fidelity IDA.

  ROM, input_data           Storeys 1-3 from the height-pattern pushover,
                            Storeys 4-5 from their own targeted patterns
                            (results_ida_rom/)
  ROM, storey-targeted      every storey from its own targeted pattern
                            (results_ida_rom_storey_targeted_patterns/)
  Reference                 OpenSees frame (intermidiate_fidelity_ID2433_lumped_plasticity/ida_results/)

    python compare_rom_backbone_sets_ida.py

Writes, in results_ida_comparison/:
  midr_vs_sa.png            MIDR against Sa(T1), one panel per record, all three
  roof_drift_vs_sa.png      the same for the peak roof drift ratio
  drift_profiles.png        peak storey drift profiles at two levels per record
  comparison_metrics.csv    per record and ROM: stop level, errors against the
                            reference, agreement of the most-drifted storey
Units: drift ratios in %, Sa in g.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE / "results_ida_comparison"
REFERENCE_FILE = HERE.parent / "intermidiate_fidelity_ID2433_lumped_plasticity" / "ida_results" / "ida_summary.csv"
# ROM IDAs in plotting order: (label, summary CSV, colour, marker).
MODELS = [
    ("ROM, input_data (S1-3 height, S4-5 targeted)",
     HERE / "results_ida_rom" / "ida_summary.csv", "#2a78d6", "o"),
    ("ROM, storey-targeted (all storeys)",
     HERE / "results_ida_rom_storey_targeted_patterns" / "ida_summary.csv", "#eb6834", "s"),
]
REFERENCE_STYLE = dict(color="#52514e", linestyle="--", linewidth=1.3, marker=".", markersize=7)
# Record label (file stem; load() relabels every table this way, since the
# Simulink IDA results still say GM-A1..GM-B2) -> panel title.
RECORDS = {"RSN953_NORTHR_MUL009": "RSN953 Northridge MUL009",
           "RSN953_NORTHR_MUL279": "RSN953 Northridge MUL279",
           "RSN900_LANDERS_YER270": "RSN900 Landers YER270",
           "RSN900_LANDERS_YER360": "RSN900 Landers YER360"}
STOREYS = (1, 2, 3, 4, 5)
# INPUT:      STOREYS
# OPERATION:  name one storey's drift-ratio column
# OUTPUT:     IDR_COLUMNS - 5 column names
# STOPS WHEN: all five storeys are named
IDR_COLUMNS = [f"idr_storey_{s}_pct" for s in STOREYS]  # main update: column names


def load():
    """Read the reference and both ROM summaries with a common 'done' flag.

    PURPOSE:     Put the three IDAs in one comparable form.
    INPUTS:      none (REFERENCE_FILE and MODELS).
    PROCESS:     done = the run covered the whole record: status 'completed'
                 for the ROM (a backbone-end run is censored), status
                 'completed' for the reference (non-converged = collapse, its
                 drifts are not meaningful).
                 gm_id is rewritten as the record's file stem (from the 'record'
                 column), so the Simulink tables (GM-A1..GM-B2) and the reference
                 (file stems since 2026-11-14) pair up.
    OUTPUTS:     (reference DataFrame, list of ROM DataFrames in MODELS order),
                 each with a boolean column 'done'.
    ASSUMPTIONS: The CSVs were written by ida_rom_id2433.m and
                 ida_intermediate_fidelity_id2433.py.
    """
    reference = pd.read_csv(REFERENCE_FILE)
    reference["done"] = reference["status"] == "completed"
    reference["gm_id"] = reference["record"].str.replace(r"\.at2$", "", case=False, regex=True)
    roms = []
    # INPUT:      MODELS - ROM summary files
    # OPERATION:  read one summary, relabel it by file stem, flag completed runs
    # OUTPUT:     roms - DataFrames in MODELS order
    # STOPS WHEN: both ROM summaries are read
    for _, path, _, _ in MODELS:
        table = pd.read_csv(path)
        table["done"] = table["status"] == "completed"
        table["gm_id"] = table["record"].str.replace(r"\.at2$", "", case=False, regex=True)
        roms.append(table)  # main update: one ROM IDA
    return reference, roms


def stop_label(runs):
    """Where a ROM IDA stopped, e.g. '0.90 g (S1- end)', or 'no stop'.

    PURPOSE:     Short text for legends and the metrics table.
    INPUTS:      runs - one record's ROM rows (DataFrame).
    PROCESS:     First run that is not done: its Sa, storey and direction.
    OUTPUTS:     (sa_g or NaN, str label).
    ASSUMPTIONS: The IDA stops at its first failed level.
    """
    stopped = runs[~runs["done"]].sort_values("sa_target_g")
    if stopped.empty:
        return np.nan, "no stop"
    row = stopped.iloc[0]
    if row["status"] == "backbone_end" and not np.isnan(row["failure_storey"]):
        sign = "+" if row["failure_side"] == "positive" else "-"
        return row["sa_target_g"], f"{row['sa_target_g']:.2f} g (S{int(row['failure_storey'])}{sign} end)"
    return row["sa_target_g"], f"{row['sa_target_g']:.2f} g ({row['status']})"


def draw_rom(ax, runs, column, color, marker, label):
    """One ROM IDA curve with its stopping run marked.

    PURPOSE:     Plot a drift column (x) against Sa (y) for one record.
    INPUTS:      ax - axes; runs - one record's ROM rows; column - x column;
                 color, marker - series style; label - legend text.
    PROCESS:     Completed runs as a solid line; a dotted link to the stopping
                 run, which is marked with an 'x' in the series colour (its x
                 value is the drift at termination, a censored value).
    OUTPUTS:     none (draws on ax).
    ASSUMPTIONS: none.
    """
    runs = runs.sort_values("sa_target_g")
    done = runs[runs["done"]]
    ax.plot(done[column], done["sa_target_g"], color=color, marker=marker, markersize=4,
            linewidth=1.6, label=label)
    stopped = runs[~runs["done"]]
    if not stopped.empty and not done.empty:
        first = stopped.iloc[0]
        ax.plot([done[column].iloc[-1], first[column]],
                [done["sa_target_g"].iloc[-1], first["sa_target_g"]],
                ":", color=color, linewidth=1.2)
        ax.plot(first[column], first["sa_target_g"], "x", color=color, markersize=10,
                markeredgewidth=2)


def plot_vs_sa(reference, roms, column, xlabel, file_name):
    """Reference and both ROM IDA curves, one panel per record.

    PURPOSE:     Visual comparison of the two backbone sets.
    INPUTS:      reference, roms - from load(); column - 'midr_pct' or
                 'roof_drift_pct'; xlabel - axis label; file_name - PNG name.
    PROCESS:     2 x 2 panels. Reference: converged runs (dashed grey) and a
                 dotted horizontal line at its collapse Sa. Each ROM: draw_rom.
                 Panel note: each model's stop level.
    OUTPUTS:     writes OUT_DIR/file_name; returns nothing.
    ASSUMPTIONS: none.
    """
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), sharex=True, sharey=True)
    x_max = 1.05 * max(reference.loc[reference["done"], column].max(),
                       *(rom[column].max() for rom in roms))
    # INPUT:      RECORDS and the panels
    # OPERATION:  draw one record's panel
    # OUTPUT:     four panels
    # STOPS WHEN: all four records are drawn
    for ax, (gm_id, name) in zip(axes.flat, RECORDS.items()):
        ref = reference[reference["gm_id"] == gm_id].sort_values("sa_target_g")
        ref_done = ref[ref["done"]]
        ax.plot(ref_done[column], ref_done["sa_target_g"], label="Reference (OpenSees)",
                **REFERENCE_STYLE)
        notes = []
        # INPUT:      MODELS, roms
        # OPERATION:  draw one ROM's curve for this record
        # OUTPUT:     curve and stop note
        # STOPS WHEN: both ROMs are drawn
        for (label, _, color, marker), rom in zip(MODELS, roms):
            runs = rom[rom["gm_id"] == gm_id]
            draw_rom(ax, runs, column, color, marker, label)  # main update: one ROM curve
            notes.append(f"{label.split(' (')[0]}: stops at {stop_label(runs)[1]}")
        collapse = ref.loc[~ref["done"], "sa_target_g"].min()
        if not np.isnan(collapse):
            ax.plot([ref_done[column].iloc[-1], x_max], [collapse, collapse], ":",
                    color="#52514e", linewidth=1.2)
            notes.append(f"reference collapses at {collapse:.2f} g")
        ax.text(0.03, 0.97, "\n".join(notes), transform=ax.transAxes, va="top", fontsize=8,
                color="#52514e")
        ax.set_title(name, fontsize=10)
        ax.set_xlim(0, x_max)
        ax.set_ylim(0, 1.7)
        ax.grid(True, color="#e1e0d9", linewidth=0.6)
    handles, labels = axes.flat[0].get_legend_handles_labels()
    handles.append(plt.Line2D([], [], color="#52514e", marker="x", linestyle="none", markersize=9))
    labels.append("x = ROM run stopped at a backbone end")
    fig.suptitle("ROM IDA: input_data backbones vs storey-targeted backbones vs reference",
                 fontsize=12, y=0.99)
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.955), ncol=2,
               frameon=False, fontsize=9)
    fig.supxlabel(xlabel)
    fig.supylabel("Sa(T1 = 1.84 s, 5%) (g)")
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    fig.savefig(OUT_DIR / file_name, dpi=170)
    plt.close(fig)


def metrics(reference, roms):
    """Error of each ROM against the reference, per record and overall.

    PURPOSE:     Put numbers on the visual comparison.
    INPUTS:      reference, roms - from load().
    PROCESS:     Two scopes per record and ROM:
                   'common' - Sa levels completed by the reference AND both
                              ROMs (the same levels for both ROMs);
                   'own'    - levels completed by the reference and this ROM.
                 Over the scope's levels:
                   MIDR error = mean |ROM - ref| / ref (%), bias = mean of the
                   signed relative error (%); the same for roof drift;
                   profile RMS = mean over levels of the RMS over the five
                   storeys of (ROM - ref) storey drift, percentage points;
                   same storey = share of levels whose most-drifted storey
                   matches the reference's.
                 Plus each ROM's stop level and the reference collapse level.
    OUTPUTS:     DataFrame, one row per record, ROM and scope (plus 'all'
                 rows pooling the four records).
    ASSUMPTIONS: Only completed runs enter the errors.
    """
    rows = []
    # INPUT:      RECORDS plus the pooled 'all'
    # OPERATION:  compare both ROMs with the reference for one record set
    # OUTPUT:     rows
    # STOPS WHEN: the four records and 'all' are done
    for gm_id in [*RECORDS, "all"]:
        ids = list(RECORDS) if gm_id == "all" else [gm_id]
        ref = reference[reference["gm_id"].isin(ids) & reference["done"]]
        keys = ["gm_id", "sa_target_g"]
        common = ref[keys]
        # INPUT:      roms
        # OPERATION:  keep the levels this ROM completed
        # OUTPUT:     common - levels completed by all three
        # STOPS WHEN: both ROMs are applied
        for rom in roms:
            common = common.merge(rom.loc[rom["done"], keys], on=keys)  # main update
        # INPUT:      MODELS, roms
        # OPERATION:  error rows of one ROM (two scopes)
        # OUTPUT:     rows
        # STOPS WHEN: both ROMs are done
        for (label, _, _, _), rom in zip(MODELS, roms):
            rom_done = rom[rom["gm_id"].isin(ids) & rom["done"]]
            # INPUT:      scope name and its level set
            # OPERATION:  compute the error measures over these levels
            # OUTPUT:     one row
            # STOPS WHEN: both scopes are done
            for scope, levels in (("common", common), ("own", rom_done[keys])):
                pair = ref.merge(levels, on=keys).merge(rom_done, on=keys, suffixes=("_ref", "_rom"))
                if pair.empty:
                    continue
                midr = (pair["midr_pct_rom"] - pair["midr_pct_ref"]) / pair["midr_pct_ref"]
                roof = (pair["roof_drift_pct_rom"] - pair["roof_drift_pct_ref"]) / pair["roof_drift_pct_ref"]
                diff = np.array([pair[f"{c}_rom"] - pair[f"{c}_ref"] for c in IDR_COLUMNS])
                row = {"record": gm_id, "model": label, "scope": scope, "levels": len(pair),
                       "max_sa_g": pair["sa_target_g"].max(),
                       "midr_mean_abs_error_pct": round(100 * midr.abs().mean(), 1),
                       "midr_bias_pct": round(100 * midr.mean(), 1),
                       "roof_mean_abs_error_pct": round(100 * roof.abs().mean(), 1),
                       "roof_bias_pct": round(100 * roof.mean(), 1),
                       "storey_profile_rms_pp": round(float(np.sqrt((diff ** 2).mean(axis=0)).mean()), 2),
                       "same_max_storey_pct": round(100 * (pair["midr_storey_rom"]
                                                           == pair["midr_storey_ref"]).mean())}
                if gm_id != "all":
                    row["rom_stop"] = stop_label(rom[rom["gm_id"] == gm_id])[1]
                    row["reference_collapse_g"] = reference.loc[
                        (reference["gm_id"] == gm_id) & ~reference["done"], "sa_target_g"].min()
                rows.append(row)  # main update: one comparison row
    return pd.DataFrame(rows)


def plot_profiles(reference, roms):
    """Peak storey drift profiles at two levels per record.

    PURPOSE:     Show where each model puts its drift over the height.
    INPUTS:      reference, roms - from load().
    PROCESS:     Row 1: the last level the input_data ROM completed (where it
                 concentrated in storey 3). Row 2: the highest level completed
                 by both the reference and the storey-targeted ROM. Each panel:
                 storey on y, peak drift ratio on x, for every model that
                 completed that level.
    OUTPUTS:     writes OUT_DIR/drift_profiles.png; returns nothing.
    ASSUMPTIONS: none.
    """
    fig, axes = plt.subplots(2, 4, figsize=(13, 7), sharey=True)
    old, new = roms
    # INPUT:      RECORDS, one column of panels each
    # OPERATION:  pick one record's two levels and draw its two panels
    # OUTPUT:     eight panels
    # STOPS WHEN: all four records are drawn
    for col, gm_id in enumerate(RECORDS):
        ref = reference[(reference["gm_id"] == gm_id) & reference["done"]]
        old_done = old[(old["gm_id"] == gm_id) & old["done"]]
        new_done = new[(new["gm_id"] == gm_id) & new["done"]]
        levels = [old_done["sa_target_g"].max(),
                  min(new_done["sa_target_g"].max(), ref["sa_target_g"].max())]
        # INPUT:      the two chosen levels
        # OPERATION:  draw one panel
        # OUTPUT:     profiles of the models that completed that level
        # STOPS WHEN: both levels are drawn
        for row, sa in enumerate(levels):
            ax = axes[row, col]
            sources = [("Reference (OpenSees)", ref, REFERENCE_STYLE)]
            sources += [(label, rom[(rom["gm_id"] == gm_id) & rom["done"]],
                         dict(color=color, marker=marker, linewidth=1.6, markersize=5))
                        for (label, _, color, marker), rom in zip(MODELS, roms)]
            # INPUT:      sources - label, completed runs, style
            # OPERATION:  draw one model's profile if it completed this level
            # OUTPUT:     up to three lines
            # STOPS WHEN: every model is checked
            for label, runs, style in sources:
                match = runs[np.isclose(runs["sa_target_g"], sa)]
                if not match.empty:
                    ax.plot(match.iloc[0][IDR_COLUMNS].to_numpy(dtype=float), STOREYS,
                            label=label, **style)  # main update: one profile
            ax.set_title(f"{RECORDS[gm_id]}, Sa = {sa:.2f} g", fontsize=9)
            ax.set_yticks(STOREYS)
            ax.grid(True, color="#e1e0d9", linewidth=0.6)
            ax.tick_params(labelsize=8)
            if row == 1:
                ax.set_xlabel("peak storey drift (%)", fontsize=8)
        axes[0, col].set_xlim(left=0)
        axes[1, col].set_xlim(left=0)
    axes[0, 0].set_ylabel("storey (last level of the input_data ROM)", fontsize=8)
    axes[1, 0].set_ylabel("storey (highest common level)", fontsize=8)
    handles, labels = axes[0, 0].get_legend_handles_labels()  # top row has all three
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, fontsize=9)
    fig.suptitle("Peak storey drift profiles", fontsize=12)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(OUT_DIR / "drift_profiles.png", dpi=170)
    plt.close(fig)


def main():
    """Make the comparison figures and the metrics table.

    PURPOSE:     One command for the backbone-set comparison.
    INPUTS:      none.
    PROCESS:     load; MIDR and roof-drift figures; profile figure; metrics
                 table written as CSV and printed.
    OUTPUTS:     files in OUT_DIR; returns nothing.
    ASSUMPTIONS: Both ROM IDAs and the reference IDA have finished.
    """
    OUT_DIR.mkdir(exist_ok=True)
    reference, roms = load()
    plot_vs_sa(reference, roms, "midr_pct", "MIDR, maximum interstorey drift ratio (%)",
               "midr_vs_sa.png")
    plot_vs_sa(reference, roms, "roof_drift_pct", "Peak roof drift ratio (%)",
               "roof_drift_vs_sa.png")
    plot_profiles(reference, roms)
    table = metrics(reference, roms)
    table.to_csv(OUT_DIR / "comparison_metrics.csv", index=False)
    pd.set_option("display.width", 220)
    print(table.to_string(index=False))
    print(f"Results: {OUT_DIR}")


if __name__ == "__main__":
    main()
