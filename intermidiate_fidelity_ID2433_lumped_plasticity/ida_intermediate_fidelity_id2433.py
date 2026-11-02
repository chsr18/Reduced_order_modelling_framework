"""Incremental dynamic analysis (IDA) of the intermediate-fidelity ID2433 model.

Steps, for every record:
  i)   scale the entire record so that its 5%-damped Sa(T1 = 1.84 s) equals a
       target level:  scale factor = Sa_target / Sa_unscaled
  ii)  run NLTHA with run_nltha (nltha_intermediate_fidelity_id2433.py, which
       builds the model with model_builder.py)
  iii) peak interstorey drift ratio of each storey, and MIDR = the largest
  iv)  peak roof drift ratio = peak roof displacement / building height
Levels increase until the record collapses: the analysis no longer converges,
or MIDR reaches COLLAPSE_DRIFT.

    python ida_intermediate_fidelity_id2433.py

Writes, in ida_results/:
  ida_summary.csv        one row per run (Sa, scale factor, peaks, collapse)
  midr_vs_sa.png         IDA curves, MIDR against Sa(T1)
  roof_drift_vs_sa.png   peak roof drift ratio against Sa(T1)
  <GM id>/Sa_<x>g/       run_summary.json of each run, plus the NLTHA
                         histories when KEEP_HISTORIES is True
Units: kN, mm, s; Sa in g.
"""

import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from nltha_intermediate_fidelity_id2433 import run_nltha


FOLDER = Path(__file__).resolve().parent
GM_DIR = FOLDER / "ground_motions"
OUT_DIR = FOLDER / "ida_results"

# Unscaled Sa(T1 = 1.84 s, 5% damping) in g, from
# calibration_ROM_IDA/results_response_spectrum/Sa_summary_zeta0.05.csv
RECORDS = {
    "GM-A1": ("RSN953_NORTHR_MUL009.AT2", 0.310969),
    "GM-A2": ("RSN953_NORTHR_MUL279.AT2", 0.344500),
    "GM-B1": ("RSN900_LANDERS_YER270.AT2", 0.231267),
    "GM-B2": ("RSN900_LANDERS_YER360.AT2", 0.119716),
}

# Target Sa(T1) levels in g: 0.05, 0.10, ..., 2.00 (constant 0.05 g step).
# INPUT:      k - level number, 1 to 40
# OPERATION:  multiply k by the 0.05 g step
# OUTPUT:     SA_TARGETS_G - 40 target Sa values in g, increasing
# STOPS WHEN: k reaches 40
SA_TARGETS_G = [round(0.05 * k, 2) for k in range(1, 41)]  # main update: one level

COLLAPSE_DRIFT = 0.10   # MIDR that counts as collapse.
KEEP_HISTORIES = True   # False: keep only run_summary.json of each run.
TOP_NODE = 206043       # Rightmost column line, the line the ROM backbones came from.
STOREY_HEIGHTS_MM = [4500, 3900, 3900, 3900, 3900]   # Storey 1 to 5.
ROOF_HEIGHT_MM = sum(STOREY_HEIGHTS_MM)              # 20100 mm, base to roof.
# INPUT:      i - storey number, 1 to 5
# OPERATION:  build that storey's column name in the NLTHA drift CSV
# OUTPUT:     DRIFT_COLUMNS - 5 column names
# STOPS WHEN: i reaches 5
DRIFT_COLUMNS = [f"storey_{i}_drift_mm" for i in range(1, 6)]  # main update: one name


def read_peaks(output):
    """Peak storey drifts and peak roof displacement of one run, from gravity.

    PURPOSE:     Read one run's NLTHA histories and return its peak responses.
    INPUTS:      output - Path of the run folder written by run_nltha, holding
                 interstorey_drift_vs_time.csv (time_s, storey_1..5_drift_mm, mm)
                 and top_node_displacement_vs_time.csv
                 (top_node_disp_from_gravity_mm, mm).
    PROCESS:     1) load both CSVs; 2) subtract the first row (gravity state at
                 t = 0) from the drifts -- the roof column is already relative
                 to gravity; 3) take the largest absolute value of each column.
    OUTPUTS:     peaks_mm     - list of 5 floats, peak |storey drift| in mm;
                 roof_peak_mm - float, peak |roof displacement| in mm;
                 end_time_s   - float, last analysed time in s (shorter than the
                 record when the run stopped early).
    ASSUMPTIONS: Both files have at least one row. Sign is ignored (peak of
                 either direction).
    """
    drift = pd.read_csv(output / "interstorey_drift_vs_time.csv")
    roof = pd.read_csv(output / "top_node_displacement_vs_time.csv")
    # INPUT:      drift[DRIFT_COLUMNS] - storey drifts in mm, shape (n_steps, 5)
    # OPERATION:  per storey, subtract the t = 0 drift and take max |value|
    #             (vectorised over all time steps)
    # OUTPUT:     peaks - Series of 5 peak drifts in mm
    # STOPS WHEN: every time step of every storey has been read
    from_gravity = drift[DRIFT_COLUMNS] - drift[DRIFT_COLUMNS].iloc[0]
    peaks = from_gravity.abs().max()  # main update: peak drift per storey
    # INPUT:      roof displacement from gravity in mm, shape (n_steps,)
    # OPERATION:  max |value| over all time steps (vectorised)
    # OUTPUT:     roof_peak_mm - one float in mm
    # STOPS WHEN: every time step has been read
    roof_peak_mm = roof["top_node_disp_from_gravity_mm"].abs().max()  # main update
    return list(peaks), float(roof_peak_mm), float(drift["time_s"].iloc[-1])


def run_one_level(gm_id, record_file, sa_unscaled_g, sa_target_g):
    """Run the frame model under one record scaled to one Sa(T1) target.

    PURPOSE:     Do one IDA point: scale the record, run NLTHA, report the peaks.
    INPUTS:      gm_id         - str, record label such as "GM-A1";
                 record_file   - str, AT2 file name inside GM_DIR (acceleration in g);
                 sa_unscaled_g - float > 0, unscaled Sa(T1 = 1.84 s, 5%) in g;
                 sa_target_g   - float > 0, wanted Sa(T1) in g.
    PROCESS:     1) scale factor = sa_target_g / sa_unscaled_g, applied to every
                    sample of the record;
                 2) run_nltha on node line TOP_NODE without plots;
                 3) a RuntimeError from run_nltha (a step that fails even at
                    dt/256, or a non-finite response) is recorded as
                    "non_converged" -- its histories up to that time are saved;
                 4) drift ratio per storey = peak drift / storey height,
                    MIDR = largest of them, roof drift = peak roof / ROOF_HEIGHT_MM;
                 5) collapsed = non-converged or MIDR >= COLLAPSE_DRIFT;
                 6) without KEEP_HISTORIES, delete everything except
                    run_summary.json.
    OUTPUTS:     dict, one row of ida_summary.csv: record, Sa values (g), scale
                 factor, status, end time (s), drift ratio of each storey (%),
                 MIDR (%), its storey, roof drift ratio (%), collapsed (bool).
    ASSUMPTIONS: Non-convergence is treated as dynamic instability (collapse);
                 the drifts of such a run are not meaningful (the response blows
                 up just before the solver gives up). Errors other than
                 RuntimeError (bad file, missing node) stop the whole IDA.
    """
    scale_factor = sa_target_g / sa_unscaled_g
    output = OUT_DIR / gm_id / f"Sa_{sa_target_g:.2f}g".replace(".", "p")
    try:
        run_nltha(top_node=TOP_NODE, output=output, record=GM_DIR / record_file,
                  scale_factor=scale_factor, plots=False)
        status = "completed"
    except RuntimeError:
        status = "non_converged"

    peaks_mm, roof_peak_mm, end_time_s = read_peaks(output)
    # INPUT:      peaks_mm - 5 peak drifts (mm); STOREY_HEIGHTS_MM - 5 heights (mm)
    # OPERATION:  divide one storey's peak drift by its height
    # OUTPUT:     ratios - 5 peak drift ratios (dimensionless)
    # STOPS WHEN: all 5 storeys are done
    ratios = [peak / height for peak, height in zip(peaks_mm, STOREY_HEIGHTS_MM)]  # main update
    midr = max(ratios)

    row = {"gm_id": gm_id, "record": record_file,
           "sa_unscaled_g": sa_unscaled_g, "sa_target_g": sa_target_g,
           "scale_factor": round(scale_factor, 4), "status": status,
           "end_time_s": end_time_s}
    # INPUT:      ratios - 5 peak drift ratios
    # OPERATION:  store one storey's ratio in percent
    # OUTPUT:     row["idr_storey_<n>_pct"] for n = 1..5
    # STOPS WHEN: all 5 storeys are stored
    for n, ratio in enumerate(ratios, start=1):
        row[f"idr_storey_{n}_pct"] = round(100 * ratio, 3)  # main update
    row["midr_pct"] = round(100 * midr, 3)
    row["midr_storey"] = ratios.index(midr) + 1
    row["roof_drift_pct"] = round(100 * roof_peak_mm / ROOF_HEIGHT_MM, 3)
    row["collapsed"] = status == "non_converged" or midr >= COLLAPSE_DRIFT

    if not KEEP_HISTORIES:
        # INPUT:      files and the gravity folder inside output
        # OPERATION:  delete one item unless it is run_summary.json
        # OUTPUT:     output holds run_summary.json only
        # STOPS WHEN: every item in output has been checked
        for item in output.iterdir():
            if item.is_dir():
                shutil.rmtree(item)  # main update: gravity folder removed
            elif item.name != "run_summary.json":
                item.unlink()        # main update: history file removed
    return row


def plot_vs_sa(table, column, xlabel, file_name):
    """Plot one curve per record: Sa(T1) against a peak response.

    PURPOSE:     Save IDA-style curves (response on x, Sa on y) of all records.
    INPUTS:      table     - DataFrame of ida_summary.csv rows (gm_id,
                             sa_target_g, collapsed and `column`);
                 column    - str, response column in percent, e.g. "midr_pct";
                 xlabel    - str, x-axis label;
                 file_name - str, PNG name written in OUT_DIR.
    PROCESS:     For each record, plot `column` (x) against sa_target_g (y) in
                 increasing Sa. A collapse run is drawn on the collapse limit
                 line, whatever drift it recorded (the IDA "flatline"), and is
                 marked with a red cross.
    OUTPUTS:     Writes OUT_DIR/file_name; returns nothing.
    ASSUMPTIONS: The response of a non-converged run is not meaningful (it
                 either blew up or stopped early), so it is not plotted as is.
    """
    limit_pct = 100 * COLLAPSE_DRIFT
    fig, ax = plt.subplots(figsize=(7, 5))
    # INPUT:      table rows grouped by gm_id
    # OPERATION:  draw one record's curve and mark its collapse point
    # OUTPUT:     one line per record on ax
    # STOPS WHEN: every record has been drawn
    for gm_id, runs in table.groupby("gm_id"):
        runs = runs.sort_values("sa_target_g")
        response = runs[column].where(~runs["collapsed"], limit_pct)  # collapse -> limit
        ax.plot(response, runs["sa_target_g"], "o-", markersize=3,
                label=gm_id)  # main update: one curve
        failed = runs["collapsed"]
        ax.plot(response[failed], runs["sa_target_g"][failed], "rx", markersize=9)
    ax.axvline(limit_pct, color="grey", linestyle="--", linewidth=1,
               label=f"Collapse limit {limit_pct:g}%")
    ax.set(xlabel=xlabel, ylabel="Sa(T1 = 1.84 s, 5%) (g)",
           title="ID2433 intermediate-fidelity IDA (red x = collapse)")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT_DIR / file_name, dpi=200)
    plt.close(fig)


def main():
    """Run the full IDA: every record, increasing Sa(T1) until it collapses.

    PURPOSE:     Drive all IDA runs and save the summary table and curves.
    INPUTS:      None (uses RECORDS, SA_TARGETS_G, COLLAPSE_DRIFT above).
    PROCESS:     For each record, run SA_TARGETS_G in increasing order with
                 run_one_level; rewrite ida_summary.csv after every run so an
                 interrupted IDA keeps its finished runs; stop scaling a record
                 at its first collapse; then plot MIDR and roof drift against Sa.
    OUTPUTS:     OUT_DIR/ida_summary.csv, midr_vs_sa.png, roof_drift_vs_sa.png
                 and one folder per run; returns nothing.
    ASSUMPTIONS: Levels above the first collapse are not analysed
                 (no resurrection check).
    """
    OUT_DIR.mkdir(exist_ok=True)
    results = []
    # INPUT:      RECORDS - 4 records with their unscaled Sa (g)
    # OPERATION:  run one record's IDA (inner loop below)
    # OUTPUT:     rows appended to results
    # STOPS WHEN: every record is done
    for gm_id, (record_file, sa_unscaled_g) in RECORDS.items():
        # INPUT:      SA_TARGETS_G - target Sa levels (g), increasing
        # OPERATION:  scale the record to one level, run NLTHA, save the row
        # OUTPUT:     one row per level in results and ida_summary.csv
        # STOPS WHEN: the record collapses or the last level is run
        for sa_target_g in SA_TARGETS_G:
            row = run_one_level(gm_id, record_file, sa_unscaled_g, sa_target_g)
            results.append(row)  # main update: one IDA point
            pd.DataFrame(results).to_csv(OUT_DIR / "ida_summary.csv", index=False)
            print(f"{gm_id} Sa = {sa_target_g:.2f} g (SF {row['scale_factor']:.2f}): "
                  f"{row['status']}, MIDR = {row['midr_pct']:.2f}% "
                  f"(storey {row['midr_storey']}), roof = {row['roof_drift_pct']:.2f}%",
                  flush=True)
            if row["collapsed"]:
                break

    table = pd.DataFrame(results)
    plot_vs_sa(table, "midr_pct", "MIDR, max interstorey drift ratio (%)",
               "midr_vs_sa.png")
    plot_vs_sa(table, "roof_drift_pct", "Peak roof drift ratio (%)",
               "roof_drift_vs_sa.png")
    print(f"IDA finished. Results: {OUT_DIR}")


if __name__ == "__main__":
    main()
