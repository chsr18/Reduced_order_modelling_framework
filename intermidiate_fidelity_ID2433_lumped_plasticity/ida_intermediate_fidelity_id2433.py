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

Records: every horizontal .AT2 file in the shared Building ID2433/ground_motions/ (vertical components,
named -UP, -V, DWN or VER by PEER, are skipped). Drop a record in the folder
and it is analysed on the next run. Its unscaled Sa(T1) is computed here with
the same method as calibration_ROM_IDA/run_response_spectrum.py, so no table
needs updating. A record that already finished in ida_results/ida_summary.csv
(it collapsed or reached the last level) is kept and not run again.
Records run in parallel, one per worker process (default 12); each record's
levels run in order. Progress: ida_results/<GM id>/record_rows.csv and ida_log.txt.
--rerun-from LABEL=SA reruns chosen records from level SA upward with the
current solver settings (e.g. after the 2026-11-13 convergence-test fix in
nltha_intermediate_fidelity_id2433.py), keeping their stored levels below SA.

    python ida_intermediate_fidelity_id2433.py [--workers 12]
    python ida_intermediate_fidelity_id2433.py --rerun-from RSN752_LOMAP_CAP090=0.25 RSN900_LANDERS_YER360=0.75

Writes, in ida_results/:
  ida_summary.csv        one row per run (Sa, scale factor, peaks, collapse)
  midr_vs_sa.png         IDA curves, MIDR against Sa(T1)
  roof_drift_vs_sa.png   peak roof drift ratio against Sa(T1)
  <GM id>/Sa_<x>g/       run_summary.json of each run, plus the NLTHA
                         histories when KEEP_HISTORIES is True
Units: kN, mm, s; Sa in g.
"""

import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from nltha_intermediate_fidelity_id2433 import run_nltha


FOLDER = Path(__file__).resolve().parent
GM_DIR = FOLDER.parent / "ground_motions"   # shared record folder of the project
OUT_DIR = FOLDER / "ida_results"

# The IDA record list (labels, files, unscaled Sa) comes from the one
# response-spectrum script of the project, shared with the Python ROM IDA.
sys.path.insert(0, str(FOLDER.parent / "calibration_ROM_IDA"))
from run_response_spectrum import ida_record_catalog  # noqa: E402

T1_S = 1.84          # fundamental period used for scaling (s)
ZETA = 0.05          # damping ratio of the scaling spectrum
WORKERS = 12         # records analysed at the same time (one process each)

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


def find_records(folder=GM_DIR):
    """Every IDA record in the ground-motion folder with its unscaled Sa(T1).

    PURPOSE:     Build the IDA record list from the files in the folder, so no
                 record or Sa value is typed into this script.
    INPUTS:      folder - Path of the folder holding PEER .AT2 files (acceleration in g).
    PROCESS:     ida_record_catalog (calibration_ROM_IDA/run_response_spectrum.py):
                 horizontal .AT2 files sorted by name, El Centro excluded, label =
                 file stem (e.g. RSN953_NORTHR_MUL009), Sa = 5%-damped
                 pseudo-spectral acceleration at T1_S.
    OUTPUTS:     dict gm_id -> (record file name (str), unscaled Sa(T1) in g (float)),
                 in file-name order.
    ASSUMPTIONS: Raises FileNotFoundError when the folder holds no record.
    """
    catalog = ida_record_catalog(folder, T1_S, ZETA)
    # INPUT:      catalog - gm_id -> (Path, Sa in g)
    # OPERATION:  keep the file name of one record (dict comprehension)
    # OUTPUT:     dict gm_id -> (file name, Sa in g)
    # STOPS WHEN: every record is converted
    return {gm_id: (path.name, sa) for gm_id, (path, sa) in catalog.items()}  # main result


def finished_rows(summary_path, record_file):
    """Rows of a record that already finished its IDA in an earlier run.

    PURPOSE:     Let a new run skip records that are complete in ida_summary.csv.
    INPUTS:      summary_path - Path of an existing ida_summary.csv (may not exist);
                 record_file  - str, the record's file name.
    PROCESS:     read the CSV; keep the record's rows; the record is finished
                 when one row collapsed or the last level of SA_TARGETS_G was run.
    OUTPUTS:     list of dict (one per run, as written by run_one_level) when
                 finished, otherwise an empty list (the record is run again from
                 the first level).
    ASSUMPTIONS: The earlier run used the same SA_TARGETS_G grid.
    """
    if not summary_path.is_file():
        return []
    old = pd.read_csv(summary_path)
    rows = old[old["record"] == record_file]
    if rows.empty:
        return []
    collapsed = rows["collapsed"].astype(str).str.lower().eq("true")
    done = collapsed.any() or rows["sa_target_g"].max() >= SA_TARGETS_G[-1] - 1e-9
    return rows.to_dict("records") if done else []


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
    INPUTS:      gm_id         - str, record label such as "RSN953_NORTHR_MUL009";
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
    n_curves = table["gm_id"].nunique()
    ax.legend(fontsize=6 if n_curves > 8 else None, ncol=2 if n_curves > 8 else 1)
    fig.tight_layout()
    fig.savefig(OUT_DIR / file_name, dpi=200)
    plt.close(fig)


def run_record(gm_id, record_file, sa_unscaled_g, start_sa_g=None, prior_rows=None):
    """One record's whole IDA, in its own worker process.

    PURPOSE:     Unit of parallel work: the levels of one record must run in
                 order (the IDA stops at the first collapse), records are
                 independent of each other.
    INPUTS:      gm_id         - str, record label (folder name under OUT_DIR);
                 record_file   - str, AT2 file name inside GM_DIR (g);
                 sa_unscaled_g - float > 0, unscaled Sa(T1) in g;
                 start_sa_g    - float or None: first level to run (None = 0.05 g);
                 prior_rows    - list of row dicts kept from an earlier run for
                                 the levels below start_sa_g (None = none).
    PROCESS:     For each level of SA_TARGETS_G from start_sa_g upward:
                 run_one_level; append the row to OUT_DIR/<gm_id>/record_rows.csv
                 (progress you can watch while the IDA runs); stop at the first
                 collapse. The NLTHA console output goes to
                 OUT_DIR/<gm_id>/ida_log.txt (appended on a rerun) so parallel
                 records do not mix.
    OUTPUTS:     list of dict, one row of ida_summary.csv per level (prior rows first).
    ASSUMPTIONS: OpenSees warnings printed by the C++ library go to the parent
                 console (they bypass Python's stdout redirection). A rerun
                 overwrites the run folders of the levels it runs.
    """
    import contextlib
    folder = OUT_DIR / gm_id
    folder.mkdir(parents=True, exist_ok=True)
    rows = list(prior_rows or [])
    start = SA_TARGETS_G[0] if start_sa_g is None else start_sa_g
    with open(folder / "ida_log.txt", "a" if prior_rows else "w", encoding="utf-8") as log, \
            contextlib.redirect_stdout(log):
        print(f"{gm_id}: {record_file}, Sa(T1) = {sa_unscaled_g:.4f} g, from {start:.2f} g "
              f"({len(rows)} levels kept)", flush=True)
        # INPUT:      SA_TARGETS_G - target Sa levels (g), increasing, from `start`
        # OPERATION:  scale the record to one level, run NLTHA, save the row
        # OUTPUT:     rows; OUT_DIR/<gm_id>/record_rows.csv
        # STOPS WHEN: the record collapses or the last level is run
        for sa_target_g in [s for s in SA_TARGETS_G if s >= start - 1e-9]:
            row = run_one_level(gm_id, record_file, sa_unscaled_g, sa_target_g)
            rows.append(row)  # main update: one IDA point
            pd.DataFrame(rows).to_csv(folder / "record_rows.csv", index=False)
            print(f"{gm_id} Sa = {sa_target_g:.2f} g (SF {row['scale_factor']:.2f}): "
                  f"{row['status']}, MIDR = {row['midr_pct']:.2f}% "
                  f"(storey {row['midr_storey']}), roof = {row['roof_drift_pct']:.2f}%",
                  flush=True)
            if row["collapsed"]:
                break
    return rows


def write_summary(summary_path, rows_by_record, order):
    """Write ida_summary.csv from every record finished so far.

    PURPOSE:     Keep one summary file, in record order, while records finish
                 in any order.
    INPUTS:      summary_path   - Path of ida_summary.csv;
                 rows_by_record - dict gm_id -> list of row dicts;
                 order          - list of gm_id in file-name order.
    PROCESS:     concatenate the rows of the finished records in `order`.
    OUTPUTS:     None; writes the CSV.
    ASSUMPTIONS: A record appears only once it has finished.
    """
    # INPUT:      order - record labels; rows_by_record - finished rows
    # OPERATION:  take one finished record's rows (list comprehension)
    # OUTPUT:     rows - flat list of row dicts
    # STOPS WHEN: every label is visited
    rows = [row for gm_id in order for row in rows_by_record.get(gm_id, [])]  # main update
    pd.DataFrame(rows).to_csv(summary_path, index=False)


def main():
    """Run the full IDA: every record, increasing Sa(T1) until it collapses.

    PURPOSE:     Drive all IDA runs and save the summary table and curves.
    INPUTS:      --workers (default WORKERS = 12) on the command line; records
                 from find_records; SA_TARGETS_G, COLLAPSE_DRIFT above.
    PROCESS:     1) find_records: every IDA record in GM_DIR and its Sa(T1);
                 2) a record already finished in ida_summary.csv keeps its rows
                    and is skipped (finished_rows);
                 3) the other records run in parallel, one record per worker
                    process (run_record); ida_summary.csv is rewritten each time a
                    record finishes, so an interrupted IDA keeps finished records;
                 4) plot MIDR and roof drift against Sa.
    OUTPUTS:     OUT_DIR/ida_summary.csv, midr_vs_sa.png, roof_drift_vs_sa.png
                 and one folder per run; returns nothing.
    ASSUMPTIONS: Levels above the first collapse are not analysed
                 (no resurrection check). A record whose earlier IDA stopped part
                 way is run again from the first level. A record whose worker
                 raises an error is reported and left out of the summary.
    """
    import argparse
    from concurrent.futures import ProcessPoolExecutor, as_completed
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--workers", type=int, default=WORKERS)
    parser.add_argument("--rerun-from", nargs="+", default=[], metavar="LABEL=SA",
                        help="rerun these records from level SA (g) upward with the "
                             "current solver settings, keeping their stored levels below "
                             "SA, e.g. RSN752_LOMAP_CAP090=0.25 RSN900_LANDERS_YER360=0.75; other "
                             "finished records are kept as they are")
    args = parser.parse_args()

    OUT_DIR.mkdir(exist_ok=True)
    summary_path = OUT_DIR / "ida_summary.csv"
    records = find_records()
    order = list(records)
    # INPUT:      --rerun-from items LABEL=SA
    # OPERATION:  parse one item (dict comprehension)
    # OUTPUT:     rerun - gm_id -> start Sa (g)
    # STOPS WHEN: every item is parsed
    rerun = {item.split("=")[0]: float(item.split("=")[1]) for item in args.rerun_from}  # main update
    unknown = set(rerun) - set(records)
    if unknown:
        raise SystemExit(f"Unknown record label(s) in --rerun-from: {sorted(unknown)}")
    print(f"{len(records)} records in {GM_DIR}", flush=True)
    rows_by_record, pending = {}, {}
    # INPUT:      records - gm_id -> (file name, unscaled Sa in g)
    # OPERATION:  keep a finished record's rows, or queue it for a worker
    #             (a --rerun-from record keeps only its rows below the start level)
    # OUTPUT:     rows_by_record (finished), pending (to run: file, Sa, start, prior rows)
    # STOPS WHEN: every record is sorted
    for gm_id, (record_file, sa_unscaled_g) in records.items():
        previous = finished_rows(summary_path, record_file)
        if gm_id in rerun:
            start = rerun[gm_id]
            prior = [r for r in previous if r["sa_target_g"] < start - 1e-9] if previous else []
            if not previous and summary_path.is_file():
                old = pd.read_csv(summary_path)
                prior = old[(old["record"] == record_file) &
                            (old["sa_target_g"] < start - 1e-9)].to_dict("records")
            pending[gm_id] = (record_file, sa_unscaled_g, start, prior)
            print(f"{gm_id}: rerun from {start:.2f} g, keeping {len(prior)} lower levels", flush=True)
        elif previous:
            rows_by_record[gm_id] = previous  # main update: finished record kept as is
            print(f"{gm_id}: already finished ({len(previous)} runs), skipped", flush=True)
        else:
            pending[gm_id] = (record_file, sa_unscaled_g, None, None)
    write_summary(summary_path, rows_by_record, order)
    print(f"{len(pending)} records to run on {args.workers} workers", flush=True)

    # Longest records first, so the slowest ones do not start last.
    # INPUT:      pending - gm_id -> (file, Sa); GM_DIR files
    # OPERATION:  sort the labels by file size (a proxy for record length)
    # OUTPUT:     queue - labels, largest file first
    # STOPS WHEN: every pending record is sorted
    queue = sorted(pending, key=lambda g: (GM_DIR / pending[g][0]).stat().st_size,
                   reverse=True)  # main update: run order
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        # INPUT:      queue - pending labels
        # OPERATION:  submit one record's IDA (dict comprehension)
        # OUTPUT:     futures - future -> gm_id
        # STOPS WHEN: every pending record is submitted
        futures = {pool.submit(run_record, g, *pending[g]): g for g in queue}  # main update
        done = 0
        # INPUT:      futures, in the order they finish
        # OPERATION:  collect one record's rows and rewrite the summary
        # OUTPUT:     rows_by_record; ida_summary.csv
        # STOPS WHEN: every submitted record has finished or failed
        for future in as_completed(futures):
            gm_id = futures[future]
            done += 1
            try:
                rows = future.result()
            except Exception as exc:  # report and keep the other records going
                print(f"[{done}/{len(futures)}] {gm_id}: FAILED ({exc!r})", flush=True)
                continue
            rows_by_record[gm_id] = rows  # main update: one finished record
            write_summary(summary_path, rows_by_record, order)
            last = rows[-1]
            print(f"[{done}/{len(futures)}] {gm_id}: {len(rows)} levels, last "
                  f"{last['sa_target_g']:.2f} g {last['status']}"
                  f"{' (collapse)' if last['collapsed'] else ''}", flush=True)

    table = pd.read_csv(summary_path)
    table["collapsed"] = table["collapsed"].astype(str).str.lower().eq("true")
    plot_vs_sa(table, "midr_pct", "MIDR, max interstorey drift ratio (%)",
               "midr_vs_sa.png")
    plot_vs_sa(table, "roof_drift_pct", "Peak roof drift ratio (%)",
               "roof_drift_vs_sa.png")
    print(f"IDA finished. Results: {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
