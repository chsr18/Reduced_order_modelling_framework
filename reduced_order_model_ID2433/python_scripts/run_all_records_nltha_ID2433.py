"""Full NLTHA of every ground motion: OpenSees reference and Python ROM, in parallel.

    python run_all_records_nltha_ID2433.py                       # all records, scale 1
    python run_all_records_nltha_ID2433.py --workers 12 --set storey_targeted_patterns

Records: every horizontal .AT2 file in the shared Building ID2433/ground_motions/
(list_records in calibration_ROM_IDA/run_response_spectrum.py: vertical
components -UP, -V, DWN, VER skipped). For each record, at scale 1:
  1) reference: if results/simulink/<record>_scale_1/reference_opensees/ has no
     interstorey_displacement_from_gravity.csv yet, run the intermediate-fidelity
     OpenSees frame on the ROM's node line (run_matched_reference_ID2433.py);
     existing references are kept;
  2) ROM: python_rom/rom_id2433.py with the chosen backbone set (default
     storey_targeted_patterns, the 'full storey-targeted' set; the hybrid set and
     the Simulink ROM are not run), written to
     results/python/<record>_scale_1/rom_<set>/ (response.csv, summary.json);
  3) comparison/ in that folder against the reference
     (compare_workspace_nltha_to_intermediate_ID2433.py, via
     rom.compare_with_reference): full_response_overlay.png,
     history_difference.png, peak_displacement_comparison.png,
     comparison_metrics.csv.
Both stages run one record per worker process (default 12).

Writes results/python/all_records_nltha_<set>.csv: one row per record and storey,
ROM and reference peak |storey drift| (mm), drift ratio (%) and difference (%).
Then run python_scripts/build_results_final_ID2433.py to refresh results_final/.
Units: mm, kN, s.
"""

import argparse
import contextlib
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent                  # python_scripts
ROOT = HERE.parent                                      # reduced_order_model_ID2433
sys.path.insert(0, str(ROOT / "python_rom"))
sys.path.insert(0, str(ROOT.parent / "calibration_ROM_IDA"))
sys.path.insert(0, str(HERE))
import rom_id2433 as rom  # noqa: E402
from run_response_spectrum import list_records  # noqa: E402

STOREY_HEIGHTS_MM = np.array([4500.0, 3900.0, 3900.0, 3900.0, 3900.0])


def reference_folder(record, scale):
    """Folder of the OpenSees reference run of one record and scale.

    PURPOSE:     Same location rom.compare_with_reference reads.
    INPUTS:      record - Path of the AT2 file; scale - float.
    PROCESS:     results/simulink/<run tag>/reference_opensees, run tag from
                 rom.read_ground_motion.
    OUTPUTS:     Path.
    ASSUMPTIONS: none.
    """
    return rom.SIMULINK_RESULTS / rom.read_ground_motion(record, scale).run_tag / "reference_opensees"


def run_reference(record, scale):
    """Run the matched OpenSees reference of one record (worker process).

    PURPOSE:     Stage 1 for one record.
    INPUTS:      record - Path of the AT2 file (g); scale - float.
    PROCESS:     run_matched_reference_ID2433.run_matched_reference with plots;
                 its console output goes to <reference folder>/run_log.txt.
    OUTPUTS:     str, short status text.
    ASSUMPTIONS: Raises if the frame run does not complete (caught by the caller).
    """
    import run_matched_reference_ID2433 as ref
    out = reference_folder(record, scale)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "run_log.txt", "w", encoding="utf-8") as log, contextlib.redirect_stdout(log):
        summary = ref.run_matched_reference(record, scale, out=None, plots=True)
    return f"reference completed to {summary['completed_end_time_s']:.2f} s"


def run_rom(record, scale, backbone_set):
    """Run the Python ROM on one record and compare it with the reference (worker).

    PURPOSE:     Stages 2 and 3 for one record.
    INPUTS:      record - Path of the AT2 file (g); scale - float; backbone_set - str.
    PROCESS:     rom.load_backbone -> rom.read_ground_motion -> rom.simulate ->
                 rom.write_run(rom.run_folder_name) -> rom.compare_with_reference.
    OUTPUTS:     dict: run_tag, status, end_time_s, compared (bool), folder (str).
    ASSUMPTIONS: The reference exists (stage 1 ran first); a missing one is
                 reported by compare_with_reference and 'compared' is False.
    """
    gm = rom.read_ground_motion(record, scale)
    result = rom.simulate(rom.load_backbone(backbone_set), gm)
    folder = rom.write_run(rom.run_folder_name(gm, backbone_set), result, gm, backbone_set)
    compared = rom.compare_with_reference(folder, gm, backbone_set)
    return {"run_tag": gm.run_tag, "status": result["status"],
            "end_time_s": float(result["time_s"][-1]), "compared": compared,
            "folder": str(folder)}


def drift_rows(tag, backbone_set):
    """Peak storey drifts of ROM and reference for one record, from comparison_metrics.csv.

    PURPOSE:     Rows of the all-records table.
    INPUTS:      tag - run tag, e.g. 'RSN1111_KOBE_NIS000_scale_1'; backbone_set - str.
    PROCESS:     read results/python/<tag>/rom_<set>/comparison/comparison_metrics.csv
                 (simulink_peak_abs_mm = ROM peak, the column name both solvers
                 use; intermediate_peak_abs_mm = reference peak); drift ratio =
                 100 x peak / storey height; difference = 100 (ROM / ref - 1).
    OUTPUTS:     list of 5 dicts, or [] when the file is missing.
    ASSUMPTIONS: Rows 'Story 1'..'Story 5' exist.
    """
    path = rom.RESULTS / tag / rom.rom_folder_name(backbone_set) / "comparison" / "comparison_metrics.csv"
    if not path.is_file():
        return []
    m = pd.read_csv(path).set_index("response")
    rows = []
    # INPUT:      storeys 1..5; m - metrics table (mm)
    # OPERATION:  one storey's ROM and reference peak, ratio and difference
    # OUTPUT:     rows
    # STOPS WHEN: storey 5
    for s in range(1, 6):
        r_mm = float(m.loc[f"Story {s}", "simulink_peak_abs_mm"])
        f_mm = float(m.loc[f"Story {s}", "intermediate_peak_abs_mm"])
        h = STOREY_HEIGHTS_MM[s - 1]
        rows.append({"run_tag": tag, "storey": s, "rom_peak_mm": r_mm, "reference_peak_mm": f_mm,
                     "rom_drift_pct": 100 * r_mm / h, "reference_drift_pct": 100 * f_mm / h,
                     "difference_pct": 100 * (r_mm / f_mm - 1)})  # main update: one storey
    return rows


def run_parallel(func, jobs, workers, label):
    """Run func(*args) for every job on a process pool and report each result.

    PURPOSE:     Shared driver of both stages.
    INPUTS:      func - picklable function; jobs - dict name -> args tuple;
                 workers - int; label - str for the console.
    PROCESS:     submit all, then print one line per finished job.
    OUTPUTS:     dict name -> result (jobs that raised are left out).
    ASSUMPTIONS: none.
    """
    results = {}
    if not jobs:
        print(f"{label}: nothing to run", flush=True)
        return results
    print(f"{label}: {len(jobs)} records on {workers} workers", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        # INPUT:      jobs; OPERATION: submit one (dict comprehension)
        # OUTPUT:     futures; STOPS WHEN: every job is submitted
        futures = {pool.submit(func, *args): name for name, args in jobs.items()}  # main update
        # INPUT:      futures in finishing order
        # OPERATION:  collect one result
        # OUTPUT:     results; console line
        # STOPS WHEN: every job has finished or failed
        for i, future in enumerate(as_completed(futures), start=1):
            name = futures[future]
            try:
                results[name] = future.result()  # main update: one result
                print(f"  [{i}/{len(futures)}] {name}: {results[name]}", flush=True)
            except Exception as exc:  # keep the other records going
                print(f"  [{i}/{len(futures)}] {name}: FAILED ({exc!r})", flush=True)
    return results


def main():
    """Run stages 1-3 for every record and write the all-records table.

    PURPOSE:     Entry point.
    INPUTS:      --set (default storey_targeted_patterns), --scale (1), --workers (12),
                 --skip-reference (stage 1 off).
    PROCESS:     list_records(ground_motions/); stage 1 for records without a
                 reference; stage 2+3 for every record; drift table.
    OUTPUTS:     None; files listed in the module docstring.
    ASSUMPTIONS: none.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--set", default="storey_targeted_patterns", dest="backbone_set")
    parser.add_argument("--scale", type=float, default=1.0)
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--skip-reference", action="store_true")
    args = parser.parse_args()
    records = list_records(rom.GROUND_MOTION_DIR)
    print(f"{len(records)} records in {rom.GROUND_MOTION_DIR}", flush=True)

    if not args.skip_reference:
        # INPUT:      records - AT2 paths
        # OPERATION:  queue one record whose reference CSV is missing (dict comprehension)
        # OUTPUT:     jobs - stem -> (path, scale)
        # STOPS WHEN: every record is checked
        jobs = {p.stem: (p, args.scale) for p in records
                if not (reference_folder(p, args.scale)
                        / "interstorey_displacement_from_gravity.csv").is_file()}  # main update
        run_parallel(run_reference, jobs, args.workers, "Stage 1, OpenSees reference")

    # INPUT:      records; OPERATION: one ROM job per record (dict comprehension)
    # OUTPUT:     jobs; STOPS WHEN: every record is queued
    jobs = {p.stem: (p, args.scale, args.backbone_set) for p in records}  # main update
    done = run_parallel(run_rom, jobs, args.workers, f"Stage 2-3, Python ROM ({args.backbone_set})")

    rows = []
    # INPUT:      done - finished ROM runs
    # OPERATION:  collect one record's drift rows
    # OUTPUT:     rows; STOPS WHEN: every finished run is read
    for name, res in done.items():
        rows.extend(drift_rows(res["run_tag"], args.backbone_set))  # main update
    table = pd.DataFrame(rows)
    out = rom.RESULTS / f"all_records_nltha_{args.backbone_set}.csv"
    table.to_csv(out, index=False, float_format="%.4g")
    if len(table):
        print(f"\n{table.run_tag.nunique()} records compared; |ROM/ref - 1| of peak storey drift: "
              f"median {table.difference_pct.abs().median():.1f} %, "
              f"max {table.difference_pct.abs().max():.1f} %")
    print(f"Saved {out}")


if __name__ == "__main__":
    main()
