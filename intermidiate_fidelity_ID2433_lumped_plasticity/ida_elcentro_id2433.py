"""IDA of Building ID2433 under El Centro, for the reference frame model and the Python ROM.

El Centro is excluded from the 42-record FEMA P695 IDA (IDA_EXCLUDE in
calibration_ROM_IDA/run_response_spectrum.py). This driver runs it on its own, with the
same scaling (5 %-damped Sa at T1 = 1.84 s), the same Sa levels (0.05 g steps) and the
same stop rules as the two IDA drivers, by calling their run_record functions. Results go
to separate folders so the FEMA results are not touched:

  ref -> intermidiate_fidelity_ID2433_lumped_plasticity/ida_results_elcentro/
  rom -> calibration_ROM_IDA/results_ida_python_rom_elcentro/

    python ida_elcentro_id2433.py --model ref     (OpenSees, about 30-60 min)
    python ida_elcentro_id2433.py --model rom     (Python ROM, seconds)

Each writes ida_summary.csv in its folder, one row per Sa level.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

FOLDER = Path(__file__).resolve().parent
PROJECT = FOLDER.parent
sys.path.insert(0, str(PROJECT / "calibration_ROM_IDA"))
from run_response_spectrum import read_at2, response_spectrum  # noqa: E402

RECORD = PROJECT / "ground_motions" / "elCentro.at2"
GM_ID = "elCentro"
T1_S, ZETA = 1.84, 0.05


def unscaled_sa_g():
    """Unscaled 5 %-damped Sa(T1) of El Centro.

    PURPOSE:     Scaling reference of the IDA, computed as for every FEMA record.
    INPUTS:      None (reads RECORD, acceleration in g).
    PROCESS:     read_at2, then response_spectrum at T1_S (Duhamel's integral), as in
                 ida_record_catalog.
    OUTPUTS:     float, Sa(T1) in g.
    ASSUMPTIONS: No free-vibration tail, as for the FEMA records.
    """
    _, dt, acc_g = read_at2(RECORD)
    return float(response_spectrum([T1_S], acc_g, dt, ZETA, 1.0)["PSa_g"][0])


def run_reference(sa_g):
    """Reference (OpenSees lumped-plasticity) IDA of El Centro.

    PURPOSE:     Increase Sa until the frame collapses (non-convergence or MIDR >= 10 %).
    INPUTS:      sa_g - float, unscaled Sa(T1) in g.
    PROCESS:     Point the reference driver's OUT_DIR at ida_results_elcentro, then call
                 its run_record (levels in order, stop at first collapse).
    OUTPUTS:     Path of the written ida_summary.csv.
    ASSUMPTIONS: The driver reads OUT_DIR and GM_DIR as module globals at call time.
    """
    import ida_intermediate_fidelity_id2433 as ida
    ida.OUT_DIR = FOLDER / "ida_results_elcentro"
    ida.OUT_DIR.mkdir(exist_ok=True)
    rows = ida.run_record(GM_ID, RECORD.name, sa_g)
    path = ida.OUT_DIR / "ida_summary.csv"
    pd.DataFrame(rows).to_csv(path, index=False)
    return path


def run_rom(sa_g):
    """Python ROM IDA of El Centro with the storey-targeted backbone set.

    PURPOSE:     Increase Sa until a storey reaches the end of its backbone.
    INPUTS:      sa_g - float, unscaled Sa(T1) in g.
    PROCESS:     Call the ROM driver's run_record with its own output folder.
    OUTPUTS:     Path of the written ida_summary.csv.
    ASSUMPTIONS: Same backbone set as the FEMA ROM IDA.
    """
    import ida_python_rom_id2433 as rida
    out = PROJECT / "calibration_ROM_IDA" / "results_ida_python_rom_elcentro"
    out.mkdir(exist_ok=True)
    rows = rida.run_record(GM_ID, RECORD, sa_g, "storey_targeted_patterns", out)
    path = out / "ida_summary.csv"
    pd.DataFrame(rows).to_csv(path, index=False)
    return path


def main():
    """Parse --model and run that model's El Centro IDA.

    PURPOSE:     Command-line entry point.
    INPUTS:      --model ref | rom.
    PROCESS:     unscaled_sa_g, then run_reference or run_rom.
    OUTPUTS:     Prints Sa and the summary path.
    ASSUMPTIONS: Run from any folder; paths are absolute.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--model", choices=("ref", "rom"), required=True)
    args = parser.parse_args()
    sa = unscaled_sa_g()
    print(f"El Centro unscaled Sa(T1 = {T1_S} s, {ZETA:.0%}) = {sa:.4f} g", flush=True)
    path = run_reference(sa) if args.model == "ref" else run_rom(sa)
    print(f"Done: {path}", flush=True)


if __name__ == "__main__":
    main()
