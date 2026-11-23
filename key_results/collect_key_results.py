"""Copy the few important ID2433 results into key_results/ and write its README.

    python key_results/collect_key_results.py

The full result folders (several GB) stay out of git; this folder is the small,
tracked record of the main findings. Rerun this script after the analyses are
rerun, then commit key_results/.

Copies (source -> key_results/...):
  NLTHA at scale 1, 42 FEMA P695 far-field records, Python ROM (storey-targeted
  backbones) against the OpenSees reference:
    nltha_scale1/peak_drift_profiles_rom_vs_reference.png
    nltha_scale1/peak_drift_rom_vs_reference.csv
  IDA, Sa(T1 = 1.84 s, 5%) in 0.05 g steps:
    ida/reference_midr_vs_sa.png                 reference IDA curves
    ida/rom_vs_reference_midr_vs_sa.png          one panel per record
    ida/rom_vs_reference_roof_drift_vs_sa.png
    ida/capacity_rom_vs_reference.png            ROM stop vs reference collapse
    ida/example_RSN953_NORTHR_MUL009_rom_vs_reference.png   one record, MIDR and roof drift
    ida/reference_ida_summary.csv, ida/rom_ida_summary.csv,
    ida/comparison_summary.csv                   one row per run / per record
  Records:
    records_Sa/Sa_T1_summary.csv             PGA and unscaled Sa(T1) per record
Writes key_results/README.md with headline accuracy numbers computed from the
copied tables (so the text always matches the files).
Units: drift ratios in %, Sa in g.
"""

import shutil
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

KEY = Path(__file__).resolve().parent                      # key_results/
ROOT = KEY.parent                                          # project root
ROM_IDA = ROOT / "calibration_ROM_IDA" / "results_ida_python_rom_storey_targeted_patterns"
REF_IDA = ROOT / "intermidiate_fidelity_ID2433_lumped_plasticity" / "ida_results"
ROM_RES = ROOT / "reduced_order_model_ID2433"
# Destination (inside key_results/) -> source file.
FILES = {
    "nltha_scale1/peak_drift_profiles_rom_vs_reference.png":
        ROM_RES / "results_final" / "drift_profiles" / "peak_drift_profiles_python.png",
    "nltha_scale1/peak_drift_rom_vs_reference.csv":
        ROM_RES / "results" / "python" / "all_records_nltha_storey_targeted_patterns.csv",
    "ida/reference_midr_vs_sa.png": REF_IDA / "midr_vs_sa.png",
    "ida/rom_vs_reference_midr_vs_sa.png": ROM_IDA / "midr_vs_sa_rom_vs_reference.png",
    "ida/rom_vs_reference_roof_drift_vs_sa.png": ROM_IDA / "roof_drift_vs_sa_rom_vs_reference.png",
    "ida/capacity_rom_vs_reference.png": ROM_IDA / "capacity_rom_vs_reference.png",
    "ida/example_RSN953_NORTHR_MUL009_rom_vs_reference.png":
        ROM_IDA / "RSN953_NORTHR_MUL009" / "comparison_rom_vs_reference.png",
    "ida/reference_ida_summary.csv": REF_IDA / "ida_summary.csv",
    "ida/rom_ida_summary.csv": ROM_IDA / "ida_summary.csv",
    "ida/comparison_summary.csv": ROM_IDA / "comparison_summary.csv",
    "records_Sa/Sa_T1_summary.csv":
        ROOT / "calibration_ROM_IDA" / "results_response_spectrum" / "Sa_summary_zeta0.05.csv",
}
STOREY_COLS = [f"idr_storey_{s}_pct" for s in range(1, 6)]


def copy_files():
    """Copy every FILES entry into key_results/.

    PURPOSE:     Refresh the tracked copies.
    INPUTS:      none (FILES).
    PROCESS:     make the sub-folder, copy the file with its timestamp.
    OUTPUTS:     list of str, the sources that were missing (not copied).
    ASSUMPTIONS: Existing copies are overwritten.
    """
    missing = []
    # INPUT:      FILES - destination -> source
    # OPERATION:  copy one file, or note it as missing
    # OUTPUT:     files in key_results/; missing
    # STOPS WHEN: every entry is visited
    for dest, src in FILES.items():
        if not src.is_file():
            missing.append(str(src))
            continue
        (KEY / dest).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, KEY / dest)  # main update: one copied file
    return missing


def headline_numbers():
    """Accuracy of the Python ROM IDA against the reference IDA, from the copied tables.

    PURPOSE:     The numbers quoted in README.md.
    INPUTS:      none (key_results/ida/*.csv).
    PROCESS:     levels completed by both models; |ROM/ref - 1| of MIDR, roof
                 drift and every storey drift (median, share within 20 %); MIDR
                 storey exact match and match counting near ties (the other
                 model's storey within 10 % of its maximum); capacity: geometric
                 mean and lognormal dispersion beta = std(ln Sa) of the ROM stop
                 Sa and the reference collapse Sa.
    OUTPUTS:     dict of numbers (percent values in %, Sa in g).
    ASSUMPTIONS: Same Sa grid in both IDAs.
    """
    rom = pd.read_csv(KEY / "ida" / "rom_ida_summary.csv")
    ref = pd.read_csv(KEY / "ida" / "reference_ida_summary.csv")
    ref["collapsed"] = ref.collapsed.astype(str).str.lower().eq("true")
    m = rom[rom.status == "completed"].merge(ref[ref.status == "completed"],
                                             on=["gm_id", "sa_target_g"], suffixes=("_rom", "_ref"))
    r = m[[c + "_rom" for c in STOREY_COLS]].to_numpy()
    f = m[[c + "_ref" for c in STOREY_COLS]].to_numpy()
    # The ratios and maxima below are vectorised loops over levels and storeys:
    # INPUT:      r, f - storey drift ratios (%), n_levels x 5
    # OPERATION:  per level error ratios, storey of the maximum, near-tie test
    # OUTPUT:     arrays of length n_levels (or n_levels x 5)
    # STOPS WHEN: every level is evaluated
    e_midr = np.abs(m.midr_pct_rom / m.midr_pct_ref - 1) * 100
    e_roof = np.abs(m.roof_drift_pct_rom / m.roof_drift_pct_ref - 1) * 100
    e_st = np.abs(r / f - 1).ravel() * 100
    k = np.arange(len(m))
    i_r, i_f = m.midr_storey_rom.to_numpy() - 1, m.midr_storey_ref.to_numpy() - 1
    exact = i_r == i_f
    tie = exact | (r[k, i_f] >= 0.9 * r.max(1)) | (f[k, i_r] >= 0.9 * f.max(1))
    cap_ref = ref[ref.collapsed].groupby("gm_id").sa_target_g.min()
    cap_rom = rom[rom.status != "completed"].groupby("gm_id").sa_target_g.min()
    cap = pd.DataFrame({"ref": cap_ref, "rom": cap_rom}).dropna()
    return {
        "records": int(m.gm_id.nunique()), "levels": len(m),
        "midr_med": float(np.median(e_midr)), "midr_20": float(np.mean(e_midr <= 20) * 100),
        "midr_bias": float(np.median(m.midr_pct_rom / m.midr_pct_ref - 1) * 100),
        "roof_med": float(np.median(e_roof)), "roof_20": float(np.mean(e_roof <= 20) * 100),
        "storey_med": float(np.median(e_st)), "storey_20": float(np.mean(e_st <= 20) * 100),
        "same_storey": float(exact.mean() * 100), "same_or_tie": float(tie.mean() * 100),
        "cap_n": len(cap),
        "cap_ref": float(np.exp(np.log(cap.ref).mean())), "beta_ref": float(np.std(np.log(cap.ref))),
        "cap_rom": float(np.exp(np.log(cap.rom).mean())), "beta_rom": float(np.std(np.log(cap.rom))),
        "cap_corr": float(np.corrcoef(np.log(cap.rom), np.log(cap.ref))[0, 1]),
    }


def write_readme(n, missing):
    """Write key_results/README.md.

    PURPOSE:     Explain the folder and give the headline numbers.
    INPUTS:      n - dict from headline_numbers; missing - list of missing sources.
    PROCESS:     fixed text plus the numbers, formatted.
    OUTPUTS:     None; writes the file.
    ASSUMPTIONS: none.
    """
    text = f"""# ID2433 key results

Small, tracked copy of the main findings (built {date.today().isoformat()} by
`collect_key_results.py`). The full result folders (several GB) are not in git;
every number here can be rebuilt by rerunning the analyses, then this script.

**Models.** Reference: OpenSees intermediate-fidelity frame (lumped plasticity, IMK
peak-oriented hinges, P-Delta leaning column). ROM: five-storey Python reduced-order
model with the storey-targeted backbones (`storey_targeted_patterns`).
**Records.** FEMA P695 far-field set, horizontal components: {n['records']} of 44
(RSN 829 was not returned by the PEER database).
**IDA.** Each record scaled to Sa(T1 = 1.84 s, 5 %) = 0.05, 0.10, ... 2.00 g. The
reference collapses at the first non-converged run or MIDR >= 10 %; the ROM stops
when a storey reaches the end of its calibrated backbone (not a collapse).

## Headline accuracy of the ROM against the reference IDA
{n['levels']} Sa levels completed by both models, {n['records']} records.

| Measure | Median error | Within 20 % |
|---|---|---|
| MIDR value | {n['midr_med']:.1f} % (bias {n['midr_bias']:+.1f} %) | {n['midr_20']:.0f} % |
| Peak roof drift | {n['roof_med']:.1f} % | {n['roof_20']:.0f} % |
| Peak drift of every storey | {n['storey_med']:.1f} % | {n['storey_20']:.0f} % |

MIDR in the same storey: {n['same_storey']:.0f} % of levels exactly,
{n['same_or_tie']:.0f} % counting near ties (two storeys within 10 %). Agreement is
high below 2 % drift and poor above 4 %, where the ROM concentrates drift in storey 1
while the reference spreads it over storeys 2-4.

Capacity ({n['cap_n']} records, geometric mean and dispersion beta = std(ln Sa)):
reference collapse {n['cap_ref']:.2f} g (beta {n['beta_ref']:.2f}); ROM stop
{n['cap_rom']:.2f} g (beta {n['beta_rom']:.2f}); record-by-record correlation
{n['cap_corr']:.2f}.

## Files
| File | What it shows |
|---|---|
| `nltha_scale1/peak_drift_profiles_rom_vs_reference.png` | Peak storey drift profiles, every record at scale 1 |
| `nltha_scale1/peak_drift_rom_vs_reference.csv` | The same, per record and storey (mm, %) |
| `ida/reference_midr_vs_sa.png` | Reference IDA curves, all records |
| `ida/rom_vs_reference_midr_vs_sa.png` | ROM and reference MIDR vs Sa, one panel per record |
| `ida/rom_vs_reference_roof_drift_vs_sa.png` | The same for the roof drift ratio |
| `ida/capacity_rom_vs_reference.png` | ROM stop Sa vs reference collapse and backbone-exit Sa |
| `ida/example_RSN953_NORTHR_MUL009_rom_vs_reference.png` | One record in detail (RSN953 Northridge MUL009) |
| `ida/reference_ida_summary.csv`, `ida/rom_ida_summary.csv` | Every IDA run of each model |
| `ida/comparison_summary.csv` | Per record: ROM stop, reference collapse and exit, MIDR agreement |
| `records_Sa/Sa_T1_summary.csv` | PGA and unscaled Sa(T1) of every record |
"""
    if missing:
        text += "\nNot copied (source missing when this was built):\n" + "".join(f"- `{m}`\n" for m in missing)
    (KEY / "README.md").write_text(text, encoding="utf-8")


def main():
    """Copy the files, compute the numbers and write the README.

    PURPOSE:     Entry point.
    INPUTS:      none.
    PROCESS:     copy_files -> headline_numbers -> write_readme; print a summary.
    OUTPUTS:     None; files in key_results/.
    ASSUMPTIONS: none.
    """
    missing = copy_files()
    numbers = headline_numbers()
    write_readme(numbers, missing)
    size = sum(p.stat().st_size for p in KEY.rglob("*") if p.is_file()) / 1e6
    print(f"key_results/: {len(FILES) - len(missing)} files copied, {size:.1f} MB in total")
    print("missing: " + ", ".join(missing) if missing else "nothing missing")


if __name__ == "__main__":
    main()
