"""Slide figure: full ROM-vs-reference comparison for one record.

(a) roof-drift history at scale 1; (b) peak storey-drift profile at scale 1;
(c) IDA curve (MIDR against Sa(T1)) of both models, with the ROM stop and the
    reference collapse marked.

Records: El Centro (IDA from intermidiate_fidelity_ID2433_lumped_plasticity/ida_elcentro_id2433.py)
and Duzce BOL000 (one of the 42 FEMA P695 records, from the main IDA tables).

    python plot_elcentro_slide_ID2433.py [--record elcentro | duzce]

Writes deliverables/presentation/<record>_comparison.png (and .svg).
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT = Path(__file__).resolve().parents[2]
IF = PROJECT / "intermidiate_fidelity_ID2433_lumped_plasticity"
ROMR = PROJECT / "reduced_order_model_ID2433" / "results"
OUT = PROJECT / "reduced_order_model_ID2433" / "deliverables" / "presentation"
RECORDS = {
    "elcentro": {
        "name": "El Centro", "gm_id": None,
        "rom_th": ROMR / "python" / "elCentro_scale_1" / "rom_storey_targeted_patterns" / "response.csv",
        "ref_th": IF / "nltha_results" / "elCentro_scale_1",
        "ref_ida": IF / "ida_results_elcentro" / "ida_summary.csv",
        "rom_ida": PROJECT / "calibration_ROM_IDA" / "results_ida_python_rom_elcentro" / "ida_summary.csv",
    },
    "duzce": {
        "name": "Duzce BOL000", "gm_id": "RSN1602_DUZCE_BOL000",
        "rom_th": ROMR / "python" / "RSN1602_DUZCE_BOL000_scale_1" / "rom_storey_targeted_patterns" / "response.csv",
        "ref_th": ROMR / "simulink" / "RSN1602_DUZCE_BOL000_scale_1" / "reference_opensees",
        "ref_ida": IF / "ida_results" / "ida_summary.csv",
        "rom_ida": (PROJECT / "calibration_ROM_IDA" / "results_ida_python_rom_storey_targeted_patterns"
                    / "ida_summary.csv"),
    },
}
STOREY_H_MM = np.array([4500, 3900, 3900, 3900, 3900])
ROOF_H_MM = STOREY_H_MM.sum()
REF_C, ROM_C = "#2b2a26", "#2a78d6"


def load_time_histories(cfg):
    """Unscaled histories of both models, as drift ratios.

    PURPOSE:     Data of panels (a) and (b).
    INPUTS:      cfg - entry of RECORDS (paths of the ROM response.csv and the reference
                 NLTHA folder holding interstorey_drift_vs_time.csv and
                 top_node_displacement_vs_time.csv; mm and s).
    PROCESS:     Reference drifts are measured from the gravity state (first row
                 subtracted); roof drift = roof displacement / ROOF_H_MM; storey drift
                 ratio = drift / storey height.
    OUTPUTS:     dict with t_ref, roof_ref, t_rom, roof_rom (s, %), and peak_ref,
                 peak_rom (5 storey peak drift ratios, %).
    ASSUMPTIONS: The ROM starts from rest, so its drifts are already relative to gravity.
    """
    rom = pd.read_csv(cfg["rom_th"])
    drf = pd.read_csv(cfg["ref_th"] / "interstorey_drift_vs_time.csv")
    roof = pd.read_csv(cfg["ref_th"] / "top_node_displacement_vs_time.csv")
    cols_ref = [f"storey_{k}_drift_mm" for k in range(1, 6)]
    cols_rom = [f"story_{k}_displacement_mm" for k in range(1, 6)]
    ref_from_g = drf[cols_ref] - drf[cols_ref].iloc[0]
    return {
        "t_ref": roof.time_s.to_numpy(), "roof_ref": 100 * roof.top_node_disp_from_gravity_mm.to_numpy() / ROOF_H_MM,
        "t_rom": rom.time_s.to_numpy(), "roof_rom": 100 * rom.roof_displacement_mm.to_numpy() / ROOF_H_MM,
        "peak_ref": 100 * ref_from_g.abs().max().to_numpy() / STOREY_H_MM,
        "peak_rom": 100 * rom[cols_rom].abs().max().to_numpy() / STOREY_H_MM,
    }


def load_ida(path, bad_col, gm_id=None):
    """One model's IDA table for one record, split into completed levels and the last (bad) level.

    PURPOSE:     Data of panel (c).
    INPUTS:      path - ida_summary.csv; bad_col - 'collapsed' (reference) or 'failed' (ROM);
                 gm_id - record label to keep, or None when the table holds one record.
    PROCESS:     A level is bad if not 'completed' or bad_col is True.
    OUTPUTS:     (ok, stop_sa): ok - DataFrame of completed levels sorted by Sa;
                 stop_sa - Sa (g) of the first bad level, or None.
    ASSUMPTIONS: At most one bad level, the last.
    """
    d = pd.read_csv(path)
    if gm_id is not None:
        d = d[d.gm_id == gm_id]
    d = d.sort_values("sa_target_g")
    bad = (d.status != "completed") | d[bad_col].astype(bool)
    stop = d.sa_target_g[bad].min() if bad.any() else None
    return d[~bad], stop


def main(record):
    """Draw and save the three-panel figure of one record.

    PURPOSE:     Slide figure for the single-record comparison.
    INPUTS:      record - key of RECORDS ('elcentro' or 'duzce').
    PROCESS:     load_time_histories, load_ida for both models; draw (a) roof history,
                 (b) peak drift profile, (c) IDA curves with stop / collapse lines.
    OUTPUTS:     <record>_comparison.png / .svg in OUT; prints the key numbers.
    ASSUMPTIONS: Error = ROM / reference - 1.
    """
    cfg = RECORDS[record]
    th = load_time_histories(cfg)
    ref_ok, ref_stop = load_ida(cfg["ref_ida"], "collapsed", cfg["gm_id"])
    rom_ok, rom_stop = load_ida(cfg["rom_ida"], "failed", cfg["gm_id"])
    err = 100 * (th["peak_rom"] / th["peak_ref"] - 1)
    print("scale 1 peak drift error by storey (%):", err.round(1).tolist())
    print("ROM stop", rom_stop, "g; reference collapse", ref_stop, "g")
    common = rom_ok.merge(ref_ok, on="sa_target_g", suffixes=("_r", "_f"))
    e_ida = 100 * (common.midr_pct_r / common.midr_pct_f - 1)
    print("IDA MIDR error (%):", dict(zip(common.sa_target_g, e_ida.round(1))))
    print("mean |err|", round(e_ida.abs().mean(), 1), "%")

    plt.rcParams.update({"font.size": 13, "axes.titlesize": 15, "axes.labelsize": 14,
                         "axes.titlelocation": "left"})
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(14, 4.9), gridspec_kw={"width_ratios": [1.7, 0.75, 1.15]})

    a.plot(th["t_ref"], th["roof_ref"], color=REF_C, lw=1.3, label="Reference (OpenSees)")
    a.plot(th["t_rom"], th["roof_rom"], color=ROM_C, lw=1.3, ls="--", label="ROM (Python)")
    a.set_xlabel("Time (s)"); a.set_ylabel("Roof drift (%)")
    a.set_title(f"(a) Roof drift, {cfg['name']} at scale 1")
    a.set_xlim(0, th["t_ref"][-1])
    a.legend(loc="lower right", frameon=False, fontsize=12)

    storeys = np.arange(1, 6)
    b.plot(th["peak_ref"], storeys, "-o", color=REF_C, lw=2, label="Reference")
    b.plot(th["peak_rom"], storeys, "--s", color=ROM_C, lw=2, label="ROM")
    b.set_yticks(storeys); b.set_ylim(0.6, 5.4)
    b.set_xlim(0, max(th["peak_ref"].max(), th["peak_rom"].max()) * 1.25)
    b.set_xlabel("Peak drift (%)"); b.set_ylabel("Storey")
    b.set_title("(b) Peak storey drift")

    c.plot(ref_ok.midr_pct, ref_ok.sa_target_g, "-o", color=REF_C, ms=4, lw=2, label="Reference")
    c.plot(rom_ok.midr_pct, rom_ok.sa_target_g, "--o", color=ROM_C, ms=4, lw=2, label="ROM")
    if ref_stop is not None:
        c.axhline(ref_stop, color=REF_C, lw=1, ls=":")
        c.text(0.3, ref_stop + 0.02, f"reference collapse {ref_stop:.2f} g", fontsize=11, color=REF_C)
    if rom_stop is not None:
        c.axhline(rom_stop, color=ROM_C, lw=1, ls=":")
        c.text(0.3, rom_stop + 0.02, f"ROM stop {rom_stop:.2f} g", fontsize=11, color=ROM_C)
    c.set_xlabel("MIDR (%)"); c.set_ylabel(r"$S_a(T_1)$ (g)")
    c.set_title("(c) IDA curve")
    c.set_xlim(0, 10)
    c.set_ylim(0, max(x for x in (ref_stop, rom_stop, 0.5) if x is not None) + 0.15)
    c.legend(loc="lower right", frameon=False, fontsize=12)

    # INPUT:      the three panels
    # OPERATION:  shared light styling of one panel
    # OUTPUT:     styled axes
    # STOPS WHEN: all panels are styled
    for ax in (a, b, c):
        ax.grid(True, color="#e3e2dc", lw=0.6)  # main update: grid
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    a.axhline(0, color="#b5b4ad", lw=0.8)
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    # INPUT:      file suffixes
    # OPERATION:  save one format
    # OUTPUT:     image file in OUT
    # STOPS WHEN: both formats are written
    for ext in ("png", "svg"):
        fig.savefig(OUT / f"{record}_comparison.{ext}", dpi=200)  # main update: file
    print(OUT / f"{record}_comparison.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--record", choices=sorted(RECORDS), default="elcentro")
    main(parser.parse_args().record)
