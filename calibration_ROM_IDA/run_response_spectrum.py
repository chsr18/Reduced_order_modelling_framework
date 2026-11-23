"""Elastic response spectrum (Sa vs T) of a .AT2 ground motion -- single self-contained script.

Drop records into GM_DIR (the project's shared Building ID2433/ground_motions/) and run:
    python run_response_spectrum.py
Every horizontal .AT2 / .at2 file in GM_DIR is picked up (list_records); vertical
components (names ending -UP, -V, DWN or VER, as PEER NGA-West2 names them) are skipped.
Set GM_FILES to a list of paths instead to run only those files.
Each file is treated as an independent record (each horizontal component run
separately on the planar model, FEMA P695 practice). A summary of Sa(TARGET_T) for all records
is written to OUTDIR/Sa_summary_zeta<ZETA>.csv.

Works with any PEER-style .AT2 file (acceleration in g): the line containing NPTS and DT
marks the start of the data, so the number of header lines does not matter.
SDOF:  m*u'' + c*u' + k*u = -m*ag(t),  with k = m*(2*pi/T)^2 and c = 2*zeta*m*wn.
Solved with Duhamel's integral evaluated exactly for piecewise-linear ag(t) (Chopra Sec. 5.2).
"""

import re
from pathlib import Path

import numpy as np

# ============================== INPUTS ==============================
GM_DIR = Path(__file__).resolve().parents[1] / "ground_motions"   # shared record folder of the project
GM_FILES = None                           # None: every horizontal .AT2 in GM_DIR; or a list of paths
ZETA = 0.05                               # damping ratio
MASS = 1.0                                # SDOF mass; k = m*(2*pi/T)^2
T_MIN, T_MAX, DT_T = 0.1, 4.0, 0.1        # period grid [s]
TARGET_T = [1.84]                         # period(s) at which to report Sa [s]
FREE_VIB = 0.0                            # seconds of free vibration appended after the record
OUTDIR = "results_response_spectrum"
# ====================================================================

G = 9.81  # m/s^2
HERE = Path(__file__).resolve().parent

_NPTS_RE = re.compile(r"NPTS\s*=?\s*(\d+)", re.IGNORECASE)
_DT_RE = re.compile(r"DT\s*=?\s*([-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?)", re.IGNORECASE)
# Matches numbers even when fixed-width fields run together, e.g. "0.00630-0.00364"
_FLOAT_RE = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[Ee][-+]?\d+)?")
# Vertical-component name endings used by PEER NGA-West2 (e.g. RSN953_NORTHR_MUL-UP,
# RSN1244_CHICHI_CHY101-V, RSN169_IMPVALL.H_H-DLTDWN, RSN1787_HECTOR_HECVER)
_VERTICAL_RE = re.compile(r"(-UP|-V|DWN|VER)$", re.IGNORECASE)


def is_vertical(path):
    """
    PURPOSE:     Tell whether a record file is a vertical component.
    INPUTS:      path - str or Path of a record file.
    PROCESS:     match the file stem's ending against -UP, -V, DWN or VER
                 (PEER NGA-West2 naming), case-insensitive.
    OUTPUTS:     bool, True for a vertical component.
    ASSUMPTIONS: PEER naming; a horizontal component whose name happens to end in
                 one of these strings would be skipped (none in the FEMA P695 sets).
    """
    return bool(_VERTICAL_RE.search(Path(path).stem))


def list_records(folder):
    """
    PURPOSE:     List every horizontal ground-motion record in a folder.
    INPUTS:      folder - str or Path of the folder (not searched recursively).
    PROCESS:     keep files whose extension is .at2 in any case (one entry per file,
                 so Windows' case-insensitive matching cannot list a file twice);
                 drop vertical components (is_vertical); sort by name.
    OUTPUTS:     list of Path, sorted by file name; empty if the folder has no records.
    ASSUMPTIONS: acceleration files are .AT2 (velocity .VT2 and displacement .DT2
                 are ignored); sub-folders are ignored.
    """
    folder = Path(folder)
    # INPUT:      entries of folder (files and sub-folders)
    # OPERATION:  keep one entry if it is a horizontal .AT2 file
    # OUTPUT:     list of Path, sorted by name
    # STOPS WHEN: every entry has been checked
    return sorted((p for p in folder.iterdir()
                   if p.is_file() and p.suffix.lower() == ".at2" and not is_vertical(p)),
                  key=lambda p: p.name.lower())  # main result: horizontal records


# Every IDA record is labelled by its file name without extension, e.g.
# RSN953_NORTHR_MUL009. (Until 2026-11-14 the first four records were labelled
# GM-A1, GM-A2, GM-B1, GM-B2; the Simulink IDA results, results_ida_rom*/, still
# use those labels.)
# Records in a ground-motion folder that are never part of the IDA set.
IDA_EXCLUDE = {"elcentro.at2"}


def ida_record_catalog(folder, t1=1.84, zeta=0.05):
    """Every IDA record in a folder with its label and unscaled Sa(T1).

    PURPOSE:     One record list for both IDA drivers (OpenSees reference and
                 Python ROM), so they run the same records scaled the same way.
    INPUTS:      folder - str or Path holding PEER .AT2 files (acceleration in g);
                 t1     - float, period used for scaling (s), default 1.84;
                 zeta   - float, damping ratio of the scaling spectrum, default 0.05.
    PROCESS:     1) list_records: horizontal .AT2 files sorted by name, minus
                    IDA_EXCLUDE (El Centro);
                 2) label = the file stem, e.g. RSN953_NORTHR_MUL009;
                 3) read_at2 + response_spectrum at t1 (Duhamel's integral, exact
                    for piecewise-linear ag, Chopra Sec. 5.2): Sa = omega^2 Sd in g.
    OUTPUTS:     dict gm_id -> (Path of the record file, unscaled Sa(T1) in g),
                 in file-name order.
    ASSUMPTIONS: No free-vibration tail (same as the Sa summary CSV). Raises
                 FileNotFoundError when the folder holds no IDA record.
    """
    files = [p for p in list_records(folder) if p.name.lower() not in IDA_EXCLUDE]
    if not files:
        raise FileNotFoundError(f"No IDA records (.AT2) found in {folder}")
    catalog = {}
    # INPUT:      files - horizontal .AT2 paths
    # OPERATION:  read one record and compute its Sa(t1)
    # OUTPUT:     catalog[gm_id] = (path, Sa in g)
    # STOPS WHEN: every file has been read
    for path in files:
        _, dt, acc_g = read_at2(path)
        sa_g = float(response_spectrum([t1], acc_g, dt, zeta, 1.0)["PSa_g"][0])
        catalog[path.stem] = (path, sa_g)  # main update: one record
    return catalog


def read_at2(path):
    """Return (name, dt, acc_g) from a .AT2 file. Data ends at the first non-numeric line."""
    path = Path(path)
    lines = path.read_text(errors="ignore").splitlines()

    # INPUT:      lines - text lines of the .AT2 file, list of str
    # OPERATION:  test whether line i contains both "NPTS" and "DT"
    # OUTPUT:     header_idx - index of the first such line (None if absent)
    # STOPS WHEN: the first matching line is found, or all lines are checked
    header_idx = next((i for i, ln in enumerate(lines)
                       if _NPTS_RE.search(ln) and _DT_RE.search(ln)), None)  # main result: header line index
    if header_idx is None:
        raise ValueError(f"{path}: could not find a line with NPTS and DT")

    npts = int(_NPTS_RE.search(lines[header_idx]).group(1))
    dt = float(_DT_RE.search(lines[header_idx]).group(1).replace("D", "E").replace("d", "e"))

    values = []
    # INPUT:      lines after the NPTS/DT header line, list of str
    # OPERATION:  extract all numbers on one data line (blank lines skipped)
    # OUTPUT:     values - ground acceleration samples, g, list of float (grows each line)
    # STOPS WHEN: a line contains non-numeric text (end of data) or the file ends
    for line in lines[header_idx + 1:]:
        stripped = line.strip()
        if not stripped:
            continue
        nums = _FLOAT_RE.findall(stripped)
        if not nums or re.sub(r"[\d.Ee+\-\s]", "", stripped):
            break
        # INPUT:      nums - numeric strings on this line
        # OPERATION:  convert one string to float
        # OUTPUT:     appended to values, g
        # STOPS WHEN: all strings on the line are converted
        values.extend(float(v) for v in nums)  # main update: append this line's samples

    acc = np.asarray(values, dtype=float)
    if acc.size < npts:
        raise ValueError(f"{path}: header says NPTS={npts} but only {acc.size} values were read")
    return path.stem, dt, acc[:npts]


def solve_sdof(T, zeta, m, ag, dt):
    """Linear SDOF response by Duhamel's integral, evaluated exactly for ag(t) varying linearly
    between samples (Nigam & Jennings 1969; Chopra Sec. 5.2). Vectorised over the periods T.

    T: periods [s], shape (n_periods,); ag: ground acceleration [m/s^2], shape (n_steps,).
    Returns u [m] and a_total [m/s^2], each shape (n_steps, n_periods).
    """
    if not 0.0 <= zeta < 1.0:
        raise ValueError("solver requires 0 <= zeta < 1")
    z = zeta
    # Vectorised over T (replaces a loop over periods): every quantity below has shape (n_periods,)
    # INPUT:      T - periods, s, shape (n_periods,)
    # OPERATION:  per period, compute wn, k, wd and the step coefficients A..D, Ap..Dp
    # OUTPUT:     coefficient arrays, shape (n_periods,)
    # STOPS WHEN: all periods are evaluated (single numpy pass)
    wn = 2 * np.pi / T
    k = m * wn**2
    sq = np.sqrt(1 - z**2)
    wd = wn * sq
    e, s, co = np.exp(-z * wn * dt), np.sin(wd * dt), np.cos(wd * dt)

    A = e * (z / sq * s + co)
    B = e * (s / wd)
    C = (1 / k) * (2 * z / (wn * dt)
                   + e * (((1 - 2 * z**2) / (wd * dt) - z / sq) * s - (1 + 2 * z / (wn * dt)) * co))
    D = (1 / k) * (1 - 2 * z / (wn * dt) + e * ((2 * z**2 - 1) / (wd * dt) * s + 2 * z / (wn * dt) * co))
    Ap = -e * (wn / sq * s)
    Bp = e * (co - z / sq * s)
    Cp = (1 / k) * (-1 / dt + e * ((wn / sq + z / (dt * sq)) * s + co / dt))
    Dp = (1 / (k * dt)) * (1 - e * (z / sq * s + co))

    p = -m * ag  # effective earthquake force [N], shape (n_steps,)
    u = np.zeros((ag.size, T.size))
    v = np.zeros_like(u)
    # INPUT:      u[i], v[i] - displacement [m] / velocity [m/s] at step i, shape (n_periods,)
    #             p[i], p[i+1] - effective force [N] at steps i and i+1 (scalars)
    # OPERATION:  advance all periods one time step with the exact recurrence
    # OUTPUT:     u[i+1], v[i+1], shape (n_periods,); fills u, v of shape (n_steps, n_periods)
    # STOPS WHEN: i reaches n_steps - 2 (last step filled)
    for i in range(ag.size - 1):
        u[i + 1] = A * u[i] + B * v[i] + C * p[i] + D * p[i + 1]  # main update: displacement
        v[i + 1] = Ap * u[i] + Bp * v[i] + Cp * p[i] + Dp * p[i + 1]
    # Vectorised over all steps and periods: absolute acceleration from equilibrium
    # INPUT:      u, v - shape (n_steps, n_periods)
    # OPERATION:  a_total = -(c*v + k*u)/m at each step and period
    # OUTPUT:     a_total [m/s^2], shape (n_steps, n_periods)
    # STOPS WHEN: all entries computed (single numpy pass)
    a_total = -(2 * z * m * wn * v + k * u) / m
    return u, a_total


def response_spectrum(periods, ag_g, dt, zeta, m, free_vib=0.0):
    """Peak SDOF responses for all periods. Returns a dict of arrays, each shape (n_periods,)."""
    T = np.atleast_1d(np.asarray(periods, dtype=float))
    ag = ag_g * G  # g -> m/s^2
    if free_vib > 0:
        ag = np.concatenate([ag, np.zeros(int(np.ceil(free_vib / dt)))])  # zero-excitation tail
    u, a_tot = solve_sdof(T, zeta, m, ag, dt)

    wn = 2 * np.pi / T
    # Vectorised over periods (replaces a loop over columns of u and a_tot)
    # INPUT:      u [m], a_tot [m/s^2], shape (n_steps, n_periods)
    # OPERATION:  per period, take the peak absolute value over time
    # OUTPUT:     sd [m] and peak total acc [m/s^2], shape (n_periods,)
    # STOPS WHEN: all periods are reduced (single numpy pass)
    sd = np.abs(u).max(axis=0)
    return {
        "T": T,
        "k": m * wn**2,
        "Sd": sd,                                     # m
        "PSv": wn * sd,                               # m/s
        "PSa_g": wn**2 * sd / G,                      # pseudo-spectral acceleration [g]
        "Sa_total_g": np.abs(a_tot).max(axis=0) / G,  # peak absolute acceleration [g]
    }


def plot_spectrum(spec, name, pga_g, zeta, path, mark_T=None, mark_Sa=None):
    """Plot PSa and peak total acceleration vs T, mark (mark_T, mark_Sa) and save to path."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(spec["T"], spec["PSa_g"], "-o", ms=3, lw=1.5, label="PSa = ωn²·Sd")
    ax.plot(spec["T"], spec["Sa_total_g"], "--", lw=1, color="gray", label="Peak total acceleration")
    if mark_T is not None:
        ax.plot(mark_T, mark_Sa, "r*", ms=12, zorder=5)
        ax.annotate(f"T = {mark_T:g} s\nSa = {mark_Sa:.4f} g", (mark_T, mark_Sa),
                    textcoords="offset points", xytext=(12, 12), color="r")
    ax.set_xlabel("Period T (s)")
    ax.set_ylabel("Spectral acceleration Sa (g)")
    ax.set_title(f"Elastic response spectrum: {name}  (ζ = {zeta:.0%}, PGA = {pga_g:.3f} g)")
    ax.set_xlim(0, spec["T"].max())
    ax.set_ylim(bottom=0)
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def run_one(gm_file):
    """
    PURPOSE:     Compute, print and save the elastic response spectrum of one .AT2 record,
                 and return its Sa at the target period(s).
    INPUTS:      gm_file - str or Path of a PEER-style .AT2 file, absolute or relative to
                           this script (acceleration in g).
                 Module-level settings used: ZETA, MASS, T_MIN/T_MAX/DT_T, TARGET_T, FREE_VIB, OUTDIR.
    PROCESS:     1) read_at2 -> dt, acc_g;  2) response_spectrum on the period grid
                 T_MIN:DT_T:T_MAX (exact piecewise-linear Duhamel, Chopra Sec. 5.2);
                 3) response_spectrum again at TARGET_T exactly (no interpolation);
                 4) print table, save spectrum_<name>_zeta<ZETA>.csv and .png.
    OUTPUTS:     dict with keys name (str), npts (int), dt (s), duration (s), pga_g (g),
                 and for each target period T: "Sa_T<T>_g" = PSa (g), "Sd_T<T>_m" = Sd (m).
    ASSUMPTIONS: Linear elastic SDOF, 0 <= ZETA < 1. Sa is pseudo-spectral acceleration
                 wn^2*Sd. Record is used as given (unscaled, single component).
    """
    name, dt, acc_g = read_at2(HERE / gm_file)
    pga_g = float(np.abs(acc_g).max())
    print("=" * 72)
    print(f"Ground motion : {name}  (NPTS = {acc_g.size}, dt = {dt} s, "
          f"duration = {acc_g.size * dt:.2f} s, PGA = {pga_g:.4f} g)")
    print(f"SDOF          : m = {MASS}, zeta = {ZETA}")

    n = int(round((T_MAX - T_MIN) / DT_T)) + 1
    periods = np.round(T_MIN + DT_T * np.arange(n), 10)  # T_MIN, T_MIN+DT_T, ..., T_MAX [s]
    spec = response_spectrum(periods, acc_g, dt, ZETA, MASS, FREE_VIB)

    print(f"\n{'T (s)':>6} {'k (N/m)':>11} {'Sd (m)':>10} {'PSa (g)':>9} {'Sa_tot (g)':>10}")
    # INPUT:      spec - spectrum arrays, each shape (n_periods,)
    # OPERATION:  print one row (T, k, Sd, PSa, Sa_total) of the table
    # OUTPUT:     table printed to the console
    # STOPS WHEN: all periods are printed
    for T, k, sd, psa, sat in zip(spec["T"], spec["k"], spec["Sd"], spec["PSa_g"], spec["Sa_total_g"]):
        print(f"{T:6.2f} {k:11.4f} {sd:10.5f} {psa:9.4f} {sat:10.4f}")  # main output: table row

    print()
    row = {"name": name, "npts": acc_g.size, "dt_s": dt, "duration_s": acc_g.size * dt, "pga_g": pga_g}
    tgt = response_spectrum(TARGET_T, acc_g, dt, ZETA, MASS, FREE_VIB) if TARGET_T else None
    if tgt is not None:
        # INPUT:      tgt - responses at TARGET_T, each shape (len(TARGET_T),)
        # OPERATION:  print Sa and Sd for one target period and store them in row
        # OUTPUT:     one console line per target period; row gains Sa_T<T>_g, Sd_T<T>_m
        # STOPS WHEN: all target periods are printed
        for T, k, sd, psa, sat in zip(tgt["T"], tgt["k"], tgt["Sd"], tgt["PSa_g"], tgt["Sa_total_g"]):
            print(f">>> T = {T:g} s  (k = {k:.4f} N/m):  Sa = PSa = {psa:.4f} g"
                  f"   [Sd = {sd:.5f} m, peak total acc = {sat:.4f} g]")
            row[f"Sa_T{T:g}_g"] = psa  # main update: Sa(T1) for the summary
            row[f"Sd_T{T:g}_m"] = sd

    outdir = HERE / OUTDIR
    outdir.mkdir(parents=True, exist_ok=True)
    tag = f"{name}_zeta{ZETA:g}"
    csv_path, png_path = outdir / f"spectrum_{tag}.csv", outdir / f"spectrum_{tag}.png"
    np.savetxt(csv_path, np.column_stack(list(spec.values())), delimiter=",", comments="", fmt="%.6g",
               header="T_s,k_N_per_m,Sd_m,PSv_m_per_s,PSa_g,Sa_total_g")
    plot_spectrum(spec, name, pga_g, ZETA, png_path,
                  mark_T=tgt["T"][0] if tgt is not None else None,
                  mark_Sa=tgt["PSa_g"][0] if tgt is not None else None)
    print(f"\nSaved: {csv_path}\n       {png_path}")
    return row


def main():
    """
    PURPOSE:     Run run_one on every record (GM_FILES, or every horizontal .AT2 in
                 GM_DIR) and write a one-row-per-record summary of Sa(TARGET_T) for
                 later IDA scaling.
    INPUTS:      none (uses module-level GM_DIR, GM_FILES, ZETA, TARGET_T, OUTDIR).
    PROCESS:     1) files = GM_FILES if given, else list_records(GM_DIR);
                 2) call run_one per file, collect the returned dicts, print a summary
                 table, save OUTDIR/Sa_summary_zeta<ZETA>.csv.
    OUTPUTS:     none returned; console summary and CSV file written.
    ASSUMPTIONS: every record is an independent single-component record. Raises
                 FileNotFoundError when no record is found.
    """
    files = GM_FILES if GM_FILES is not None else list_records(HERE / GM_DIR)
    if not files:
        raise FileNotFoundError(f"No .AT2 records found in {HERE / GM_DIR}")
    print(f"{len(files)} records: " + ", ".join(Path(f).stem for f in files))
    # INPUT:      files - list of .AT2 paths (str or Path)
    # OPERATION:  compute and save the spectrum of one record
    # OUTPUT:     rows - list of dicts (one per record) with PGA, Sa(T), Sd(T)
    # STOPS WHEN: every file has been processed
    rows = [run_one(f) for f in files]  # main update: one summary row per record

    keys = list(rows[0].keys())
    print("\n" + "=" * 72 + "\nSUMMARY  (zeta = %g)" % ZETA)
    print(f"{'record':<26} {'PGA (g)':>8} " + " ".join(f"{k:>12}" for k in keys[5:]))
    # INPUT:      rows - list of summary dicts
    # OPERATION:  print one record's PGA and target-period values
    # OUTPUT:     summary table on the console
    # STOPS WHEN: all records are printed
    for r in rows:
        print(f"{r['name']:<26} {r['pga_g']:8.4f} "
              + " ".join(f"{r[k]:12.5f}" for k in keys[5:]))  # main output: summary row

    summary_path = HERE / OUTDIR / f"Sa_summary_zeta{ZETA:g}.csv"
    # INPUT:      rows - list of summary dicts
    # OPERATION:  format one record as a CSV line
    # OUTPUT:     lines - list of str, one per record
    # STOPS WHEN: all records are formatted
    lines = [",".join(str(r[k]) if k == "name" else f"{r[k]:.6g}" for k in keys) for r in rows]  # main update: CSV line
    summary_path.write_text(",".join(keys) + "\n" + "\n".join(lines) + "\n")
    print(f"\nSaved summary: {summary_path}")


if __name__ == "__main__":
    main()
