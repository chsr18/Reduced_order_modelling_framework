"""Compare the ROM hysteresis law with the frame model on the cyclic-pushover paths.

Reads the replay files written by
replay_and_tests/replay_cyclic_pushover_hysteresis_ID2433.m (frame-model drift
history of each storey, frame-model force and ROM force at every step) and
writes, in the same folder:

  hysteresis_loops_overlay.png   force-drift loops, full path and up to 2 % drift
  cumulative_energy.png          dissipated energy along the path
  energy_ratio_by_level.png      E_ROM / E_frame for each cyclic amplitude level
  unloading_stiffness.png        frame-model unloading stiffness vs ductility,
                                 with a fitted Takeda-type degradation curve
  energy_by_level.csv            per storey and level: energies, ratio, force error
  unloading_points.csv           every post-yield reversal: d, F, unloading stiffness
  replay_metrics.json            per-storey totals and the fitted Takeda alpha

    python plot_hysteresis_replay_ID2433.py [replay_folder]
"""

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_FOLDER = (ROOT / "results" / "simulink" / "diagnostics"
                  / "hysteresis_replay_storey_targeted_patterns")
YIELD_FILE = (ROOT / "model_and_hysteresis_simulink" / "input_data_sets"
              / "storey_targeted_patterns" / "yield_points.csv")

FRAME_COLOR = "#2a78d6"   # categorical slot 1: frame model (reference)
ROM_COLOR = "#eb6834"     # categorical slot 2: ROM law
STOREY_COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]
STOREY_MARKERS = ["o", "s", "^", "D", "v"]
ZOOM_LEVEL = 0.02         # earthquake runs reach about 1-2 % storey drift


def cumulative_energy(d, F):
    """
    PURPOSE:     Dissipated (hysteretic) energy accumulated along a force-drift path.
    INPUTS:      d - storey drift, mm, 1-D array (n,)
                 F - storey restoring force at the same steps, kN, 1-D array (n,)
    PROCESS:     Trapezoidal work increments dW_k = 0.5*(F_k + F_(k-1))*(d_k - d_(k-1)),
                 summed cumulatively; the stored elastic part is not removed.
    OUTPUTS:     (dW, W) - increments and running sum, kN*mm (= J), arrays (n,);
                 dW[0] = 0.
    ASSUMPTIONS: Steps are in path order. Over complete cycles the elastic part
                 cancels, so W at the end of each cycle is the dissipated energy.
    """
    dW = np.zeros_like(d)
    # INPUT:      d, F (n,)
    # OPERATION:  trapezoidal work over each step, vectorised over k = 1..n-1
    # OUTPUT:     dW (n,), kN*mm
    # STOPS WHEN: all n-1 steps are processed
    dW[1:] = 0.5 * (F[1:] + F[:-1]) * np.diff(d)  # main update: work increments
    return dW, np.cumsum(dW)


def unloading_points(df, force_col, dy_pos, dy_neg):
    """
    PURPOSE:     Secant unloading stiffness at every post-yield reversal of a path.
    INPUTS:      df       - replay table with target_story_drift, drift_mm and force_col
                 force_col - 'F_ref_kN' or 'F_rom_kN'
                 dy_pos, dy_neg - yield drifts of this storey, mm (dy_neg < 0)
    PROCESS:     1) A reversal is the last row of each target group (the target
                    sign flips on the next row).
                 2) Keep reversals beyond yield in their direction.
                 3) Walk forward to the first sign change of the force and
                    interpolate the zero-force drift d0.
                 4) k_u = F_rev / (d_rev - d0)  (secant from reversal to zero force).
    OUTPUTS:     DataFrame: target, d_rev (mm), F_rev (kN), d0 (mm), k_u (kN/mm),
                 ductility mu = |d_rev| / |dy| (-).
    ASSUMPTIONS: The secant to zero force averages any curvature of the
                 unloading branch. A reversal whose force never changes sign is skipped.
    """
    d = df["drift_mm"].to_numpy()
    F = df[force_col].to_numpy()
    target = df["target_story_drift"].to_numpy()
    ends = np.flatnonzero(np.sign(target[1:]) != np.sign(target[:-1]))
    rows = []
    # INPUT:      ends - row indices of path reversals
    # OPERATION:  find the zero-force point after one post-yield reversal
    # OUTPUT:     rows - one record per usable reversal
    # STOPS WHEN: every reversal is checked
    for i in ends:
        dy = dy_pos if d[i] > 0 else dy_neg
        if abs(d[i]) < abs(dy) or F[i] * d[i] <= 0:
            continue
        after = np.flatnonzero(np.sign(F[i + 1:]) != np.sign(F[i]))
        if after.size == 0:
            continue
        j = i + 1 + after[0]
        # Linear interpolation between rows j-1 and j for F = 0.
        d0 = d[j - 1] - F[j - 1] * (d[j] - d[j - 1]) / (F[j] - F[j - 1])
        rows.append({"target": target[i], "d_rev": d[i], "F_rev": F[i], "d0": d0,
                     "k_u": F[i] / (d[i] - d0), "mu": abs(d[i] / dy)})  # main update: one reversal
    return pd.DataFrame(rows)


def fit_takeda_alpha(points, k0):
    """
    PURPOSE:     Fit the Takeda unloading-degradation exponent to measured reversals.
    INPUTS:      points - DataFrame from unloading_points (k_u kN/mm, mu -)
                 k0     - initial (ROM) unloading stiffness, kN/mm
    PROCESS:     Least squares through the origin on log(k_u/k0) = -alpha*log(mu),
                 i.e. k_u = k0 * mu^(-alpha)  (Takeda et al. 1970, Otani 1981).
    OUTPUTS:     alpha (-), float; NaN when no reversal has mu > 1.
    ASSUMPTIONS: Uses reversals with mu > 1 only; both directions pooled.
    """
    p = points[points["mu"] > 1.0]
    if p.empty:
        return float("nan")
    x = np.log(p["mu"].to_numpy())
    y = np.log(p["k_u"].to_numpy() / k0)
    return float(-(x @ y) / (x @ x))


def level_table(df, s):
    """
    PURPOSE:     Energy and force error of one storey for each cyclic amplitude level.
    INPUTS:      df - replay table with dW_ref, dW_rom columns (kN*mm) and forces (kN)
                 s  - storey number (1-5)
    PROCESS:     Group rows by |target_story_drift|; sum the work increments
                 (each step belongs to the level of its target) and take the
                 RMS force difference normalised by the largest frame force.
    OUTPUTS:     DataFrame: storey, level (%), E_frame, E_rom (kN*mm), ratio (-),
                 force_rms_error_pct (% of max |F_frame| on the whole path).
    ASSUMPTIONS: Three cycles per level, as in the protocol; the last level of a
                 truncated history is partial.
    """
    Fmax = df["F_ref_kN"].abs().max()
    g = df.assign(level=df["target_story_drift"].abs().round(5)).groupby("level")
    out = pd.DataFrame({
        "E_frame_kNmm": g["dW_ref"].sum(),
        "E_rom_kNmm": g["dW_rom"].sum(),
        "force_rms_error_pct": g.apply(
            lambda x: 100 * np.sqrt(np.mean((x["F_rom_kN"] - x["F_ref_kN"]) ** 2)) / Fmax,
            include_groups=False),
    }).reset_index()
    out["ratio"] = out["E_rom_kNmm"] / out["E_frame_kNmm"]
    out.insert(0, "storey", s)
    out["level_pct"] = 100 * out.pop("level")
    return out


def style(ax):
    """
    PURPOSE:     Recessive grid and spines shared by every panel.
    INPUTS:      ax - matplotlib Axes
    PROCESS:     Light grid behind the data, top/right spines removed.
    OUTPUTS:     None (modifies ax).
    ASSUMPTIONS: None.
    """
    ax.grid(True, color="#e3e2dc", linewidth=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def main(folder):
    """
    PURPOSE:     Build every comparison figure and table for one replay folder.
    INPUTS:      folder - Path holding replay_story1..5.csv
    PROCESS:     For each storey: energy along the path, energy per level,
                 unloading stiffness at reversals and Takeda fit; then the four
                 figures, two CSV tables and replay_metrics.json.
    OUTPUTS:     Files listed in the module docstring; returns the metrics dict.
    ASSUMPTIONS: yield_points.csv of storey_targeted_patterns matches the
                 backbone used for the replay.
    """
    yields = pd.read_csv(YIELD_FILE)
    data, levels, unload, metrics = {}, [], [], {}
    # INPUT:      replay_story<s>.csv, yield_points.csv
    # OPERATION:  energies, level table and unloading stiffness of storey s
    # OUTPUT:     data[s], levels, unload, metrics[s]
    # STOPS WHEN: s = 5 is done
    for s in range(1, 6):
        df = pd.read_csv(folder / f"replay_story{s}.csv")
        df["dW_ref"], df["W_ref"] = cumulative_energy(df["drift_mm"].to_numpy(),
                                                      df["F_ref_kN"].to_numpy())
        df["dW_rom"], df["W_rom"] = cumulative_energy(df["drift_mm"].to_numpy(),
                                                      df["F_rom_kN"].to_numpy())
        y = yields[yields["story"] == s].set_index("direction")
        dy_pos, dy_neg = y.loc["positive", "dy_mm"], y.loc["negative", "dy_mm"]
        k0 = float(y["kUnload_kN_per_mm"].iloc[0])
        pts = unloading_points(df, "F_ref_kN", dy_pos, dy_neg).assign(storey=s, k0=k0)
        alpha = fit_takeda_alpha(pts, k0)
        lv = level_table(df, s)
        zoom = df["target_story_drift"].abs() <= ZOOM_LEVEL + 1e-9
        metrics[s] = {
            "k0_kN_per_mm": k0, "dy_pos_mm": dy_pos, "dy_neg_mm": dy_neg,
            "takeda_alpha": alpha,
            "max_drift_replayed_mm": float(df["drift_mm"].abs().max()),
            "E_frame_total_kNmm": float(df["W_ref"].iloc[-1]),
            "E_rom_total_kNmm": float(df["W_rom"].iloc[-1]),
            "energy_ratio_total": float(df["W_rom"].iloc[-1] / df["W_ref"].iloc[-1]),
            "energy_ratio_up_to_2pct": float(df.loc[zoom, "dW_rom"].sum()
                                             / df.loc[zoom, "dW_ref"].sum()),
        }
        data[s], levels, unload = df, levels + [lv], unload + [pts]
    levels = pd.concat(levels, ignore_index=True)
    unload = pd.concat(unload, ignore_index=True)
    levels.to_csv(folder / "energy_by_level.csv", index=False)
    unload.to_csv(folder / "unloading_points.csv", index=False)

    # --- Figure 1: loops, full path (left) and up to 2 % drift (right) ---
    fig, axes = plt.subplots(5, 2, figsize=(13, 20))
    # INPUT:      data[s] - replay table of storey s
    # OPERATION:  overlay frame and ROM loops in two panels
    # OUTPUT:     row s-1 of axes
    # STOPS WHEN: s = 5 is drawn
    for s in range(1, 6):
        df = data[s]
        zoom = df["target_story_drift"].abs() <= ZOOM_LEVEL + 1e-9
        for ax, part, title in ((axes[s - 1, 0], df, "full path"),
                                (axes[s - 1, 1], df[zoom], "up to 2 % storey drift")):
            ax.plot(part["drift_mm"], part["F_ref_kN"], color=FRAME_COLOR, lw=1.0,
                    label="Frame model (OpenSees)")
            ax.plot(part["drift_mm"], part["F_rom_kN"], color=ROM_COLOR, lw=1.0,
                    ls="--", label="ROM peak-oriented law")
            ax.set_title(f"Storey {s}: {title}", fontsize=11, loc="left")
            ax.set_xlabel("Interstorey drift (mm)")
            ax.set_ylabel("Storey shear (kN)")
            style(ax)
    axes[0, 0].legend(loc="upper left", frameon=False)
    fig.suptitle("ROM hysteresis law driven by the frame-model cyclic-pushover drifts",
                 fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    fig.savefig(folder / "hysteresis_loops_overlay.png", dpi=150)
    plt.close(fig)

    # --- Figure 2: cumulative dissipated energy along the path ---
    fig, axes = plt.subplots(5, 1, figsize=(11, 16), sharex=False)
    # INPUT:      data[s]
    # OPERATION:  plot W_ref and W_rom against the step count, mark the 2 % end
    # OUTPUT:     axes[s-1]
    # STOPS WHEN: s = 5 is drawn
    for s in range(1, 6):
        df, ax = data[s], axes[s - 1]
        step = np.arange(len(df))
        ax.plot(step, df["W_ref"] / 1e3, color=FRAME_COLOR, lw=1.6, label="Frame model")
        ax.plot(step, df["W_rom"] / 1e3, color=ROM_COLOR, lw=1.6, ls="--", label="ROM")
        end2 = np.flatnonzero(df["target_story_drift"].abs() <= ZOOM_LEVEL + 1e-9)[-1]
        ax.axvline(end2, color="#8a897f", lw=0.8, ls=":")
        ax.text(end2, ax.get_ylim()[1] * 0.92, " end of 2 % cycles", color="#5f5e57",
                fontsize=9)
        ax.set_title(f"Storey {s}   total ROM/frame = "
                     f"{metrics[s]['energy_ratio_total']:.2f},   up to 2 %: "
                     f"{metrics[s]['energy_ratio_up_to_2pct']:.2f}", fontsize=11, loc="left")
        ax.set_ylabel("Dissipated energy (kJ)")
        style(ax)
    axes[-1].set_xlabel("Analysis step along the cyclic protocol")
    axes[0].legend(loc="upper left", frameon=False)
    fig.tight_layout()
    fig.savefig(folder / "cumulative_energy.png", dpi=150)
    plt.close(fig)

    # --- Figure 3: energy ratio per amplitude level ---
    fig, ax = plt.subplots(figsize=(10, 5.5))
    ax.axhspan(0.85, 1.15, color="#f0efec", zorder=0)
    ax.axhline(1.0, color="#8a897f", lw=0.8)
    # INPUT:      levels - per-level energy table
    # OPERATION:  one line of E_ROM/E_frame against amplitude for storey s
    # OUTPUT:     line s on ax
    # STOPS WHEN: s = 5 is drawn
    for s in range(1, 6):
        lv = levels[(levels["storey"] == s) & (levels["E_frame_kNmm"] > 1.0)]
        ax.plot(lv["level_pct"], lv["ratio"], color=STOREY_COLORS[s - 1], lw=2,
                marker=STOREY_MARKERS[s - 1], ms=8, label=f"Storey {s}")
    ax.set_xscale("log")
    ticks = sorted(levels["level_pct"].unique())
    ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
    ax.set_xlabel("Cyclic amplitude level, storey drift (%)  [3 cycles each]")
    ax.set_ylabel("E_ROM / E_frame  (-)")
    ax.set_title("Dissipated energy per amplitude level (shaded: ±15 %)", loc="left")
    ax.legend(frameon=False, ncol=5, loc="upper center", bbox_to_anchor=(0.5, -0.14))
    style(ax)
    fig.tight_layout()
    fig.savefig(folder / "energy_ratio_by_level.png", dpi=150)
    plt.close(fig)

    # --- Figure 4: unloading stiffness vs ductility with Takeda fits ---
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.axhline(1.0, color=ROM_COLOR, lw=1.5, ls="--", label="ROM (k_u = k0)")
    mu = np.linspace(1, unload["mu"].max(), 100)
    # INPUT:      unload - frame-model reversals; metrics[s]['takeda_alpha']
    # OPERATION:  scatter k_u/k0 vs mu for storey s and draw its fitted curve
    # OUTPUT:     points and curve of storey s on ax
    # STOPS WHEN: s = 5 is drawn
    for s in range(1, 6):
        p = unload[unload["storey"] == s]
        a = metrics[s]["takeda_alpha"]
        ax.scatter(p["mu"], p["k_u"] / p["k0"], color=STOREY_COLORS[s - 1],
                   marker=STOREY_MARKERS[s - 1], s=40, edgecolor="white", linewidth=1,
                   label=f"Storey {s}  (alpha = {a:.2f})", zorder=3)
        ax.plot(mu, mu ** (-a), color=STOREY_COLORS[s - 1], lw=1.2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Ductility at reversal  mu = |d_rev| / |d_y|  (-)")
    ax.set_ylabel("Frame-model unloading stiffness  k_u / k0  (-)")
    ax.set_title("Unloading stiffness: frame model vs ROM; lines k_u = k0·mu^(-alpha)",
                 loc="left")
    ax.legend(frameon=False, fontsize=9)
    style(ax)
    fig.tight_layout()
    fig.savefig(folder / "unloading_stiffness.png", dpi=150)
    plt.close(fig)

    (folder / "replay_metrics.json").write_text(json.dumps(metrics, indent=2))
    return metrics


if __name__ == "__main__":
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_FOLDER
    print(json.dumps(main(target), indent=2))
