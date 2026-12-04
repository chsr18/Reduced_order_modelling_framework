"""Two-panel slide figure: height-pattern vs storey-targeted storey backbones of ID2433.

Writes deliverables/presentation/backbones_height_vs_targeted.png (and .svg) for the
CE4050 presentation slide on backbone extraction.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SETS = ROOT / "model_and_hysteresis_simulink" / "input_data_sets"
OUT = ROOT / "deliverables" / "presentation"
STOREY_HEIGHT_MM = {1: 4500.0, 2: 3900.0, 3: 3900.0, 4: 3900.0, 5: 3900.0}
COLOURS = {1: "#1f5fa8", 2: "#d9622b", 3: "#2a9d6f", 4: "#c9a227", 5: "#b5508f"}


def load_set(name):
    """Load one backbone set as drift-ratio curves.

    PURPOSE:     Read the envelope and yield points of a backbone set.
    INPUTS:      name - str, folder in input_data_sets/ (e.g. 'storey_targeted_patterns').
    PROCESS:     Read envelope_points_all_roof_drifts.csv and yield_points.csv; convert
                 inter-storey displacement (mm) to drift ratio (%) = 100 * disp / h_storey.
    OUTPUTS:     env - DataFrame with columns story, drift_pct, force_kN (sorted by drift);
                 yld - DataFrame with columns story, drift_pct, force_kN (two rows per storey).
    ASSUMPTIONS: Storey heights are centre-line heights 4500 mm (storey 1) and 3900 mm
                 (storeys 2-5); displacements are measured from the gravity state.
    """
    env = pd.read_csv(SETS / name / "envelope_points_all_roof_drifts.csv")
    yld = pd.read_csv(SETS / name / "yield_points.csv")
    h_env = env["story"].map(STOREY_HEIGHT_MM)
    h_yld = yld["story"].map(STOREY_HEIGHT_MM)
    # Vectorised loop over all envelope rows:
    # INPUT:      env interstory displacement (mm), h_env (mm)
    # OPERATION:  drift ratio of each row in percent
    # OUTPUT:     env["drift_pct"] (%), one value per row
    # STOPS WHEN: every row is converted
    env = env.assign(drift_pct=100 * env["interstory_disp_rel_gravity_mm"] / h_env,
                     force_kN=env["story_restoring_force"])
    # Vectorised loop over the yield rows:
    # INPUT:      dy_mm (mm), h_yld (mm)
    # OPERATION:  yield drift ratio in percent
    # OUTPUT:     yld["drift_pct"] (%)
    # STOPS WHEN: every row is converted
    yld = yld.assign(drift_pct=100 * yld["dy_mm"] / h_yld,
                     force_kN=yld["force_on_history_at_dy_kN"])
    return env.sort_values(["story", "drift_pct"]), yld


def draw_panel(ax, env, yld, title):
    """Draw the five storey backbones of one set on one axis.

    PURPOSE:     Plot force against drift ratio for storeys 1-5 with their yield points.
    INPUTS:      ax - matplotlib Axes; env, yld - DataFrames from load_set; title - str.
    PROCESS:     One line per storey through its envelope points (negative and positive
                 branches joined through the origin), a hollow marker at each yield point.
    OUTPUTS:     None; draws on ax.
    ASSUMPTIONS: Envelope points of each storey are already sorted by drift.
    """
    # INPUT:      env, yld - all storeys; COLOURS - storey colour map
    # OPERATION:  plot one storey's backbone and yield points
    # OUTPUT:     two artists per storey on ax
    # STOPS WHEN: storey 5 is drawn
    for s in range(1, 6):
        e = env[env["story"] == s]
        y = yld[yld["story"] == s]
        ax.plot(e["drift_pct"], e["force_kN"], "-o", ms=3, lw=1.8,
                color=COLOURS[s], label=f"Storey {s}")  # main update: storey curve
        ax.plot(y["drift_pct"], y["force_kN"], "o", ms=7, mfc="white",
                mec=COLOURS[s], mew=1.5)
    ax.axhline(0, color="0.6", lw=0.8)
    ax.axvline(0, color="0.6", lw=0.8)
    ax.set_title(title, fontsize=17, fontweight="bold", loc="left")
    ax.set_xlabel("Inter-storey drift ratio (%)", fontsize=15)
    ax.tick_params(labelsize=13)
    ax.set_xlim(-8.5, 8.5)
    ax.set_ylim(-2500, 2500)
    ax.grid(alpha=0.3)


def main():
    """Build and save the two-panel backbone figure.

    PURPOSE:     Produce the slide figure comparing the two backbone sets.
    INPUTS:      None (reads input_data_sets/height_cyclic_only and storey_targeted_patterns).
    PROCESS:     load_set for each set, draw_panel on a shared-y 1x2 layout, save PNG and SVG.
    OUTPUTS:     deliverables/presentation/backbones_height_vs_targeted.png and .svg.
    ASSUMPTIONS: Both sets use the same storey numbering and units (mm, kN).
    """
    OUT.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), sharey=True)
    draw_panel(axes[0], *load_set("height_cyclic_only"),
               "(a) Height-based pattern")
    draw_panel(axes[1], *load_set("storey_targeted_patterns"),
               "(b) Storey-targeted patterns")
    axes[0].set_ylabel("Storey restoring force (kN)", fontsize=15)
    axes[1].legend(loc="lower right", fontsize=13, frameon=False)
    axes[1].plot([], [], "o", ms=7, mfc="white", mec="0.3", label="Yield point")
    axes[1].legend(loc="lower right", fontsize=13, frameon=False)
    fig.tight_layout()
    # INPUT:      fig; file suffixes
    # OPERATION:  save the figure in one format
    # OUTPUT:     image file in OUT
    # STOPS WHEN: both formats are written
    for ext in ("png", "svg"):
        fig.savefig(OUT / f"backbones_height_vs_targeted.{ext}", dpi=200)  # main update: file
    print(OUT / "backbones_height_vs_targeted.png")


if __name__ == "__main__":
    main()
