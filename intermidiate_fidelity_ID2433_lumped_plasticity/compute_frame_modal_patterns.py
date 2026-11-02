"""Story load patterns from the OpenSees frame model's own modes.

Every storey-targeted backbone run uses these patterns
(STORY_MODAL_PATTERN_SETS["frame"] in backbone_extraction_main.py). They come
from an SRSS-conditioned combination of the frame model's eigenvectors and
nodal masses:

  F_n  = Gamma_n * Sa(T_n) * (m_x * phi_x,n summed over each floor)
  V_kn = sum of F_n over the floors at and above the top of story k
  w_n  = V_kn / sqrt(sum_n V_kn^2)        (SRSS share, sign kept)
  pattern_k = sum_n w_n * F_n, scaled so the roof value is 1

Sa is a generic spectrum: 1.0 up to 0.6 s, then 0.6/T.
All analyses use the same model_builder.py definition. This script builds it
once to obtain the frame masses and modes. Rerun it whenever model_builder.py
changes, then copy the rounded patterns it prints into
STORY_MODAL_PATTERN_SETS["frame"] (tests/test_backbone_extraction_main.py
checks that the two agree).
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openseespy.opensees as op
import pandas as pd

from model_builder import build_intermediate_fidelity_model


ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results" / "modal_patterns_from_frame_model"
NUMBER_OF_MODES = 20
FLOOR_LEVELS = (202, 203, 204, 205, 206)  # floor 1 ... roof (node tag // 1000)
FLOOR_HEIGHTS_MM = (4500.0, 8400.0, 12300.0, 16200.0, 20100.0)
SPECTRUM_CORNER_S = 0.6
# Decimals kept in summary.json and in STORY_MODAL_PATTERN_SETS["frame"].
PATTERN_DECIMALS = 3


def spectrum(period):
    """Generic relative spectral acceleration used to weight the modes.

    PURPOSE: Give each mode a spectral weight Sa(T) for the SRSS combination.
    INPUTS:
        period : float or ndarray, modal period T in s (> 0).
    PROCESS:
        Sa = 1 for T <= SPECTRUM_CORNER_S, Sa = SPECTRUM_CORNER_S / T above
        (a flat plateau followed by a 1/T descending branch).
    OUTPUTS:
        ndarray (same shape as period), dimensionless Sa relative to the plateau.
    ASSUMPTIONS:
        Only the relative shape matters; the patterns are rescaled afterwards.
    """
    # INPUT:      period - T of each mode, s, shape (n_modes,)
    # OPERATION:  vectorised plateau / 1/T branch choice for each mode
    # OUTPUT:     Sa - relative spectral acceleration, shape (n_modes,)
    # STOPS WHEN: every mode has been evaluated
    return np.where(period <= SPECTRUM_CORNER_S, 1.0, SPECTRUM_CORNER_S / period)  # main update: Sa


def frame_modes():
    """Eigenvalues, nodal masses and eigenvectors of the gravity-loaded frame.

    PURPOSE: Obtain the current frame model's dynamic properties.
    INPUTS:
        none (uses model_builder.build_intermediate_fidelity_model and
        NUMBER_OF_MODES).
    PROCESS:
        1. build the gravity-loaded OpenSees model (output under OUT);
        2. solve op.eigen for NUMBER_OF_MODES modes;
        3. collect every node with mass, its mass vector and its eigenvector
           in each mode.
    OUTPUTS:
        eigenvalues : ndarray (n_modes,), omega^2 in (rad/s)^2.
        mass        : ndarray (n_nodes, n_dof), nodal masses, kN s^2/mm.
        shapes      : ndarray (n_modes, n_nodes, n_dof), eigenvectors.
        level       : ndarray (n_nodes,), node tag // 1000 (floor level id).
    ASSUMPTIONS:
        Node tags encode the floor level in their thousands (202 = Floor 1).
    """
    build_intermediate_fidelity_model(OUT / "gravity_model_builder")
    eigenvalues = np.array(op.eigen(NUMBER_OF_MODES))
    # INPUT:      op.getNodeTags() - all model nodes
    # OPERATION:  keep a node when any of its mass components is non-zero
    # OUTPUT:     nodes - list of mass-carrying node tags
    # STOPS WHEN: every node has been checked
    nodes = [n for n in op.getNodeTags() if any(op.nodeMass(n))]  # main update: nodes
    # INPUT:      nodes - mass-carrying node tags
    # OPERATION:  read each node's mass vector
    # OUTPUT:     mass - kN s^2/mm, shape (n_nodes, n_dof)
    # STOPS WHEN: every node has been read
    mass = np.array([op.nodeMass(n) for n in nodes])  # main update: mass
    # INPUT:      nodes, NUMBER_OF_MODES
    # OPERATION:  read the eigenvector of mode k+1 at every node
    # OUTPUT:     shapes - shape (n_modes, n_nodes, n_dof)
    # STOPS WHEN: k reaches NUMBER_OF_MODES - 1
    shapes = np.array([[op.nodeEigenvector(n, k + 1) for n in nodes]
                       for k in range(NUMBER_OF_MODES)])  # main update: shapes
    # INPUT:      nodes - node tags
    # OPERATION:  floor level id = tag // 1000
    # OUTPUT:     level - shape (n_nodes,)
    # STOPS WHEN: every node has been converted
    level = np.array([n // 1000 for n in nodes])  # main update: level
    return eigenvalues, mass, shapes, level


def modal_floor_forces(eigenvalues, mass, shapes, level):
    """Spectral floor forces of every mode, plus modal summary quantities.

    PURPOSE: Turn the frame's modes into horizontal floor forces per mode.
    INPUTS:
        eigenvalues : ndarray (n_modes,), (rad/s)^2.
        mass        : ndarray (n_nodes, n_dof), kN s^2/mm (column 0 = X).
        shapes      : ndarray (n_modes, n_nodes, n_dof), eigenvectors.
        level       : ndarray (n_nodes,), floor level id of each node.
    PROCESS:
        T_n = 2 pi / sqrt(lambda_n); Gamma_n = phi_n' M r / phi_n' M phi_n
        (X excitation); floor forces F_n,f = Gamma_n Sa(T_n) sum over the
        floor's nodes of m_x phi_x,n; X effective-mass ratios; mass-weighted
        floor displacement shapes normalised to roof = 1.
    OUTPUTS:
        period       : ndarray (n_modes,), s.
        gamma        : ndarray (n_modes,), participation factors.
        x_mass_ratio : ndarray (n_modes,), X effective mass / floor mass.
        forces       : ndarray (n_modes, 5), relative floor forces.
        floor_ux     : ndarray (n_modes, 5), floor displacement shape, roof = 1.
        floor_mass   : ndarray (5,), X mass per floor, kN s^2/mm.
    ASSUMPTIONS:
        Only X-direction mass excites the modes; force units are relative.
    """
    period = 2.0 * np.pi / np.sqrt(eigenvalues)
    mx = mass[:, 0]
    # INPUT:      FLOOR_LEVELS, level - floor ids
    # OPERATION:  boolean mask of the nodes on each floor
    # OUTPUT:     on_floor - shape (5, n_nodes)
    # STOPS WHEN: all five floors are masked
    on_floor = np.array([level == lv for lv in FLOOR_LEVELS])  # main update: floor masks
    excitation = shapes[:, :, 0] @ mx                                  # sum m_x phi_x
    generalized = np.einsum("knd,nd->k", shapes ** 2, mass)          # phi' M phi
    gamma = excitation / generalized
    x_mass_ratio = excitation ** 2 / generalized / mx[on_floor.any(0)].sum()
    floor_mphi = (shapes[:, :, 0] * mx) @ on_floor.T                  # modes x floors
    forces = (gamma * spectrum(period))[:, None] * floor_mphi
    floor_ux = (shapes[:, :, 0] * mx) @ on_floor.T / (mx @ on_floor.T)
    floor_ux = floor_ux / floor_ux[:, -1:]                            # roof = 1
    floor_mass = mx @ on_floor.T
    return period, gamma, x_mass_ratio, forces, floor_ux, floor_mass


def srss_pattern(forces, story):
    """SRSS-conditioned floor-force pattern that targets one story's shear.

    PURPOSE: Combine the modal floor forces into one pattern for a story.
    INPUTS:
        forces : ndarray (n_modes, 5), modal floor forces (Floor 1 ... roof).
        story  : int 1-5, the target story.
    PROCESS:
        V_n = sum of F_n over floors >= story (modal story shear);
        w_n = V_n / sqrt(sum V_n^2) (sign kept); pattern = sum_n w_n F_n,
        divided by its roof value.
    OUTPUTS:
        pattern : ndarray (5,), floor forces with roof = 1.
        weights : ndarray (n_modes,), w_n.
        share   : ndarray (n_modes,), V_n^2 / sum V_n^2 (shear share).
    ASSUMPTIONS:
        The combined roof force is non-zero.
    """
    shear = forces[:, story - 1:].sum(axis=1)
    weights = shear / np.sqrt(np.sum(shear ** 2))
    pattern = weights @ forces
    return pattern / pattern[-1], weights, shear ** 2 / np.sum(shear ** 2)


def main():
    """Compute and save the five storey-targeted patterns of the frame model.

    PURPOSE: Write frame_modes.csv, story_patterns.csv, summary.json and a plot.
    INPUTS:
        none.
    PROCESS:
        frame_modes -> modal_floor_forces -> srss_pattern for Stories 1-5;
        lateral modes are those with X effective mass > 0.1 %.
    OUTPUTS:
        None; files are written to OUT and the patterns are printed.
    ASSUMPTIONS:
        At least three lateral modes exist among the NUMBER_OF_MODES computed.
    """
    OUT.mkdir(parents=True, exist_ok=True)
    frame_model = frame_modes()

    period, gamma, x_ratio, forces, floor_ux, floor_mass = \
        modal_floor_forces(*frame_model)
    modes = pd.DataFrame({
        "mode": np.arange(1, NUMBER_OF_MODES + 1), "period_s": period,
        "Sa_relative": spectrum(period), "gamma": gamma,
        "x_mass_ratio": x_ratio, "cumulative_x_mass_ratio": np.cumsum(x_ratio),
        # INPUT:      floor_ux - shape (n_modes, 5)
        # OPERATION:  one column per floor f
        # OUTPUT:     floor{f+1}_ux_roof1 columns
        # STOPS WHEN: f reaches 4
        **{f"floor{f + 1}_ux_roof1": floor_ux[:, f] for f in range(5)},  # main update: columns
    })
    modes.to_csv(OUT / "frame_modes.csv", index=False)
    lateral = modes[modes.x_mass_ratio > 1e-3]
    print("\nLateral modes (X effective mass > 0.1%):")
    print(lateral[["mode", "period_s", "Sa_relative", "x_mass_ratio",
                   "cumulative_x_mass_ratio", "floor1_ux_roof1", "floor2_ux_roof1",
                   "floor3_ux_roof1", "floor4_ux_roof1"]].round(3).to_string(index=False))
    print("floor masses (kN s^2/mm):", floor_mass.round(6))

    rows = []
    top = lateral["mode"].to_numpy()[:3] - 1
    # INPUT:      forces - modal floor forces, shape (n_modes, 5)
    # OPERATION:  SRSS pattern targeting story 1 ... 5
    # OUTPUT:     rows - one dict per story (pattern, mode weights, shares)
    # STOPS WHEN: story reaches 5
    for story in range(1, 6):
        pattern, weights, share = srss_pattern(forces, story)
        rows.append({
            "story": story, "source": "frame_model_modes",
            **{f"floor{f + 1}": pattern[f] for f in range(5)},
            **{f"mode{k + 1}_weight": weights[k] for k in top},
            **{f"mode{k + 1}_shear_share": share[k] for k in top},
        })  # main update: rows
    patterns = pd.DataFrame(rows)
    patterns.to_csv(OUT / "story_patterns.csv", index=False)
    print("\nStory load patterns, floor 1 -> roof (roof = 1):")
    print(patterns.round(PATTERN_DECIMALS).to_string(index=False))

    (OUT / "summary.json").write_text(json.dumps({
        "method": "SRSS-conditioned modal combination, frame-model modes",
        "spectrum": f"Sa = 1 for T <= {SPECTRUM_CORNER_S} s, {SPECTRUM_CORNER_S}/T above",
        "modes_computed": NUMBER_OF_MODES,
        "model_builder": "model_builder.build_intermediate_fidelity_model",
        "periods_s_first3": [float(v) for v in period[:3]],
        # INPUT:      patterns - one row per story
        # OPERATION:  rounded floor-1 ... roof values of story s
        # OUTPUT:     story_patterns - {story: [5 floats]}
        # STOPS WHEN: every story row is converted
        "story_patterns": {
            str(int(r.story)): [round(float(r[f"floor{f}"]), PATTERN_DECIMALS)
                                for f in range(1, 6)]
            for _, r in patterns.iterrows()},  # main update: story_patterns
    }, indent=2), encoding="utf-8")
    plot(lateral, patterns)
    print(f"\nSaved to {OUT}")


def plot(lateral, patterns):
    """Plot the first three lateral modes and the five story load patterns.

    PURPOSE: Visual check of the modes and the storey-targeted patterns.
    INPUTS:
        lateral  : DataFrame of lateral modes (frame_modes.csv rows).
        patterns : DataFrame of story patterns (story_patterns.csv).
    PROCESS:
        Left panel: mode shapes vs height. Right panel: each story's floor
        forces (roof = 1) vs height.
    OUTPUTS:
        None; writes OUT / frame_modal_patterns.png.
    ASSUMPTIONS:
        patterns has one row per story 1-5.
    """
    height = np.r_[0.0, FLOOR_HEIGHTS_MM] / 1000.0
    fig, axes = plt.subplots(1, 2, figsize=(12, 6.2))
    styles = [dict(color="#2463A5", marker="o"), dict(color="#D97706", marker="s"),
              dict(color="#3F454D", marker="^", linestyle="--")]
    # INPUT:      lateral - first three lateral modes
    # OPERATION:  plot one mode shape (base = 0)
    # OUTPUT:     lines on axes[0]
    # STOPS WHEN: three modes are drawn
    for style, (_, mode) in zip(styles, lateral.head(3).iterrows()):
        shape = np.r_[0.0, [mode[f"floor{f}_ux_roof1"] for f in range(1, 6)]]
        axes[0].plot(shape, height, linewidth=2, markersize=6,
                     label=f"Mode {int(mode['mode'])}, T = {mode.period_s:.2f} s", **style)  # main update: mode line
    axes[0].set_title("Frame-model lateral modes (roof = 1)", weight="bold")
    story_colors = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4")
    # INPUT:      patterns - one row per story
    # OPERATION:  plot one story's floor-force pattern
    # OUTPUT:     lines on axes[1]
    # STOPS WHEN: all five stories are drawn
    for color, (_, row) in zip(story_colors, patterns.iterrows()):
        values = [row[f"floor{f}"] for f in range(1, 6)]
        axes[1].plot(values, height[1:], color=color, marker="o", linewidth=2,
                     label=f"Story {int(row.story)}")  # main update: pattern line
    axes[1].set_title("Storey-targeted load patterns", weight="bold")
    # INPUT:      axes - both panels
    # OPERATION:  common grid, ticks and legend
    # OUTPUT:     formatted axes
    # STOPS WHEN: both axes are formatted
    for ax in axes:
        ax.axvline(0, color="#858A91", linewidth=0.8)
        ax.set_yticks(height, ["Base", "F1", "F2", "F3", "F4", "Roof"])
        ax.grid(True, color="#D8DCE1", linewidth=0.7)
        ax.legend(frameon=False, loc="upper left", fontsize=9.5)  # main update: legend
        ax.set_ylim(-0.5, 21.5)
    axes[0].set_xlabel("Floor displacement (roof = 1)")
    axes[1].set_xlabel("Floor force (roof = 1)")
    fig.suptitle("ID2433 story load patterns from the OpenSees frame model",
                 fontsize=15, weight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(OUT / "frame_modal_patterns.png", dpi=200, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
