"""Display the first three mode shapes using the shared ID2433 model builder."""

from pathlib import Path

import matplotlib.pyplot as plt
import openseespy.opensees as op

from model_builder import build_intermediate_fidelity_model


def plot_mode_shapes(model_info):
    """Plot the same response line and roof-normalized shapes as before."""
    nodes = [201011, 202013, 203013, 204013, 205013, 206013]
    elevations = [op.nodeCoord(node)[1] for node in nodes]
    periods = model_info["natural_periods_s"]

    fig, axes = plt.subplots(1, 3, figsize=(12, 6))
    fig.suptitle("First 3 Lateral Mode Shapes")
    for mode, ax in enumerate(axes, start=1):
        displacement = [op.nodeEigenvector(node, mode, 1) for node in nodes]
        print("mode_disp of each floor:", displacement)
        roof_displacement = displacement[-1]
        if roof_displacement != 0:
            displacement = [value / roof_displacement for value in displacement]
        ax.plot(displacement, elevations, marker="o", color="b", linewidth=2)
        ax.axvline(0, color="k", linestyle="--")
        ax.set_title(f"Mode {mode}\nT = {periods[mode - 1]:.3f} s")
        ax.set_xlabel("Normalized X Displacement")
        ax.set_ylabel("Elevation (Y-Coord)")
        ax.grid(True)
    plt.tight_layout()
    plt.show()


def main():
    gravity_dir = (
        Path(__file__).resolve().parent / "intermediate_fidelity_model_results" / "gravity"
    )
    model_info = build_intermediate_fidelity_model(gravity_dir)
    plot_mode_shapes(model_info)
    return model_info


if __name__ == "__main__":
    main()
