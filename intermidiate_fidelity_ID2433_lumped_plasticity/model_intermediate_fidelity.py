"""Run ID2433 gravity and modal analysis directly, like the original model file.

Run this file in your editor, or use:
    python model_intermediate_fidelity.py
    python model_intermediate_fidelity.py --no-show

The complete structural model is supplied by model_builder.py. Results are
saved beside this file in intermediate_fidelity_model_results. SVG mode plots
require no plotting libraries; PNG and interactive plots use Matplotlib.
"""

import argparse
import csv
import json
from pathlib import Path

import openseespy.opensees as op

from model_builder import build_intermediate_fidelity_model


RESULTS_DIR = Path(__file__).resolve().parent / "intermediate_fidelity_model_results"
# Same base-to-roof response line used in the original standalone model plot.
MODE_SHAPE_NODES = (201011, 202013, 203013, 204013, 205013, 206013)


def collect_mode_shapes(number_of_modes):
    """Read all three DOFs and roof-normalized horizontal mode shapes."""
    rows = []
    for mode in range(1, number_of_modes + 1):
        roof_ux = op.nodeEigenvector(MODE_SHAPE_NODES[-1], mode, 1)
        if abs(roof_ux) < 1.0e-12:
            raise ValueError(f"Mode {mode} has zero roof Ux; cannot roof-normalize it.")
        for node in MODE_SHAPE_NODES:
            ux, uy, rz = op.nodeEigenvector(node, mode)
            rows.append({
                "mode": mode,
                "node": node,
                "elevation_mm": op.nodeCoord(node, 2),
                "ux": ux,
                "uy": uy,
                "rz": rz,
                "normalized_ux_roof_1": ux / roof_ux,
            })
    return rows


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def save_svg_plot(rows, periods, path):
    """Save a portable three-panel plot even without NumPy or Matplotlib."""
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="600" viewBox="0 0 1200 600">',
        '<rect width="1200" height="600" fill="white"/>',
        '<g font-family="Arial, sans-serif" font-size="13" fill="#24364b">',
        '<text x="600" y="30" text-anchor="middle" font-size="21">ID2433 — First 3 Lateral Mode Shapes</text>',
    ]
    for mode, period in enumerate(periods, start=1):
        branch = [row for row in rows if row["mode"] == mode]
        values = [row["normalized_ux_roof_1"] for row in branch]
        span = max(max(values) - min(values), 1.0)
        xmin, xmax = min(values) - 0.15 * span, max(values) + 0.15 * span
        left, right = 70 + (mode - 1) * 400, 370 + (mode - 1) * 400
        top, bottom = 105, 500
        roof_height = max(row["elevation_mm"] for row in branch)

        def x(value):
            return left + (value - xmin) / (xmax - xmin) * (right - left)

        def y(elevation):
            return bottom - elevation / roof_height * (bottom - top)

        center = (left + right) / 2
        svg.append(f'<text x="{center}" y="65" text-anchor="middle" font-size="17">Mode {mode}</text>')
        svg.append(f'<text x="{center}" y="87" text-anchor="middle">T = {period:.3f} s</text>')
        for row in branch:
            yy = y(row["elevation_mm"])
            svg.append(f'<path d="M {left} {yy} H {right}" stroke="#e0e5eb"/>')
            svg.append(f'<text x="{left - 8}" y="{yy + 4}" text-anchor="end">{row["elevation_mm"] / 1000:g}</text>')
        svg.append(f'<path d="M {left} {top} V {bottom} H {right}" fill="none" stroke="#556575"/>')
        svg.append(f'<path d="M {x(0)} {top} V {bottom}" stroke="#758292" stroke-dasharray="5,4"/>')
        for index in range(5):
            value = xmin + index * (xmax - xmin) / 4
            svg.append(f'<text x="{x(value)}" y="{bottom + 22}" text-anchor="middle">{value:.2f}</text>')
        points = " ".join(f'{x(row["normalized_ux_roof_1"]):.3f},{y(row["elevation_mm"]):.3f}' for row in branch)
        svg.append(f'<polyline points="{points}" fill="none" stroke="#2463a5" stroke-width="2.5"/>')
        for row in branch:
            svg.append(f'<circle cx="{x(row["normalized_ux_roof_1"])}" cy="{y(row["elevation_mm"])}" r="4" fill="#2463a5"/>')
        svg.append(f'<text x="{center}" y="555" text-anchor="middle">Normalized X displacement (roof = 1)</text>')
        label_x = left - 48
        svg.append(f'<text transform="translate({label_x},300) rotate(-90)" text-anchor="middle">Elevation (m)</text>')
    svg.append('</g></svg>')
    path.write_text("\n".join(svg), encoding="utf-8")


def save_and_show_png(rows, periods, path, show_plots):
    """Also save the original-style Matplotlib plot when it is available."""
    try:
        import matplotlib
        if not show_plots:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as error:
        print(f"Matplotlib plot unavailable ({error}). Open mode_shapes.svg instead.")
        return False

    fig, axes = plt.subplots(1, len(periods), figsize=(12, 6))
    fig.suptitle("First 3 Lateral Mode Shapes")
    for mode, ax in enumerate(axes, start=1):
        branch = [row for row in rows if row["mode"] == mode]
        ax.plot([row["normalized_ux_roof_1"] for row in branch],
                [row["elevation_mm"] for row in branch],
                marker="o", color="b", linewidth=2)
        ax.axvline(0, color="k", linestyle="--")
        ax.set_title(f"Mode {mode}\nT = {periods[mode - 1]:.3f} s")
        ax.set_xlabel("Normalized X Displacement")
        ax.set_ylabel("Elevation (Y-Coord, mm)")
        ax.grid(True)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    if show_plots:
        plt.show()
    plt.close(fig)
    return True


def run_model(output_dir=RESULTS_DIR, show_plots=True):
    """Build once, run gravity/modal checks, print results and save exports."""
    output_dir = Path(output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    print("ID2433 intermediate-fidelity model: gravity and modal analysis")
    model_info = build_intermediate_fidelity_model(output_dir / "gravity")
    if model_info["gravity_ok"] != 0:
        raise RuntimeError("Gravity analysis did not complete.")

    modal_properties = [
        {"mode": mode, "eigenvalue": eigenvalue,
         "angular_frequency_rad_s": omega, "frequency_hz": frequency,
         "period_s": period}
        for mode, (eigenvalue, omega, frequency, period) in enumerate(zip(
            model_info["eigenvalues"], model_info["angular_frequencies"],
            model_info["frequencies_hz"], model_info["natural_periods_s"],
        ), start=1)
    ]
    shapes = collect_mode_shapes(len(modal_properties))
    write_csv(output_dir / "modal_properties.csv", modal_properties)
    write_csv(output_dir / "mode_shapes.csv", shapes)
    summary = {**model_info,
               "gravity_results_dir": str(model_info["gravity_results_dir"]),
               "mode_shape_nodes": list(MODE_SHAPE_NODES),
               "analysis": "gravity_and_first_three_modes",
               "node_count": len(op.getNodeTags()),
               "element_count": len(op.getEleTags()),
               "units": {"force": "kN", "length": "mm", "time": "s"}}
    (output_dir / "analysis_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8"
    )

    print("\nModal analysis results:")
    print("Mode     Period (s)     Frequency (Hz)     Omega (rad/s)")
    for row in modal_properties:
        print(f"{row['mode']:4d}     {row['period_s']:10.6f}     "
              f"{row['frequency_hz']:14.6f}     {row['angular_frequency_rad_s']:13.6f}")
    for mode in range(1, len(modal_properties) + 1):
        print(f"\nMode {mode}: node, raw Ux, roof-normalized Ux")
        for row in shapes:
            if row["mode"] == mode:
                print(f"  {row['node']:6d}   {row['ux']: .6e}   {row['normalized_ux_roof_1']: .6f}")

    periods = model_info["natural_periods_s"]
    save_svg_plot(shapes, periods, output_dir / "mode_shapes.svg")
    print(f"\nResults saved to: {output_dir}")
    save_and_show_png(shapes, periods, output_dir / "mode_shapes.png", show_plots)
    return model_info


def main():
    parser = argparse.ArgumentParser(description="Run ID2433 gravity and modal analysis.")
    parser.add_argument("--no-show", action="store_true", help="Save plots without opening a window.")
    parser.add_argument("--out", type=Path, default=RESULTS_DIR, help="Results folder.")
    # Editors such as Spyder may supply their own unrelated command-line flags.
    args, _ = parser.parse_known_args()
    return run_model(args.out, show_plots=not args.no_show)


if __name__ == "__main__":
    gravity_results = main()
