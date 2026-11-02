"""Compare a Simulink NLTHA run with the intermediate-fidelity run of the same input.

All folders are paths under results/ ('/'-separated). Defaults: the El Centro
hybrid run (results/simulink/elCentro_scale_1/rom_hybrid) against its reference
(.../reference_opensees), written to .../rom_hybrid/comparison. For another run:
  python compare_workspace_nltha_to_intermediate_ID2433.py \
      --sim-folder simulink/RSN953_NORTHR_MUL009_scale_1/rom_hybrid \
      --reference-folder simulink/RSN953_NORTHR_MUL009_scale_1/reference_opensees \
      --out simulink/RSN953_NORTHR_MUL009_scale_1/rom_hybrid/comparison \
      --label "Simulink hybrid backbone"
The comparison stops if the two runs' summaries name different records or
scale factors.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
# Default folders, as paths under results/.
DEFAULT_SIM_FOLDER = "simulink/elCentro_scale_1/rom_hybrid"
DEFAULT_REFERENCE_FOLDER = "simulink/elCentro_scale_1/reference_opensees"
DEFAULT_OUT = "simulink/elCentro_scale_1/rom_hybrid/comparison"
SIM_FILE = ROOT / "results" / DEFAULT_SIM_FOLDER / "response.csv"
REFERENCE_FILE = (ROOT / "results" / DEFAULT_REFERENCE_FOLDER
                  / "interstorey_displacement_from_gravity.csv")
OUT = ROOT / "results" / DEFAULT_OUT
SIM_LABEL = "Simulink hybrid backbone"
# Replaced in main() by check_same_input from the two run summaries.
RECORD_LABEL = "El Centro N-S, scale 1"

REFERENCE_COLOR = "#2463A5"
SIMULINK_COLOR = "#D97706"
ERROR_COLOR = "#8C4A73"
GRID_COLOR = "#D8DCE1"
TEXT_COLOR = "#252A31"


def check_same_input(sim_folder: Path, reference_folder: Path) -> str:
    """Return 'record, scale s'; stop if the two runs saw different inputs."""
    def read(path: Path) -> dict:
        return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else {}

    sim = read(sim_folder / "summary.json")
    reference = read(reference_folder / "run_summary.json")
    keys = ("record_sha256", "scale_factor")
    if not all(key in summary for summary in (sim, reference) for key in keys):
        print("Warning: a run summary does not record its input (run made before "
              "record tracking); the record and scale cannot be checked.")
        return "input not recorded"
    if sim["record_sha256"] != reference["record_sha256"]:
        raise RuntimeError(
            f"Different records: Simulink {sim.get('record')} vs "
            f"reference {reference.get('record')}"
        )
    if not math.isclose(sim["scale_factor"], reference["scale_factor"], rel_tol=1e-12):
        raise RuntimeError(
            f"Different scale factors: Simulink {sim['scale_factor']:g} vs "
            f"reference {reference['scale_factor']:g}"
        )
    return f"{reference['record_name']}, scale {reference['scale_factor']:g}"


def load_and_align() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    sim = pd.read_csv(SIM_FILE)
    reference = pd.read_csv(REFERENCE_FILE)

    sim_time = sim["time_s"].to_numpy(dtype=float)
    reference_time = reference["time_s"].to_numpy(dtype=float)
    if not np.all(np.diff(sim_time) > 0) or not np.all(np.diff(reference_time) > 0):
        raise RuntimeError("Both time axes must be strictly increasing.")
    if abs(sim_time[0] - reference_time[0]) > 1e-12:
        raise RuntimeError("The simulations do not share the same start time.")
    if abs(sim_time[-1] - reference_time[-1]) > 1e-9:
        raise RuntimeError("The simulations do not share the same end time.")

    sim_story = np.column_stack(
        [sim[f"story_{story}_displacement_mm"] for story in range(1, 6)]
    )
    reference_story = np.column_stack(
        [reference[f"storey_{story}_drift_mm"] for story in range(1, 6)]
    )
    sim_aligned = np.column_stack(
        [np.interp(reference_time, sim_time, sim_story[:, i]) for i in range(5)]
    )

    if not np.isfinite(sim_aligned).all() or not np.isfinite(reference_story).all():
        raise RuntimeError("The comparison contains non-finite displacement values.")

    sim_all = np.column_stack([sim_aligned, sim_aligned.sum(axis=1)])
    reference_all = np.column_stack(
        [reference_story, reference_story.sum(axis=1)]
    )
    return reference_time, sim_all, reference_all


def comparison_metrics(
    time: np.ndarray, sim: np.ndarray, reference: np.ndarray
) -> pd.DataFrame:
    rows: list[dict[str, float | str]] = []
    labels = [f"Story {story}" for story in range(1, 6)] + ["Roof"]
    for index, label in enumerate(labels):
        sim_series = sim[:, index]
        reference_series = reference[:, index]
        difference = sim_series - reference_series
        sim_peak = float(np.max(np.abs(sim_series)))
        reference_peak = float(np.max(np.abs(reference_series)))
        correlation = float(np.corrcoef(sim_series, reference_series)[0, 1])
        rows.append(
            {
                "response": label,
                "simulink_peak_abs_mm": sim_peak,
                "intermediate_peak_abs_mm": reference_peak,
                "peak_difference_mm": sim_peak - reference_peak,
                "peak_difference_percent":
                    100.0 * (sim_peak - reference_peak) / reference_peak,
                "rms_history_difference_mm": float(
                    np.sqrt(np.mean(difference**2))
                ),
                "maximum_abs_history_difference_mm": float(
                    np.max(np.abs(difference))
                ),
                "history_correlation": correlation,
                "simulink_minimum_mm": float(np.min(sim_series)),
                "simulink_maximum_mm": float(np.max(sim_series)),
                "intermediate_minimum_mm": float(np.min(reference_series)),
                "intermediate_maximum_mm": float(np.max(reference_series)),
                "simulink_peak_time_s": float(time[np.argmax(np.abs(sim_series))]),
                "intermediate_peak_time_s": float(
                    time[np.argmax(np.abs(reference_series))]
                ),
            }
        )
    return pd.DataFrame(rows)


def style_axis(ax: plt.Axes) -> None:
    ax.grid(True, color=GRID_COLOR, linewidth=0.7, alpha=0.65)
    ax.axhline(0, color="#858A91", linewidth=0.65)
    ax.tick_params(colors=TEXT_COLOR)
    for spine in ax.spines.values():
        spine.set_color("#646A71")


def plot_overlay(
    time: np.ndarray, sim: np.ndarray, reference: np.ndarray,
    metrics: pd.DataFrame,
) -> None:
    fig, axes = plt.subplots(3, 2, figsize=(14, 10), sharex=True)
    labels = [f"Story {story}" for story in range(1, 6)] + ["Roof"]
    story_limit = 1.08 * max(
        np.max(np.abs(sim[:, :5])), np.max(np.abs(reference[:, :5]))
    )
    for index, (ax, label) in enumerate(zip(axes.flat, labels)):
        ax.plot(
            time,
            reference[:, index],
            color=REFERENCE_COLOR,
            linewidth=1.25,
            label="Intermediate fidelity",
        )
        ax.plot(
            time,
            sim[:, index],
            color=SIMULINK_COLOR,
            linewidth=1.10,
            linestyle="--",
            label=SIM_LABEL,
        )
        style_axis(ax)
        row = metrics.iloc[index]
        ax.set_title(label, color=TEXT_COLOR, weight="bold", loc="left")
        ax.set_title(
            f"r = {row.history_correlation:.3f}   "
            f"peak {row.peak_difference_percent:+.1f}%   "
            f"RMS {row.rms_history_difference_mm:.1f} mm",
            color="#555B63", fontsize=9.5, loc="right",
        )
        ax.set_xlim(time[0], time[-1])
        if index < 5:
            ax.set_ylim(-story_limit, story_limit)
            ax.set_ylabel("Interstory displacement (mm)")
        else:
            roof_limit = 1.08 * max(
                np.max(np.abs(sim[:, 5])), np.max(np.abs(reference[:, 5]))
            )
            ax.set_ylim(-roof_limit, roof_limit)
            ax.set_ylabel("Roof displacement (mm)")
        if index >= 4:
            ax.set_xlabel("Time (s)")
    # One figure-level legend row under the title keeps every panel clear.
    handles, legend_labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, legend_labels, loc="upper center",
               bbox_to_anchor=(0.5, 0.945), frameon=False, ncol=2, fontsize=11)
    fig.suptitle(
        f"ID2433 full NLTHA | {RECORD_LABEL} | Simulink vs intermediate fidelity",
        fontsize=16,
        color=TEXT_COLOR,
        weight="bold",
        y=0.985,
    )
    fig.text(
        0.5,
        0.012,
        "Same input, rightmost node line, gravity-relative coordinates | "
        f"{time[0]:g}–{time[-1]:g} s",
        ha="center",
        fontsize=10,
        color="#555B63",
    )
    fig.tight_layout(rect=(0, 0.035, 1, 0.915))
    fig.savefig(OUT / "full_response_overlay.png", dpi=200, facecolor="white")
    plt.close(fig)


def plot_difference(
    time: np.ndarray, sim: np.ndarray, reference: np.ndarray
) -> None:
    difference = sim - reference
    fig, axes = plt.subplots(3, 2, figsize=(14, 10), sharex=True)
    labels = [f"Story {story}" for story in range(1, 6)] + ["Roof"]
    story_limit = 1.08 * np.max(np.abs(difference[:, :5]))
    for index, (ax, label) in enumerate(zip(axes.flat, labels)):
        ax.plot(time, difference[:, index], color=ERROR_COLOR, linewidth=1.0)
        style_axis(ax)
        ax.set_title(label, color=TEXT_COLOR, weight="bold")
        ax.set_xlim(time[0], time[-1])
        if index < 5:
            ax.set_ylim(-story_limit, story_limit)
            ax.set_ylabel("Simulink − intermediate (mm)")
        else:
            roof_limit = 1.08 * np.max(np.abs(difference[:, 5]))
            ax.set_ylim(-roof_limit, roof_limit)
            ax.set_ylabel("Roof difference (mm)")
        if index >= 4:
            ax.set_xlabel("Time (s)")
    fig.suptitle(
        "ID2433 displacement-history differences",
        fontsize=16,
        color=TEXT_COLOR,
        weight="bold",
    )
    fig.subplots_adjust(
        left=0.085, right=0.985, bottom=0.075, top=0.92,
        hspace=0.38, wspace=0.30
    )
    fig.savefig(OUT / "history_difference.png", dpi=200, facecolor="white")
    plt.close(fig)


def plot_peak_comparison(metrics: pd.DataFrame) -> None:
    labels = metrics["response"].tolist()
    x = np.arange(len(labels))
    width = 0.36
    fig, ax = plt.subplots(figsize=(12, 6.5))
    ax.bar(
        x - width / 2,
        metrics["intermediate_peak_abs_mm"],
        width,
        color=REFERENCE_COLOR,
        label="Intermediate fidelity",
    )
    ax.bar(
        x + width / 2,
        metrics["simulink_peak_abs_mm"],
        width,
        color=SIMULINK_COLOR,
        label=SIM_LABEL,
    )
    ax.set_xticks(x, labels)
    ax.set_ylim(0, 1.12 * metrics[
        ["intermediate_peak_abs_mm", "simulink_peak_abs_mm"]
    ].to_numpy().max())
    ax.set_ylabel("Peak absolute displacement (mm)")
    ax.set_title("ID2433 full-record displacement peaks", weight="bold")
    ax.legend(frameon=False, ncol=2, loc="upper left")
    ax.grid(axis="y", color=GRID_COLOR, linewidth=0.7, alpha=0.7)
    for spine in ax.spines.values():
        spine.set_color("#646A71")
    fig.tight_layout()
    fig.savefig(OUT / "peak_displacement_comparison.png", dpi=200, facecolor="white")
    plt.close(fig)


def main() -> None:
    global SIM_FILE, REFERENCE_FILE, OUT, SIM_LABEL, RECORD_LABEL
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--sim-folder", default=DEFAULT_SIM_FOLDER,
                        help="folder under results/ holding the ROM response.csv")
    parser.add_argument("--reference-folder", default=DEFAULT_REFERENCE_FOLDER,
                        help="folder under results/ holding the matched reference run")
    parser.add_argument("--out", default=DEFAULT_OUT,
                        help="folder under results/ for the comparison outputs")
    parser.add_argument("--label", default=SIM_LABEL,
                        help="legend label of the Simulink run")
    args = parser.parse_args()
    SIM_FILE = ROOT / "results" / args.sim_folder / "response.csv"
    REFERENCE_FILE = (ROOT / "results" / args.reference_folder
                      / "interstorey_displacement_from_gravity.csv")
    OUT = ROOT / "results" / args.out
    SIM_LABEL = args.label
    RECORD_LABEL = check_same_input(SIM_FILE.parent, REFERENCE_FILE.parent)

    OUT.mkdir(parents=True, exist_ok=True)
    time, sim, reference = load_and_align()
    metrics = comparison_metrics(time, sim, reference)
    metrics.to_csv(OUT / "comparison_metrics.csv", index=False)

    plot_overlay(time, sim, reference, metrics)
    plot_difference(time, sim, reference)
    plot_peak_comparison(metrics)

    story_metrics = metrics.iloc[:5]
    summary = {
        "status": "completed",
        "comparison_basis": {
            "record": RECORD_LABEL,
            "time_range_s": [float(time[0]), float(time[-1])],
            "aligned_rows": int(time.size),
            "coordinates": "rightmost node line, gravity-relative interstory displacement",
            "simulink_source": str(SIM_FILE),
            "intermediate_fidelity_source": str(REFERENCE_FILE),
            "alignment": "Simulink linearly interpolated at intermediate-fidelity timestamps",
        },
        "story_peak_difference_percent": story_metrics[
            "peak_difference_percent"
        ].tolist(),
        "story_rms_history_difference_mm": story_metrics[
            "rms_history_difference_mm"
        ].tolist(),
        "story_maximum_abs_history_difference_mm": story_metrics[
            "maximum_abs_history_difference_mm"
        ].tolist(),
        "story_history_correlation": story_metrics[
            "history_correlation"
        ].tolist(),
        "roof_peak_difference_percent": float(
            metrics.iloc[5]["peak_difference_percent"]
        ),
        "roof_rms_history_difference_mm": float(
            metrics.iloc[5]["rms_history_difference_mm"]
        ),
        "roof_maximum_abs_history_difference_mm": float(
            metrics.iloc[5]["maximum_abs_history_difference_mm"]
        ),
        "roof_history_correlation": float(metrics.iloc[5]["history_correlation"]),
    }
    (OUT / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    print(metrics.to_string(index=False, float_format=lambda value: f"{value:.5f}"))
    print(f"Saved comparison outputs to: {OUT}")


if __name__ == "__main__":
    main()
