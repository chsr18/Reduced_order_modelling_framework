"""Overlay several Simulink El Centro runs on the intermediate-fidelity run.

Same alignment and metrics as compare_workspace_nltha_to_intermediate_ID2433.py.
Writes a full-record and a 0-15 s overlay plus the metrics of every run.
  python compare_backbone_sets_nltha_ID2433.py   # extension vs frame-modal hybrid
The Sep 27 shear-model hybrid comparisons were removed on 2026-10-14 with that
backbone set.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

import compare_workspace_nltha_to_intermediate_ID2433 as cmp


ROOT = Path(__file__).resolve().parents[1]
REFERENCE_STYLE = dict(color="#3F454D", linewidth=1.5, label="Intermediate fidelity")
FIRST_STYLE = dict(color="#2463A5", linewidth=1.0)
SECOND_STYLE = dict(color="#1A9E77", linewidth=1.2, linestyle="--")
# Each comparison: output folder and runs as
# (results folder, short name for the metric lines, legend label, line style).
COMPARISONS = {
    "extension_vs_frame_modal": ("nltha_extension_vs_frame_modal_comparison_20260930", [
        ("nltha_workspace_extended_20260924", "Extended S5",
         "Simulink, height backbone + Story 5 pushover extension (Sep 24)",
         dict(color="#2463A5", linewidth=1.2)),
        ("nltha_workspace_hybrid_frame_modal_20260930", "New hybrid",
         "Simulink, new hybrid backbone: S1-3 height, S4-5 frame-model modal (Sep 30)",
         dict(color="#D62728", linewidth=1.6, linestyle=(0, (6, 3)))),
    ]),
}
COMPARISON = sys.argv[1] if len(sys.argv) > 1 else "extension_vs_frame_modal"
OUT = ROOT / "results" / COMPARISONS[COMPARISON][0]
RUNS = COMPARISONS[COMPARISON][1]
LABELS = [f"Story {story}" for story in range(1, 6)] + ["Roof"]


def load_runs():
    results = []
    for folder, name, label, style in RUNS:
        cmp.SIM_FILE = ROOT / "results" / folder / "response.csv"
        time, sim, reference = cmp.load_and_align()
        metrics = cmp.comparison_metrics(time, sim, reference)
        metrics.insert(0, "run", name)
        results.append((name, label, style, sim, metrics))
    return time, reference, results


def plot(time, reference, results, t_end, filename):
    window = time <= t_end
    fig, axes = plt.subplots(3, 2, figsize=(16, 11.5), sharex=True)
    for index, (ax, label) in enumerate(zip(axes.flat, LABELS)):
        ax.plot(time[window], reference[window, index], **REFERENCE_STYLE)
        for _, run_label, style, sim, _ in results:
            ax.plot(time[window], sim[window, index], label=run_label, **style)
        cmp.style_axis(ax)
        ax.set_xlim(0, t_end)
        ax.set_title(label, color=cmp.TEXT_COLOR, weight="bold", loc="left")
        lines = [
            f"{name}:  r {m.iloc[index].history_correlation:.3f}   "
            f"peak {m.iloc[index].peak_difference_percent:+.1f}%   "
            f"RMS {m.iloc[index].rms_history_difference_mm:.1f} mm"
            for name, _, _, _, m in results
        ]
        ax.set_title("\n".join(lines), color="#555B63", fontsize=9,
                     loc="right", family="monospace")
        ax.set_ylabel("Roof displacement (mm)" if index == 5
                      else "Interstory displacement (mm)")
        if index >= 4:
            ax.set_xlabel("Time (s)")
    handles, legend_labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, legend_labels, loc="upper center", ncol=3,
               bbox_to_anchor=(0.5, 0.95), frameon=False, fontsize=10.5)
    fig.suptitle(f"ID2433 El Centro NLTHA | backbone sets vs intermediate fidelity"
                 f" | 0-{t_end:g} s", fontsize=16, color=cmp.TEXT_COLOR,
                 weight="bold", y=0.985)
    fig.text(0.5, 0.012, "Same input, rightmost node line, gravity-relative "
             "coordinates; metrics over the full record", ha="center",
             fontsize=10, color="#555B63")
    fig.tight_layout(rect=(0, 0.03, 1, 0.925))
    fig.savefig(OUT / filename, dpi=200, facecolor="white")
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    time, reference, results = load_runs()
    plot(time, reference, results, float(time[-1]), "backbone_sets_full_record.png")
    plot(time, reference, results, 15.0, "backbone_sets_0_to_15s.png")
    metrics = pd.concat([m for *_, m in results], ignore_index=True)
    metrics.to_csv(OUT / "backbone_set_metrics.csv", index=False)
    table = metrics.pivot(index="response", columns="run", values=[
        "history_correlation", "peak_difference_percent",
        "rms_history_difference_mm"]).reindex(LABELS)
    print(table.round(3).to_string())
    print(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
