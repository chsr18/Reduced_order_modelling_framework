"""Slide figures that explain the ID2433 peak-oriented hysteresis law.

Drives the Python port of peak_oriented_step_ID2433.m (python_rom/rom_id2433.py,
class PeakOrientedStorey) with short, hand-picked drift paths on the Storey 1
backbone of the storey-targeted set ('storey_targeted_patterns', the set
used by the final ROM), and draws one idea per figure.
The drift paths are the worked example of model_and_hysteresis_simulink/README.md,
section 6.4. Mode colours are the same in every figure: envelope = dark ink,
unload = blue, reload = orange, return = green.

Writes to docs/presentation_hysteresis/:

  fig1_backbone.png            Storey 1 backbone, k0, yield points, range limits
  fig2_rules.png               four rules: pre-yield retrace, elastic unload,
                               reload to the yield point, reload to the old peak
  fig3_nested_loops.png        loop memory: an inner loop closes / older target
  fig4_state_machine.png       the four modes and their transitions
  fig5_validation_storey1.png  ROM law vs frame model on the cyclic-pushover drifts
  fig6_energy_ratio.png        dissipated-energy ratio ROM / frame, per storey
  fig7_trial_commit.png        how the Simulink S-function calls the law

    python plot_hysteresis_explainer_ID2433.py
"""

import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python_rom"))
from rom_id2433 import PeakOrientedStorey, load_backbone  # noqa: E402

OUT = ROOT / "docs" / "presentation_hysteresis"
REPLAY = (ROOT / "results" / "simulink" / "diagnostics"
          / "hysteresis_replay_storey_targeted_patterns")

INK = "#2b2a26"           # primary text and the envelope (mode 0)
MUTED = "#6b6a62"         # secondary text
GRID = "#e3e2dc"
BACKBONE_GRAY = "#c9c8c1"
MODE_COLORS = {0: INK, 1: "#2a78d6", 2: "#eb6834", 3: "#1baf7a"}
MODE_TINTS = {0: "#ecebe7", 1: "#e3eefb", 2: "#fdeadf", 3: "#dff5ec"}
MODE_NAMES = {0: "Envelope (mode 0)", 1: "Unload (mode 1)",
              2: "Reload (mode 2)", 3: "Return (mode 3)"}
FRAME_COLOR = "#2a78d6"   # same convention as plot_hysteresis_replay_ID2433.py
ROM_COLOR = "#eb6834"
STEP_MM = 0.1             # drift increment of the scripted paths
STOREY = 1
# Backbone set of the final ROM (the same set as the replay of fig5/fig6).
BACKBONE_SET = "storey_targeted_patterns"

plt.rcParams.update({"font.size": 13, "axes.titlesize": 14,
                     "axes.labelsize": 13, "legend.fontsize": 12,
                     "axes.titlelocation": "left"})


def num(x, nd=0):
    """
    PURPOSE:     Format a signed number for a label with a typographic minus.
    INPUTS:      x - float; nd - number of decimals (int >= 0)
    PROCESS:     Fixed-point format, then '-' replaced by U+2212 (the glyph the
                 axis tick labels use).
    OUTPUTS:     str.
    ASSUMPTIONS: None.
    """
    return f"{x:.{nd}f}".replace("-", "−")


def style(ax):
    """
    PURPOSE:     Recessive grid, zero axes and spines shared by every plot panel.
    INPUTS:      ax - matplotlib Axes
    PROCESS:     Light grid behind the data, thin lines at d = 0 and F = 0,
                 top/right spines removed.
    OUTPUTS:     None (modifies ax).
    ASSUMPTIONS: None.
    """
    ax.grid(True, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.axhline(0, color="#b5b4ad", lw=0.8, zorder=1)
    ax.axvline(0, color="#b5b4ad", lw=0.8, zorder=1)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def trace(bb, waypoints, step=STEP_MM):
    """
    PURPOSE:     Drive one storey spring along a piecewise-linear drift path.
    INPUTS:      bb        - Backbone of the storey (rom_id2433.Backbone)
                 waypoints - list of drifts in mm, path order; the first is
                             the start point (normally 0)
                 step      - drift increment between committed points, mm
    PROCESS:     1) A fresh PeakOrientedStorey is placed at waypoints[0].
                 2) Each leg a -> b is cut into ceil(|b - a| / step) equal
                    increments; advance() is called (and commits) at each,
                    as the Simulink Update does at each accepted step.
                 3) After each call the force, mode and stack depth are stored.
    OUTPUTS:     dict with d (mm), F (kN), mode (0-3), depth (open reversals),
                 all arrays (n,); legs - list of (first, last) index per leg;
                 storey - the PeakOrientedStorey at the end of the path.
    ASSUMPTIONS: Every waypoint lies inside the calibrated backbone range.
                 A waypoint in the same direction as the previous leg is not a
                 reversal; it only marks a point (used to split legs at events).
    """
    st = PeakOrientedStorey(bb)
    d, F = [waypoints[0]], [st.advance(waypoints[0])]
    mode, depth, legs = [st.mode], [len(st.history)], []
    # INPUT:      waypoints - path corners, mm
    # OPERATION:  march one leg a -> b in equal increments
    # OUTPUT:     d, F, mode, depth extended; one entry in legs
    # STOPS WHEN: the last leg is marched
    for a, b in zip(waypoints[:-1], waypoints[1:]):
        n = max(1, math.ceil(abs(b - a) / step))
        first = len(d) - 1
        # INPUT:      leg end points a, b (mm); n increments
        # OPERATION:  advance the spring to the k-th point of the leg
        # OUTPUT:     one new entry of d, F, mode, depth
        # STOPS WHEN: k = n (the leg end b is reached)
        for k in range(1, n + 1):
            x = a + (b - a) * k / n
            F.append(st.advance(x))  # main update: committed force at x
            d.append(x)
            mode.append(st.mode)
            depth.append(len(st.history))
        legs.append((first, len(d) - 1))
    return {"d": np.array(d), "F": np.array(F), "mode": np.array(mode),
            "depth": np.array(depth), "legs": legs, "storey": st}


def draw_path(ax, tr, i0, i1, lw=3.0, alpha=1.0):
    """
    PURPOSE:     Draw part of a traced path, each segment in its mode colour.
    INPUTS:      ax     - Axes
                 tr     - dict from trace()
                 i0, i1 - first and last point index to draw (inclusive)
                 lw     - line width, points; alpha - opacity 0-1
    PROCESS:     Segment k joins points k-1 and k and takes the mode at point k
                 (the branch the spring is on after that increment).
    OUTPUTS:     None (adds a LineCollection to ax).
    ASSUMPTIONS: The step is small enough that a segment crossing an event
                 (force zero, target) is visually on the right branch.
    """
    d, F, m = tr["d"][i0:i1 + 1], tr["F"][i0:i1 + 1], tr["mode"][i0:i1 + 1]
    pts = np.column_stack([d, F])
    # INPUT:      pts (n, 2)
    # OPERATION:  pair consecutive points into segments, vectorised
    # OUTPUT:     seg (n-1, 2, 2) and one colour per segment
    # STOPS WHEN: all n-1 segments are built
    seg = np.stack([pts[:-1], pts[1:]], axis=1)
    colors = [MODE_COLORS[int(k)] for k in m[1:]]  # main update: segment colours
    ax.add_collection(LineCollection(seg, colors=colors, linewidths=lw,
                                     alpha=alpha, capstyle="round", zorder=3))


def draw_legs(ax, tr, history, current):
    """
    PURPOSE:     Draw earlier legs faintly and the legs being explained boldly.
    INPUTS:      ax      - Axes
                 tr      - dict from trace()
                 history - indices of legs already explained (drawn faint)
                 current - indices of legs explained in this panel (bold)
    PROCESS:     draw_path per leg, thin and transparent for history, thick
                 for current, plus one direction arrow at the middle of each
                 current leg.
    OUTPUTS:     None.
    ASSUMPTIONS: Leg indices refer to tr['legs'].
    """
    # INPUT:      history - leg indices
    # OPERATION:  draw one earlier leg faintly
    # OUTPUT:     line on ax
    # STOPS WHEN: every history leg is drawn
    for j in history:
        draw_path(ax, tr, *tr["legs"][j], lw=1.8, alpha=0.3)  # main update: faint leg
    # INPUT:      current - leg indices
    # OPERATION:  draw one explained leg boldly with a direction arrow
    # OUTPUT:     line and arrow on ax
    # STOPS WHEN: every current leg is drawn
    for j in current:
        i0, i1 = tr["legs"][j]
        draw_path(ax, tr, i0, i1)  # main update: bold leg
        direction_arrow(ax, tr, (i0 + i1) // 2)


def direction_arrow(ax, tr, i):
    """
    PURPOSE:     Arrowhead showing the direction of travel at point i of a path.
    INPUTS:      ax - Axes; tr - dict from trace(); i - point index
    PROCESS:     Arrow from point i-3 to i+3 drawn with no shaft, in the mode
                 colour at point i.
    OUTPUTS:     None.
    ASSUMPTIONS: 3 <= i <= n - 4.
    """
    c = MODE_COLORS[int(tr["mode"][i])]
    ax.annotate("", xy=(tr["d"][i + 3], tr["F"][i + 3]),
                xytext=(tr["d"][i - 3], tr["F"][i - 3]),
                arrowprops=dict(arrowstyle="-|>,head_length=0.9,head_width=0.45",
                                color=c, lw=0, shrinkA=0, shrinkB=0), zorder=4)


def mark(ax, d, F, text, xytext, color=INK, ha="left", ms=9):
    """
    PURPOSE:     Marker on a key point with a labelled leader line.
    INPUTS:      ax - Axes; d, F - point, mm and kN; text - label;
                 xytext - label position (data units); color - marker colour;
                 ha - horizontal alignment of the label; ms - marker size
    PROCESS:     White-ringed dot at (d, F); annotate with a thin grey leader.
    OUTPUTS:     None.
    ASSUMPTIONS: None.
    """
    ax.plot(d, F, "o", ms=ms, color=color, mec="white", mew=2, zorder=5)
    ax.annotate(text, xy=(d, F), xytext=xytext, ha=ha, va="center", color=INK,
                fontsize=12, zorder=6,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8,
                                shrinkA=2, shrinkB=6))


def draw_backbone(ax, bb, lw=1.4):
    """
    PURPOSE:     Storey backbone as a light reference curve.
    INPUTS:      ax - Axes; bb - Backbone; lw - line width
    PROCESS:     Joins the negative branch (ending at the origin) and the
                 positive branch (starting at the origin) into one polyline.
    OUTPUTS:     None.
    ASSUMPTIONS: d_neg ends with 0 and d_pos starts with 0 (load_backbone).
    """
    d = np.r_[bb.d_neg, bb.d_pos[1:]]
    F = np.r_[bb.f_neg, bb.f_pos[1:]]
    ax.plot(d, F, color=BACKBONE_GRAY, lw=lw, ls=(0, (5, 3)), zorder=2,
            label="Backbone (envelope)")


def mode_legend(ax, modes=(0, 1, 2, 3), loc="lower right"):
    """
    PURPOSE:     Legend of the mode colours used in the panel.
    INPUTS:      ax - Axes; modes - modes to list; loc - legend location
    PROCESS:     Proxy lines in each mode colour plus the backbone style.
    OUTPUTS:     None.
    ASSUMPTIONS: None.
    """
    handles = [plt.Line2D([], [], color=BACKBONE_GRAY, lw=1.4, ls=(0, (5, 3)),
                          label="Backbone")]
    # INPUT:      modes - mode numbers
    # OPERATION:  one proxy line per mode
    # OUTPUT:     handles extended
    # STOPS WHEN: every mode is listed
    handles += [plt.Line2D([], [], color=MODE_COLORS[k], lw=3,
                           label=MODE_NAMES[k]) for k in modes]  # main update: proxies
    ax.legend(handles=handles, loc=loc, frameon=False, fontsize=11)


def fig1_backbone(bb):
    """
    PURPOSE:     Slide figure of the Storey 1 backbone and its parameters.
    INPUTS:      bb - Backbone of Storey 1 (BACKBONE_SET)
    PROCESS:     Backbone polyline with its envelope points, the k0 line through
                 the origin, both first-yield points, the plateau, the
                 post-capping softening and the ends of the calibrated range.
    OUTPUTS:     fig1_backbone.png in OUT.
    ASSUMPTIONS: Positions of the labels are tuned to the Storey 1 backbone.
    """
    fig, ax = plt.subplots(figsize=(12, 6.75))
    d = np.r_[bb.d_neg, bb.d_pos[1:]]
    F = np.r_[bb.f_neg, bb.f_pos[1:]]
    ax.plot(d, F, color=INK, lw=2.4, zorder=3, label="Backbone (piecewise linear)")
    ax.plot(d, F, "o", ms=5, color=INK, mec="white", mew=1, zorder=4,
            label="Envelope points of the frame-model cyclic pushover")
    dk = np.array([-50, 50])
    ax.plot(dk, bb.k_unload * dk, color=MODE_COLORS[1], lw=2, ls="--", zorder=3,
            label="k₀: initial stiffness = unloading slope")
    mark(ax, bb.dy_pos, bb.fy_pos,
         f"first yield (dᵧ⁺, Fᵧ⁺)\n= ({num(bb.dy_pos, 1)} mm, {num(bb.fy_pos)} kN)",
         (85, 1150), color=MODE_COLORS[2])
    mark(ax, bb.dy_neg, bb.fy_neg,
         f"first yield (dᵧ⁻, Fᵧ⁻)\n= ({num(bb.dy_neg, 1)} mm, {num(bb.fy_neg)} kN)",
         (40, -1250), color=MODE_COLORS[2])
    ax.annotate(f"k₀ = {bb.k_unload:.2f} kN/mm\n(least squares through 0 on\n"
                "the three smallest-drift points)", xy=(20, 20 * bb.k_unload),
                xytext=(-290, 1350), fontsize=12, color=INK, va="center",
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8, shrinkB=4))
    fmax = max(bb.f_pos)  # peak force of the positive branch, kN
    ax.text(95, fmax + 120, f"plateau ≈ {fmax:.0f} kN", color=INK, fontsize=12)
    ax.annotate("post-capping softening", xy=(290, bb.force(290)),
                xytext=(195, 1500), fontsize=12, color=INK, ha="center",
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8, shrinkB=4))
    # INPUT:      the two ends of the calibrated range, label positions (mm, kN)
    # OPERATION:  cross marker and label at one end
    # OUTPUT:     marker and text on ax
    # STOPS WHEN: both ends are marked
    for dend, fend, txy, ha in ((bb.d_pos[-1], bb.f_pos[-1], (330, 650), "right"),
                                (bb.d_neg[0], bb.f_neg[0], (-290, -1150), "left")):
        ax.plot(dend, fend, "X", ms=11, color=INK, mec="white", zorder=5)  # main update
        ax.annotate(f"end of calibrated range ({'+' if dend > 0 else ''}{num(dend)} mm)\n"
                    "run stops: no extrapolation", xy=(dend, fend), xytext=txy,
                    ha=ha, va="center", fontsize=11, color=MUTED,
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8, shrinkB=6))
    ax.set_xlim(min(-310, bb.d_neg[0] - 20), max(350, bb.d_pos[-1] + 20))
    ax.set_ylim(-2600, 2600)
    ax.set_xlabel("Interstorey drift δ (mm)")
    ax.set_ylabel("Storey shear F (kN)")
    ax.set_title("Storey 1 backbone: the only calibrated input of the hysteresis law")
    ax.legend(loc="lower right", frameon=False, fontsize=11)
    style(ax)
    fig.tight_layout()
    fig.savefig(OUT / "fig1_backbone.png", dpi=200)
    plt.close(fig)


def fig2_rules(bb):
    """
    PURPOSE:     Four-panel slide figure of the basic loading rules.
    INPUTS:      bb - Backbone of Storey 1
    PROCESS:     (a) path 0 -> 30 -> -30 -> 25 mm stays below yield;
                 (b)-(d) one path 0 -> 80 -> d0 -> -60 -> d0' -> 80 -> 100 mm,
                 where d0 and d0' are the zero-force points, so that each
                 panel can highlight one branch:
                 (b) elastic unloading with k0, d0 = dr - Fr / k0;
                 (c) first reload toward the unvisited side's yield point;
                 (d) reload toward the stored peak, then the backbone again.
    OUTPUTS:     fig2_rules.png in OUT.
    ASSUMPTIONS: 80 mm and -60 mm lie on the backbone beyond yield.
    """
    k = bb.k_unload
    f80, fm60 = bb.force(80.0), bb.force(-60.0)
    d0, d0b = 80.0 - f80 / k, -60.0 - fm60 / k
    pre = trace(bb, [0.0, 30.0, -30.0, 25.0])
    tr = trace(bb, [0.0, 80.0, d0, -60.0, d0b, 80.0, 100.0])

    fig, axes = plt.subplots(2, 2, figsize=(14, 9.5), sharex=True, sharey=True)
    a, b, c, e = axes.ravel()
    # INPUT:      the four panels
    # OPERATION:  backbone underlay and common styling of one panel
    # OUTPUT:     styled panel
    # STOPS WHEN: all four panels are styled
    for ax in axes.ravel():
        draw_backbone(ax, bb)  # main update: underlay
        style(ax)
        ax.set_xlim(-80, 112)
        ax.set_ylim(-2350, 2400)

    # (a) below yield: back and forth on the backbone
    draw_path(a, pre, 0, len(pre["d"]) - 1)
    a.axvspan(bb.dy_neg, bb.dy_pos, color="#f4f3ef", zorder=0)
    a.text(-77, 2230, f"elastic range  dᵧ⁻ = {num(bb.dy_neg, 1)} mm … dᵧ⁺ = {num(bb.dy_pos, 1)} mm",
           ha="left", fontsize=11, color=MUTED)  # top-left corner, clear of the backbone
    a.text(6, -1550, "Reversals before first yield\nretrace the backbone:\n"
           "no loop, no hysteretic energy\n(only Rayleigh damping)",
           fontsize=12, color=INK, va="center")
    a.set_title("① Before yield: move along the backbone")

    # (b) elastic unloading after yield
    draw_legs(b, tr, history=[], current=[0])
    draw_legs(b, tr, history=[], current=[1])
    mark(b, 80, f80, f"reversal (dᵣ, Fᵣ)\n= (80, {f80:.0f} kN)", (110, 700),
         ha="right")  # right-aligned so the label stays inside the axes
    mark(b, d0, 0, f"F = 0 at d₀ = dᵣ − Fᵣ / k₀\n= {num(d0, 1)} mm", (45, -550),
         color=MODE_COLORS[1])
    b.text(21, 650, "slope k₀", color=MODE_COLORS[1], fontsize=12, rotation=0)
    b.text(-5, -1600, "After yield, a reversal unloads\nalong a straight line with the\n"
           "initial stiffness k₀ (no degradation)", fontsize=12, color=INK, va="center")
    b.set_title("② Unload elastically with slope k₀")

    # (c) first reload toward the other side's yield point
    draw_legs(c, tr, history=[0, 1], current=[2])
    mark(c, bb.dy_neg, bb.fy_neg,
         f"target (dᵧ⁻, Fᵧ⁻) = ({num(bb.dy_neg, 1)}, {num(bb.fy_neg)})\n"
         "negative side has not yielded yet", (-15, -1800), color=MODE_COLORS[2])
    mark(c, d0, 0, "start (d₀, 0)", (45, -350), color=MODE_COLORS[1])
    c.text(15, -1200, "reload slope\n= Fₜ / (dₜ − d₀)", color=MODE_COLORS[2], fontsize=12)
    c.text(-77, 1650, "From F = 0, reload along a straight\nline to a target; on reaching it,\n"
           "continue on the backbone", fontsize=12, color=INK, va="center")
    c.set_title("③ Reload toward the yield point (side not yet yielded)")

    # (d) unload again, reload to the stored peak, then the backbone
    draw_legs(e, tr, history=[0, 1, 2], current=[3, 4, 5])
    mark(e, -60, fm60, f"reversal\n(−60, {num(fm60)})", (-28, -2060))  # kept inside the axes
    mark(e, d0b, 0, f"d₀ = {num(d0b, 1)} mm", (-45, 450), color=MODE_COLORS[1], ha="center")
    mark(e, 80, f80, f"target = stored peak\n(dₚ⁺, Fₚ⁺) = (80, {num(f80)})", (110, 550),
         color=MODE_COLORS[2], ha="right")  # right-aligned so the label stays inside the axes
    e.text(-77, 1750, "Peak-oriented: reload aims at the\nlargest earlier peak on that side;\n"
           "beyond it, follow the backbone and\nstore the new peak", fontsize=12,
           color=INK, va="center")
    e.set_title("④ Reload toward the largest earlier peak")

    mode_legend(e, modes=(0, 1, 2), loc="lower right")
    # INPUT:      bottom row / left column of panels
    # OPERATION:  axis labels on the outer panels only
    # OUTPUT:     labels set
    # STOPS WHEN: both rows / columns are labelled
    for ax in axes[1, :]:
        ax.set_xlabel("Interstorey drift δ (mm)")  # main update: x label
    for ax in axes[:, 0]:
        ax.set_ylabel("Storey shear F (kN)")
    fig.suptitle(f"Peak-oriented hysteresis, Storey 1 (k₀ = {k:.2f} kN/mm)",
                 x=0.01, ha="left", fontsize=15)
    fig.tight_layout()
    fig.savefig(OUT / "fig2_rules.png", dpi=200)
    plt.close(fig)


def fig3_nested_loops(bb):
    """
    PURPOSE:     Two-panel slide figure of the loop memory (reversal stack).
    INPUTS:      bb - Backbone of Storey 1
    PROCESS:     Common path 0 -> 80 -> -60 -> 30 mm (reload toward the peak
                 is interrupted at 30 mm), then
                 (a) 30 -> 10 -> 25 -> 90: an inner loop closes at 30 mm and
                     the interrupted reload is restored, still aimed at the peak;
                 (b) 30 -> -70: the unload from 30 mm reaches F = 0 with two
                     open reversals, so the reload aims at the older reversal
                     (-60 mm) and then continues on the backbone.
    OUTPUTS:     fig3_nested_loops.png in OUT.
    ASSUMPTIONS: The waypoints are those of README section 6.4.
    """
    k = bb.k_unload
    f80, fm60 = bb.force(80.0), bb.force(-60.0)
    d0, d0b = 80.0 - f80 / k, -60.0 - fm60 / k
    common = [0.0, 80.0, d0, -60.0, d0b, 30.0]
    ta = trace(bb, common + [10.0, 25.0, 90.0])
    tb = trace(bb, common + [-70.0])
    i30 = ta["legs"][4][1]
    f30 = ta["F"][i30]
    d0c = 30.0 - f30 / k
    f10 = f30 - k * 20.0

    fig, (a, b) = plt.subplots(1, 2, figsize=(15, 7), sharey=True)
    # INPUT:      the two panels
    # OPERATION:  backbone underlay, styling and the faint common history
    # OUTPUT:     styled panel
    # STOPS WHEN: both panels are drawn
    for ax, tr in ((a, ta), (b, tb)):
        draw_backbone(ax, bb)  # main update: underlay
        style(ax)
        draw_legs(ax, tr, history=[0, 1, 2, 3], current=[])
        draw_path(ax, tr, *tr["legs"][4], lw=3.0)
        ax.set_xlim(-85, 100)
        ax.set_ylim(-2350, 2400)
        ax.set_xlabel("Interstorey drift δ (mm)")
        mark(ax, -60, fm60, f"① reversal on the envelope\n(−60, {num(fm60)})", (-80, -2200))
        mark(ax, 30, f30, f"② reversal during reload\n(30, {num(f30)})", (-80, 1900),
             color=MODE_COLORS[2])

    # (a) inner loop 30 -> 10 -> 30, then the restored reload to the peak
    a.plot([d0b, 80], [0, f80], color=MODE_COLORS[2], lw=1.2, ls=":", zorder=2)
    draw_legs(a, ta, history=[], current=[5, 6, 7])
    mark(a, 10, f10, f"③ reversal during unload\n(10, {num(f10)}) → return\n"
         "(same k₀ line both ways)", (35, -700), color=MODE_COLORS[1])
    mark(a, 80, f80, f"peak (80, {num(f80)})\nreached → envelope", (60, 2200),
         color=MODE_COLORS[2])
    a.text(-80, 1150, "Inner loop closes at ②:\nthe interrupted reload is restored,\n"
           "still aimed at the peak (80 mm)", fontsize=12, color=INK, va="center")
    a.set_title("(a) A small inner loop does not change the main target")
    a.set_ylabel("Storey shear F (kN)")

    # (b) unload from 30 mm to F = 0, reload to the older reversal, then envelope
    draw_legs(b, tb, history=[], current=[5])
    mark(b, d0c, 0, f"F = 0 at {num(d0c, 1)} mm", (36, -350), color=MODE_COLORS[1])
    b.text(-80, 1150, "Two reversals open on the stack:\nthe reload aims at the older one, ①,\n"
           "then continues on the backbone", fontsize=12, color=INK, va="center")
    b.annotate("", xy=(-70, bb.force(-70)), xytext=(-63, bb.force(-63)),
               arrowprops=dict(arrowstyle="-|>", color=INK, lw=0))
    b.set_title("(b) Unloading past F = 0 closes the loop on ①")

    stack = ("Stack after ② (newest on top)\n"
             f"②  (30, {num(f30)})  reload\n"
             f"①  (−60, {num(fm60)})  envelope")
    b.text(98, -1050, stack, fontsize=11, color=INK,
           ha="right", va="center", multialignment="left",
           bbox=dict(boxstyle="round,pad=0.5", fc="#f4f3ef", ec=GRID))
    mode_legend(a, loc="lower right")
    fig.suptitle("Loop memory: every interrupted branch is saved and restored when its loop closes",
                 x=0.01, ha="left", fontsize=15)
    fig.tight_layout()
    fig.savefig(OUT / "fig3_nested_loops.png", dpi=200)
    plt.close(fig)


def box(ax, xy, w, h, text, mode=None, dashed=False):
    """
    PURPOSE:     Rounded box with centred text for the flow diagrams.
    INPUTS:      ax - Axes in [0, 1] x [0, 1] units; xy - box centre;
                 w, h - width and height; text - label; mode - 0-3 to take
                 that mode's colour, None for a neutral box; dashed - border style
    PROCESS:     FancyBboxPatch with a tinted fill and a coloured border.
    OUTPUTS:     None.
    ASSUMPTIONS: None.
    """
    ec = MODE_COLORS[mode] if mode is not None else MUTED
    fc = MODE_TINTS[mode] if mode is not None else "#f4f3ef"
    ax.add_patch(FancyBboxPatch((xy[0] - w / 2, xy[1] - h / 2), w, h,
                                boxstyle="round,pad=0.012,rounding_size=0.02",
                                fc=fc, ec=ec, lw=2, ls="--" if dashed else "-"))
    ax.text(xy[0], xy[1], text, ha="center", va="center", fontsize=12.5, color=INK)


def link(ax, start, end, text="", rad=0.0, text_xy=None, color=MUTED, ha="center"):
    """
    PURPOSE:     Labelled arrow between two points of a flow diagram.
    INPUTS:      ax - Axes; start, end - arrow tail and head; text - label;
                 rad - arc curvature (0 = straight); text_xy - label position
                 (default: the midpoint); color - arrow colour; ha - alignment
    PROCESS:     annotate() with an arc3 connection, then the label.
    OUTPUTS:     None.
    ASSUMPTIONS: None.
    """
    ax.annotate("", xy=end, xytext=start,
                arrowprops=dict(arrowstyle="-|>,head_length=0.7,head_width=0.35",
                                color=color, lw=1.6,
                                connectionstyle=f"arc3,rad={rad}"))
    if text:
        tx = text_xy or ((start[0] + end[0]) / 2, (start[1] + end[1]) / 2)
        ax.text(*tx, text, ha=ha, va="center", fontsize=11.5, color=INK)


def fig4_state_machine():
    """
    PURPOSE:     Slide figure of the four modes and every transition between them.
    INPUTS:      None.
    PROCESS:     Boxes for modes 0-3 and the 'restore saved branch' step,
                 arrows for the transitions of peak_oriented_step_ID2433.m
                 (README section 6.2-6.3), labelled with their triggers.
    OUTPUTS:     fig4_state_machine.png in OUT.
    ASSUMPTIONS: Positions are tuned by eye for a 16:9 slide.
    """
    fig, ax = plt.subplots(figsize=(14, 7.875))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    W, H = 0.20, 0.15
    env, unl, rel, ret, res = (0.13, 0.50), (0.50, 0.80), (0.50, 0.20), (0.86, 0.80), (0.86, 0.20)
    box(ax, env, W, H, "ENVELOPE  (0)\nF = backbone(δ)", 0)
    box(ax, unl, W, H, "UNLOAD  (1)\nF = Fᵣ + k₀ (δ − dᵣ)", 1)
    box(ax, rel, W, H, "RELOAD  (2)\nstraight line\n(d₀, 0) → (dₜ, Fₜ)", 2)
    box(ax, ret, W, H, "RETURN  (3)\nsame k₀ line,\nback to (dᵣ, Fᵣ)", 3)
    box(ax, res, W, H, "RESTORE\nsaved branch\n(pop the stack)", None, dashed=True)

    # self-loop on the envelope (reversal before first yield)
    link(ax, (env[0] - 0.05, env[1] + H / 2), (env[0] + 0.05, env[1] + H / 2),
         rad=-1.6)
    ax.text(env[0], env[1] + H / 2 + 0.19, "reversal before first yield:\nretrace backbone",
            ha="center", va="center", fontsize=11.5, color=INK)
    link(ax, (env[0] + W / 2, env[1] + 0.03), (unl[0] - W / 2, unl[1] - 0.02),
         "reversal after first yield\npush branch on stack", rad=-0.15,
         text_xy=(0.25, 0.89), ha="center", color=MODE_COLORS[1])
    link(ax, (unl[0] - 0.04, unl[1] - H / 2), (rel[0] - 0.04, rel[1] + H / 2),
         "F reaches 0", text_xy=(0.37, 0.50), color=MODE_COLORS[2])
    link(ax, (rel[0] + 0.04, rel[1] + H / 2), (unl[0] + 0.04, unl[1] - H / 2),
         "reversal:\nnested loop,\npush branch", text_xy=(0.625, 0.50), color=MODE_COLORS[1])
    link(ax, (rel[0] - W / 2, rel[1] + 0.02), (env[0] + W / 2, env[1] - 0.03),
         "target reached:\npeak or yield point\n→ clear stack", rad=-0.15,
         text_xy=(0.20, 0.22), color=INK)
    link(ax, (unl[0] + W / 2, unl[1] + 0.03), (ret[0] - W / 2, ret[1] + 0.03),
         "reversal", text_xy=(0.68, 0.875), color=MODE_COLORS[3])
    link(ax, (ret[0] - W / 2, ret[1] - 0.03), (unl[0] + W / 2, unl[1] - 0.03),
         "reversal", text_xy=(0.68, 0.725), color=MODE_COLORS[1])
    link(ax, (ret[0], ret[1] - H / 2), (res[0], res[1] + H / 2),
         "saved reversal\npoint reached", text_xy=(0.93, 0.50), color=MUTED)
    link(ax, (rel[0] + W / 2, rel[1]), (res[0] - W / 2, res[1]),
         "nested target\nreached", text_xy=(0.665, 0.265), color=MUTED)
    ax.text(res[0], res[1] - H / 2 - 0.05, "→ continue on the branch\nthat the loop interrupted",
            ha="center", va="top", fontsize=11.5, color=MUTED)
    ax.text(0.0, 0.98, "Four modes, one state per storey; one solver step may pass several events",
            fontsize=15, color=INK, va="top")
    fig.tight_layout()
    fig.savefig(OUT / "fig4_state_machine.png", dpi=200)
    plt.close(fig)


def fig5_validation_storey1():
    """
    PURPOSE:     Slide figure: ROM law vs frame model on the same drift history.
    INPUTS:      None (reads REPLAY/replay_story1.csv, written by
                 replay_and_tests/replay_cyclic_pushover_hysteresis_ID2433.m).
    PROCESS:     Storey 1 frame-model force and ROM force against the replayed
                 drift: full protocol (left) and the cycles up to 2 % storey
                 drift, the earthquake range (right).
    OUTPUTS:     fig5_validation_storey1.png in OUT.
    ASSUMPTIONS: The replay used the storey_targeted_patterns backbone.
    """
    df = pd.read_csv(REPLAY / "replay_story1.csv")
    zoom = df["target_story_drift"].abs() <= 0.02 + 1e-9
    fig, axes = plt.subplots(1, 2, figsize=(15, 6.5))
    # INPUT:      two views of the replay table
    # OPERATION:  overlay frame-model and ROM loops in one panel
    # OUTPUT:     panel drawn
    # STOPS WHEN: both panels are drawn
    for ax, part, title in ((axes[0], df, "Full cyclic protocol (to 315 mm)"),
                            (axes[1], df[zoom], "Cycles up to 2 % storey drift")):
        ax.plot(part["drift_mm"], part["F_ref_kN"], color=FRAME_COLOR, lw=1.3,
                label="Frame model (OpenSees)")
        ax.plot(part["drift_mm"], part["F_rom_kN"], color=ROM_COLOR, lw=1.3, ls="--",
                label="ROM peak-oriented law")  # main update: ROM loop
        ax.set_title(title)
        ax.set_xlabel("Interstorey drift δ (mm)")
        style(ax)
    axes[0].set_ylabel("Storey shear F (kN)")
    axes[0].legend(loc="upper left", frameon=False)
    fig.suptitle("Storey 1: same drift history into both models (storey-targeted backbone)",
                 x=0.01, ha="left", fontsize=15)
    fig.tight_layout()
    fig.savefig(OUT / "fig5_validation_storey1.png", dpi=200)
    plt.close(fig)


def fig6_energy_ratio():
    """
    PURPOSE:     Slide figure of the dissipated-energy ratio ROM / frame per storey.
    INPUTS:      None (reads REPLAY/replay_metrics.json from
                 plot_hysteresis_replay_ID2433.py).
    PROCESS:     Dot plot of E(ROM)/E(frame) for the whole protocol and for
                 the cycles up to 2 % storey drift (a ratio, so no bars from a
                 truncated baseline); reference line at 1 and a ±15 % band;
                 the value printed beside each dot.
    OUTPUTS:     fig6_energy_ratio.png in OUT.
    ASSUMPTIONS: Energies are trapezoidal path integrals of F dδ.
    """
    m = json.loads((REPLAY / "replay_metrics.json").read_text())
    s = np.arange(1, 6)
    r2 = np.array([m[str(i)]["energy_ratio_up_to_2pct"] for i in s])
    rt = np.array([m[str(i)]["energy_ratio_total"] for i in s])
    fig, ax = plt.subplots(figsize=(12, 6))
    ax.axhspan(0.85, 1.15, color="#f4f3ef", zorder=0)
    ax.axhline(1.0, color=MUTED, lw=1)
    # INPUT:      the two series (ratio up to 2 %, ratio over the full path)
    # OPERATION:  one row of dots with value labels
    # OUTPUT:     markers and text on ax
    # STOPS WHEN: both series are drawn
    for off, vals, col, mk, lab in (
            (-0.12, r2, "#2a78d6", "o", "Cycles up to 2 % drift (earthquake range)"),
            (0.12, rt, "#1baf7a", "s", "Full protocol (to 6-8 % drift)")):
        ax.plot(s + off, vals, mk, ms=13, color=col, mec="white", mew=2, label=lab,
                zorder=3)  # main update: dots
        # INPUT:      vals - one ratio per storey
        # OPERATION:  print one value beside its dot
        # OUTPUT:     text on ax
        # STOPS WHEN: all five values are printed
        for x, v in zip(s + off, vals):
            ax.text(x + np.sign(off) * 0.08, v, f"{v:.2f}", ha="left" if off > 0 else "right",
                    va="center", fontsize=11, color=INK)  # main update: label
    ax.set_xticks(s, [f"Storey {i}" for i in s])
    ax.set_xlim(0.5, 5.5)
    ax.set_ylim(0.8, 1.12)
    ax.set_ylabel("E(ROM) / E(frame)")
    ax.set_title("Dissipated hysteretic energy, same drift history (shaded: ±15 %)")
    ax.legend(frameon=False, loc="lower center", ncol=2)
    ax.grid(True, axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "fig6_energy_ratio.png", dpi=200)
    plt.close(fig)


def fig7_trial_commit():
    """
    PURPOSE:     Slide figure of how the S-function calls the law in Simulink.
    INPUTS:      None.
    PROCESS:     Flow: committed state -> Outputs() at every ode45 stage (trial,
                 state untouched) -> step accepted? -> Update() commits, or the
                 step is retried from the same committed state.
    OUTPUTS:     fig7_trial_commit.png in OUT.
    ASSUMPTIONS: Describes story_restoring_forces_sfun_ID2433.m.
    """
    fig, ax = plt.subplots(figsize=(14, 6))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    A, B, C, D, E = (0.10, 0.55), (0.36, 0.55), (0.60, 0.55), (0.86, 0.78), (0.86, 0.30)
    box(ax, A, 0.17, 0.22, "Committed state Sₙ\n(5 storeys, in the\nS-function DWork)")
    box(ax, B, 0.24, 0.30, "Outputs()  every ode45 stage\nδ trial → peak_oriented_step\n"
        "(δ, Sₙ) → F trial, S trial\nSₙ is not changed")
    box(ax, C, 0.15, 0.18, "step accepted\nby ode45?")
    box(ax, D, 0.20, 0.20, "Update()  commit\nSₙ₊₁ = S trial\nat tₙ₊₁")
    box(ax, E, 0.20, 0.20, "rejected: smaller\nstep, trials again\nfrom the same Sₙ")
    link(ax, (A[0] + 0.085, A[1]), (B[0] - 0.12, B[1]))
    link(ax, (B[0] + 0.12, B[1]), (C[0] - 0.075, C[1]))
    link(ax, (C[0] + 0.075, C[1] + 0.04), (D[0] - 0.10, D[1]), "yes", text_xy=(0.70, 0.71))
    link(ax, (C[0] + 0.075, C[1] - 0.04), (E[0] - 0.10, E[1]), "no", text_xy=(0.70, 0.38))
    link(ax, (E[0] - 0.02, E[1] - 0.10), (B[0], B[1] - 0.15), rad=-0.25)
    link(ax, (D[0], D[1] + 0.10), (A[0], A[1] + 0.11), "next step", rad=0.18,
         text_xy=(0.48, 0.97))
    ax.text(0.0, 0.06, "Why: ode45 evaluates about six trial points per step and can reject a step. "
            "If the trials wrote the history,\nthe spring would remember reversals that never "
            "happened. Each storey keeps its own state.", fontsize=12, color=MUTED, va="bottom")
    fig.tight_layout()
    fig.savefig(OUT / "fig7_trial_commit.png", dpi=200)
    plt.close(fig)


def main():
    """
    PURPOSE:     Build every slide figure of the hysteresis explanation.
    INPUTS:      None.
    PROCESS:     Load the active backbone set, take Storey 1, draw figures 1-7.
    OUTPUTS:     Seven PNG files in docs/presentation_hysteresis/; returns their paths.
    ASSUMPTIONS: The replay folder exists for figures 5 and 6.
    """
    OUT.mkdir(parents=True, exist_ok=True)
    bb = load_backbone(BACKBONE_SET)[STOREY - 1]
    fig1_backbone(bb)
    fig2_rules(bb)
    fig3_nested_loops(bb)
    fig4_state_machine()
    fig5_validation_storey1()
    fig6_energy_ratio()
    fig7_trial_commit()
    return sorted(OUT.glob("fig*.png"))


if __name__ == "__main__":
    # INPUT:      paths returned by main()
    # OPERATION:  print one written file
    # OUTPUT:     console line
    # STOPS WHEN: every file is printed
    for p in main():
        print(p)  # main update: report
