# -*- coding: utf-8 -*-
"""Schematic of how the ID2433 HF and IF models idealise a column, joint and base.

Draws Figure 1 of the HF-vs-IF report for the storey-1 interior column line:
  (a) HF fibre model - fibre hinge regions of length Lp at the member ends,
      fibre sections along the member, a rigid joint block of real size and a
      fixed base; inset: the fibre section.
  (b) IF model - elastic members with IMK rotational springs at the member
      ends, an elastic Joint2D panel, and a footing spring in series with the
      column-base hinge; inset: the IMK backbone and its parameters.
Purely illustrative: no analysis is run and the IF model is not touched.

    python plot_model_schematic.py
"""
import pathlib

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Rectangle

OUT = pathlib.Path('outputs/report/model_schematic.png')
COL_W = 0.55       # m, interior column width, storeys 1-3
BEAM_D = 0.75      # m, beam depth
CLEAR_1 = 3.75     # m, storey-1 clear column height (base to beam soffit)
LP_COL = 0.336     # m, HF hinge length of column 30102 (Mattock, model_builder)
LP_COL2 = 0.322    # m, HF hinge length of column 30202
LP_BEAM = 0.53     # m, HF hinge length drawn for the floor-1 beams (approximate)
BEAM_L = 2.4       # m, length of beam stub drawn on each side of the joint
TOP = 6.2          # m, height at which the storey-2 column is cut
HF_C, IF_C, GREY = '#C0392B', '#1E8449', '#5D6D7E'
FILL = '#FBEEE6'   # light fill for fibre members


def spring(ax, x, y, r=0.16, color='k'):
    """Draw a rotational-spring symbol (a small spiral).

    PURPOSE:     Mark a zero-length rotational spring on the schematic.
    INPUTS:      ax - matplotlib Axes; x, y - centre of the symbol (m, plot
                 units); r - outer radius of the spiral (m); color - line colour.
    PROCESS:     Plots an Archimedean spiral r(t) = r*t/t_end over 1.6 turns.
    OUTPUTS:     None; draws on ax.
    ASSUMPTIONS: Symbol only; size is not to scale.
    """
    # INPUT:      t - spiral angle, rad, shape (120,)
    # OPERATION:  vectorised polar-to-Cartesian conversion of each spiral point
    # OUTPUT:     xs, ys - spiral coordinates, m, shape (120,)
    # STOPS WHEN: all 120 angles are converted (vectorised, no explicit loop)
    t = np.linspace(0.0, 3.2 * np.pi, 120)
    xs = x + r * t / t[-1] * np.cos(t)   # main update: spiral x
    ys = y + r * t / t[-1] * np.sin(t)
    ax.plot(xs, ys, color=color, lw=1.8, zorder=5)


def fixed_base(ax, x0, x1, y):
    """Draw a fixed support: a ground line with hatching below it.

    PURPOSE:     Show a fixed boundary condition.
    INPUTS:      ax - matplotlib Axes; x0, x1 - ends of the ground line (m);
                 y - level of the ground line (m).
    PROCESS:     Draws the line, then short inclined hatch strokes under it.
    OUTPUTS:     None; draws on ax.
    ASSUMPTIONS: Symbol only.
    """
    ax.plot([x0, x1], [y, y], color='k', lw=2.2)
    # INPUT:      x0, x1 - extent of the ground line, m
    # OPERATION:  draw one inclined hatch stroke below the line
    # OUTPUT:     nine strokes on ax
    # STOPS WHEN: all nine stroke positions are drawn
    for xs in np.linspace(x0 + 0.1, x1, 9):
        ax.plot([xs, xs - 0.16], [y, y - 0.18], color='k', lw=1.0)  # main update: stroke


def note(ax, text, xy, xytext, color='k'):
    """Annotate a point with an arrow and a short label.

    PURPOSE:     Label one feature of the schematic.
    INPUTS:      ax - Axes; text - label; xy - arrow tip (m); xytext - label
                 position (m); color - text and arrow colour.
    PROCESS:     matplotlib annotate with a thin arrow.
    OUTPUTS:     None; draws on ax.
    ASSUMPTIONS: Positions are chosen by hand for this layout.
    """
    ax.annotate(text, xy=xy, xytext=xytext, fontsize=9.5, color=color, va='center',
                arrowprops=dict(arrowstyle='->', color=color, lw=1.0))


def hf_panel(ax):
    """Draw panel (a): the HF fibre idealisation.

    PURPOSE:     Show fibre hinge regions, rigid joint block and fixed base.
    INPUTS:      ax - matplotlib Axes with equal aspect.
    PROCESS:     Draws the storey-1 column, the joint block, the cut storey-2
                 column and two beam stubs as rectangles; hatches the hinge
                 regions Lp at the member ends; adds the base and labels.
    OUTPUTS:     None; draws on ax.
    ASSUMPTIONS: Geometry to scale except the beam stubs, which are cut.
    """
    h = COL_W / 2
    j0, j1 = CLEAR_1, CLEAR_1 + BEAM_D
    members = [Rectangle((-h, 0), COL_W, CLEAR_1),                 # storey-1 column
               Rectangle((-h, j1), COL_W, TOP - j1),               # storey-2 column
               Rectangle((-h - BEAM_L, j0), BEAM_L, BEAM_D),       # left beam
               Rectangle((h, j0), BEAM_L, BEAM_D)]                 # right beam
    hinges = [Rectangle((-h, 0), COL_W, LP_COL), Rectangle((-h, j0 - LP_COL), COL_W, LP_COL),
              Rectangle((-h, j1), COL_W, LP_COL2), Rectangle((-h - LP_BEAM, j0), LP_BEAM, BEAM_D),
              Rectangle((h, j0), LP_BEAM, BEAM_D)]
    # INPUT:      members - member outlines (Rectangle), m
    # OPERATION:  style and add one member rectangle
    # OUTPUT:     four filled member outlines on ax
    # STOPS WHEN: every member is drawn
    for r in members:
        r.set(facecolor=FILL, edgecolor='k', lw=1.2)
        ax.add_patch(r)  # main update: member drawn
    # INPUT:      hinges - hinge regions (Rectangle) of length Lp, m
    # OPERATION:  style and add one hatched hinge region
    # OUTPUT:     five hatched hinge regions on ax
    # STOPS WHEN: every hinge region is drawn
    for r in hinges:
        r.set(facecolor='#F5B7B1', edgecolor=HF_C, hatch='////', lw=1.0)
        ax.add_patch(r)  # main update: hinge drawn
    ax.add_patch(Rectangle((-h, j0), COL_W, BEAM_D, facecolor='#839192', edgecolor='k', lw=1.2))
    fixed_base(ax, -0.85, 0.85, 0.0)
    note(ax, 'fibre hinge region\n$L_p$ = 336 mm (Mattock),\nHingeRadau integration',
         (-h, 0.17), (-2.85, 0.75), HF_C)
    note(ax, 'fibre sections along the\nwhole member (force-based\nelement)', (-h, 1.9),
         (-2.85, 1.85))
    note(ax, 'rigid joint block of\nreal size (default)', (-h + 0.05, j0 + 0.55), (-2.75, 5.35))
    note(ax, 'beam hinge region $L_p$', (-h - LP_BEAM / 2, j0 + 0.05), (-2.85, 2.95), HF_C)
    ax.text(0.0, -0.45, 'fixed base', ha='center', fontsize=9.5)
    ax.set_title('(a) HF: fibre hinges, rigid joint, fixed base', fontsize=12, color=HF_C)


def section_inset(ax):
    """Draw the fibre-section inset of panel (a).

    PURPOSE:     Show what a fibre section contains: cover, confined core, bars.
    INPUTS:      ax - inset Axes.
    PROCESS:     Draws a 550 x 550 mm square, its confined core, a fibre grid
                 in the core and 12 bars on the core perimeter.
    OUTPUTS:     None; draws on ax.
    ASSUMPTIONS: Bar count and grid density are illustrative.
    """
    ax.add_patch(Rectangle((0, 0), 550, 550, facecolor='#FDEBD0', edgecolor='k', lw=1))
    ax.add_patch(Rectangle((50, 50), 450, 450, facecolor='#F5B7B1', edgecolor='k', lw=1))
    # INPUT:      grid positions inside the core, mm
    # OPERATION:  draw one horizontal and one vertical fibre grid line
    # OUTPUT:     a 9 x 9 fibre grid inside the core
    # STOPS WHEN: all eight interior grid positions are drawn
    for g in np.linspace(50, 500, 10)[1:-1]:
        ax.plot([50, 500], [g, g], color='#C0392B', lw=0.4)   # main update: grid line
        ax.plot([g, g], [50, 500], color='#C0392B', lw=0.4)
    bars = [(x, y) for x in (70, 203, 347, 480) for y in (70, 480)] + \
           [(x, y) for x in (70, 480) for y in (203, 347)]
    # INPUT:      bars - bar centres, mm, 12 positions
    # OPERATION:  draw one bar as a filled circle
    # OUTPUT:     12 bar symbols
    # STOPS WHEN: every bar is drawn
    for x, y in bars:
        ax.add_patch(Circle((x, y), 17, color='k'))  # main update: bar drawn
    ax.set(xlim=(-20, 570), ylim=(-20, 570), aspect='equal')
    ax.axis('off')
    ax.set_title('fibre section:\ncore Concrete04, cover\nConcrete02IS, Steel02 bars',
                 fontsize=8.5)


def if_panel(ax):
    """Draw panel (b): the IF lumped-plasticity idealisation.

    PURPOSE:     Show elastic members with IMK springs, the Joint2D panel and
                 the footing spring in series with the column-base hinge.
    INPUTS:      ax - matplotlib Axes with equal aspect.
    PROCESS:     Draws members as thick lines, springs as spirals at member
                 ends, the joint panel as a dashed square with a spring inside,
                 the base chain ground - footing spring - IMK hinge - column.
    OUTPUTS:     None; draws on ax.
    ASSUMPTIONS: Springs are zero-length in the model; drawn with a gap here.
    """
    h = COL_W / 2
    j0, j1 = CLEAR_1, CLEAR_1 + BEAM_D
    ym = j0 + BEAM_D / 2
    lines = [((0, 0), (0, 0.18)), ((0, 0.40), (0, 0.55)),        # base chain links
             ((0, 0.78), (0, j0 - 0.40)),                          # storey-1 column
             ((0, j1 + 0.40), (0, TOP)),                           # storey-2 column
             ((-h - 0.36, ym), (-h - BEAM_L, ym)), ((h + 0.36, ym), (h + BEAM_L, ym))]
    # INPUT:      lines - start and end points of each elastic member, m
    # OPERATION:  draw one elastic element as a thick line
    # OUTPUT:     six line segments on ax
    # STOPS WHEN: every segment is drawn
    for (x0, y0), (x1, y1) in lines:
        ax.plot([x0, x1], [y0, y1], color=GREY, lw=4.5, solid_capstyle='butt')  # main update
    springs = [(0, 0.29, '#7D3C98'), (0, 0.665, IF_C), (0, j0 - 0.22, IF_C),
               (0, j1 + 0.22, IF_C), (-h - 0.20, ym, IF_C), (h + 0.20, ym, IF_C)]
    # INPUT:      springs - (x, y, colour) of each zero-length spring, m
    # OPERATION:  draw one spring symbol
    # OUTPUT:     six spring symbols on ax
    # STOPS WHEN: every spring is drawn
    for x, y, c in springs:
        spring(ax, x, y, color=c)  # main update: spring drawn
    ax.add_patch(Rectangle((-h, j0), COL_W, BEAM_D, facecolor='none', edgecolor='k',
                           ls='--', lw=1.2))
    spring(ax, 0.0, ym, r=0.2, color='#2471A3')
    fixed_base(ax, -0.85, 0.85, 0.0)
    note(ax, 'IMK rotational spring\n(IMKPeakOriented), parameters\nfrom Haselton et al. equations',
         (0.16, j0 - 0.22), (0.75, 2.75), IF_C)
    note(ax, 'elastic element,\n$EI_{eff}$ = 0.35-0.64 $EI_g$', (0.05, 1.7), (0.75, 1.55))
    note(ax, 'Joint2D panel:\nelastic rotational\nspring, no strength limit', (-0.2, ym),
         (-2.75, 5.35), '#2471A3')
    note(ax, 'column-base IMK hinge', (0.16, 0.665), (0.75, 0.85), IF_C)
    note(ax, 'footing rotational spring', (0.16, 0.29), (0.75, 0.25), '#7D3C98')
    ax.set_title('(b) IF: IMK springs, elastic joint panel, footing spring', fontsize=12,
                 color=IF_C)


def imk_inset(ax):
    """Draw the IMK backbone inset of panel (b).

    PURPOSE:     Show the meaning of My, Mc/My, theta_p, theta_pc and residual.
    INPUTS:      ax - inset Axes.
    PROCESS:     Plots the monotonic IMK backbone for the storey-3 interior
                 column values (Mc/My 1.175, theta_p 0.039, theta_pc 0.087,
                 residual 5% of My) with a nominal yield rotation of 0.008.
    OUTPUTS:     None; draws on ax.
    ASSUMPTIONS: theta_y is illustrative; rotations in rad.
    """
    ty, tp, tpc, mc, res = 0.008, 0.039, 0.087, 1.175, 0.05
    t_res = ty + tp + tpc * (1 - res / mc)          # rotation where residual is reached
    th = [0, ty, ty + tp, t_res, 0.16]
    m = [0, 1.0, mc, res, res]
    ax.plot(th, m, color=IF_C, lw=2)
    ax.plot([ty + tp, ty + tp + tpc], [mc, 0], color=IF_C, lw=0.8, ls=':')
    ax.text(0.001, 1.12, '$M_y$', fontsize=8.5)
    ax.annotate('$M_c \\approx 1.17 M_y$', (ty + tp, mc), (0.052, 1.28), fontsize=8.5)
    ax.annotate('', (ty, 0.85), (ty + tp, 0.85), arrowprops=dict(arrowstyle='<->', lw=0.8))
    ax.text(ty + tp / 2, 0.70, '$\\theta_p$', fontsize=8.5, ha='center')
    ax.annotate('', (ty + tp, -0.08), (ty + tp + tpc, -0.08),
                arrowprops=dict(arrowstyle='<->', lw=0.8))
    ax.text(ty + tp + tpc / 2, -0.02, '$\\theta_{pc}$', fontsize=8.5, ha='center')
    ax.text(0.158, 0.2, '5% residual', fontsize=7.5, ha='right')
    ax.set(xlim=(0, 0.16), ylim=(-0.15, 1.45), xticks=[], yticks=[])
    ax.set_xlabel('rotation', fontsize=8.5)
    ax.set_ylabel('$M/M_y$', fontsize=8.5)
    ax.set_title('IMK backbone', fontsize=8.5)


def main():
    """Assemble and save the two-panel schematic.

    PURPOSE:     Produce outputs/report/model_schematic.png (report Figure 1).
    INPUTS:      none.
    PROCESS:     Creates two equal-aspect panels, draws each idealisation and
                 its inset, and saves the figure at 160 dpi.
    OUTPUTS:     None; writes the PNG and prints its path.
    ASSUMPTIONS: Run from high_fidelity_ID2433.
    """
    fig, (a, b) = plt.subplots(1, 2, figsize=(13, 6.6))
    # INPUT:      a, b - the two panel Axes
    # OPERATION:  set the common extent, aspect and hide the axes frame
    # OUTPUT:     both panels share the same drawing window
    # STOPS WHEN: both panels are configured
    for ax in (a, b):
        ax.set(xlim=(-3.0, 3.3), ylim=(-0.7, 6.5), aspect='equal')  # main update: extent
        ax.axis('off')
    hf_panel(a)
    if_panel(b)
    section_inset(a.inset_axes([0.64, 0.10, 0.30, 0.30]))
    imk_inset(b.inset_axes([0.69, 0.68, 0.29, 0.25]))
    fig.tight_layout()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=160)
    plt.close(fig)
    print('written:', OUT)


if __name__ == '__main__':
    main()
