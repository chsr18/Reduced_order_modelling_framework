# -*- coding: utf-8 -*-
"""Extract IMK backbone parameters from the HF fibre columns, per storey.

The intermediate-fidelity model represents each column end with an
``IMKPeakOriented`` spring whose backbone is (My, theta_p, Mc/My, theta_pc).
Its ``My`` already agrees with the fibre sections to within a few percent, but
its post-capping branch does not: the IF frame holds full strength to 3.5% roof
drift while the HF frame has lost 20% by 1.77%.

This script computes, for every column, the fibre section moment-curvature at
that column's own gravity axial load, converts curvature to hinge rotation with
the same plastic hinge length the HF model uses for HingeRadau, and reports the
IMK parameters implied by that backbone so the IF springs can be refitted.

    python extract_imk_backbones.py
"""
import json

import openseespy.opensees as op

import model_builder as mb
import rc_section_data as rc
from check_storey3 import gravity_axial_loads

# IF model values, read from ../intermidiate_fidelity_ID2433_lumped_plasticity/model_builder.py:
# storey -> (exterior, interior) for theta_p (thetaCap) and theta_pc.
IF_THETA_P = {1: (0.049606906, 0.040752792), 2: (0.052950958, 0.039932316),
              3: (0.054926256, 0.038917960), 4: (0.061925422, 0.043530877),
              5: (0.052593372, 0.046232071)}
IF_THETA_PC = {1: (0.100000000, 0.052574000), 2: (0.100000000, 0.067624152),
               3: (0.100000000, 0.086865250), 4: (0.100000000, 0.100000000),
               5: (0.100000000, 0.100000000)}
IF_MC_MY = {1: (1.170655948, 1.155804162), 2: (1.177576829, 1.165606480),
            3: (1.184484957, 1.175438672), 4: (1.187884665, 1.181199781),
            5: (1.196578593, 1.193206938)}


def moment_rotation(sec, axial_kN, lp, n_steps=1500, max_curv=9.0e-4):
    """Moment-rotation backbone of one column hinge at its gravity axial load.

    PURPOSE:     Produce the M-theta curve an IMK spring would have to
                 reproduce, using the same section, axial load and plastic
                 hinge length as the high-fidelity frame model.
    INPUTS:      sec - section dict from rc_section_data.columns(), with b, d,
                 core_y, core_z in mm, bars as (y mm, z mm, area mm2), and
                 Mander fcc (kN/mm2), epscc, epscu (strains); axial_kN - axial
                 force in kN, compression negative; lp - plastic hinge length
                 in mm, the HingeRadau end weight the frame model uses;
                 n_steps - number of curvature increments; max_curv - largest
                 curvature in 1/mm.
    PROCESS:     Builds a single-section zeroLengthSection with the same
                 materials and patch layout as model_builder, applies the axial
                 load, then imposes curvature under displacement control.
                 Rotation is theta = curvature * lp, which is the rotation the
                 HingeRadau end integration point accumulates.
    OUTPUTS:     tuple (thetas, moments); thetas in radians, moments in kN-mm,
                 both lists in increasing-curvature order, truncated where the
                 solver fails.
    ASSUMPTIONS: Section-level response only, so no member shear, no bar slip
                 and no bar buckling. The five patch calls duplicate the layout
                 in model_builder; bar positions and Mander properties come
                 from the same rc_section_data source.
    """
    op.wipe()
    op.model('basic', '-ndm', 2, '-ndf', 3)
    op.uniaxialMaterial('Concrete02IS', 1, mb.EC0, -mb.FCK_KN_MM2, mb.EPS_C0,
                        0.0, mb.EPS_CU, 0.1, 0.0, mb.EC0)
    op.uniaxialMaterial('Concrete04', 2, -sec['fcc'], -sec['epscc'],
                        -sec['epscu'], mb.EC0)
    op.uniaxialMaterial('Steel01', 3, mb.FY, mb.ES, mb.STEEL_HARDENING)

    b, d, yc, zc = sec['b'], sec['d'], sec['core_y'], sec['core_z']
    op.section('Fiber', 1)
    op.patch('rect', 2, mb.N_FIB_DEPTH, mb.N_FIB_WIDTH, -yc, -zc, yc, zc)
    op.patch('rect', 1, mb.N_FIB_COVER, mb.N_FIB_WIDTH, yc, -b/2, d/2, b/2)
    op.patch('rect', 1, mb.N_FIB_COVER, mb.N_FIB_WIDTH, -d/2, -b/2, -yc, b/2)
    op.patch('rect', 1, mb.N_FIB_DEPTH, mb.N_FIB_COVER, -yc, -b/2, yc, -zc)
    op.patch('rect', 1, mb.N_FIB_DEPTH, mb.N_FIB_COVER, -yc, zc, yc, b/2)
    # INPUT:      sec['bars'] - [(y mm, z mm, area mm2)] longitudinal bars
    # OPERATION:  add one reinforcing bar as a discrete steel fibre
    # OUTPUT:     steel fibres appended to section 1
    # STOPS WHEN: every bar in the schedule has been added
    for y, z, area in sec['bars']:
        op.fiber(y, z, area, 3)  # main update: one steel fibre

    op.node(1, 0.0, 0.0); op.node(2, 0.0, 0.0)
    op.fix(1, 1, 1, 1); op.fix(2, 0, 1, 0)
    op.element('zeroLengthSection', 1, 1, 2, 1)
    op.timeSeries('Constant', 1); op.pattern('Plain', 1, 1)
    op.load(2, axial_kN, 0.0, 0.0)
    op.system('BandGeneral'); op.numberer('Plain'); op.constraints('Transformation')
    op.test('NormDispIncr', 1.0e-9, 200); op.algorithm('Newton')
    op.integrator('LoadControl', 0.0); op.analysis('Static')
    if op.analyze(1) != 0:
        raise RuntimeError('axial step failed')

    op.timeSeries('Linear', 2); op.pattern('Plain', 2, 2)
    op.load(2, 0.0, 0.0, 1.0)
    op.integrator('DisplacementControl', 2, 3, max_curv / n_steps)

    thetas, moments = [], []
    # INPUT:      imposed curvature increments of max_curv/n_steps, 1/mm
    # OPERATION:  advance one curvature step and record hinge rotation and moment
    # OUTPUT:     thetas (rad) and moments (kN-mm), appended in order
    # STOPS WHEN: the solver fails or n_steps increments are done
    for _ in range(n_steps):
        if op.analyze(1) != 0:
            break
        thetas.append(op.nodeDisp(2, 3) * lp)  # main update: hinge rotation
        moments.append(op.getTime())
    return thetas, moments


def imk_parameters(thetas, moments, my_strain_rotation):
    """Reduce a moment-rotation curve to IMK backbone parameters.

    PURPOSE:     Turn the fibre hinge backbone into the four numbers an
                 IMKPeakOriented spring needs, so the IF springs can be refit.
    INPUTS:      thetas - hinge rotations in radians, increasing; moments -
                 moments in kN-mm at those rotations; my_strain_rotation -
                 rotation in radians at first longitudinal bar yield.
    PROCESS:     Mc and theta_cap are the peak moment and its rotation.
                 theta_p is theta_cap minus the yield rotation. The post-
                 capping slope is fitted between the capping point and the
                 rotation where the moment has fallen to 80% of Mc, and
                 theta_pc is Mc divided by the magnitude of that slope, i.e.
                 the rotation that branch needs to reach zero moment.
    OUTPUTS:     dict with Mc (kN-mm), theta_cap, theta_p, theta_pc (radians),
                 slope (kN-mm per radian, negative) and reached_80 (bool).
    ASSUMPTIONS: The descending branch is close enough to linear between Mc and
                 0.8 Mc for a secant to represent it; if 0.8 Mc is never
                 reached the slope uses the last recorded point and theta_pc is
                 an upper bound.
    """
    mc = max(moments)
    i_cap = moments.index(mc)
    theta_cap = thetas[i_cap]

    # INPUT:      moments/thetas beyond the capping point, kN-mm and rad
    # OPERATION:  walk forward until the moment has dropped to 80% of Mc
    # OUTPUT:     i_end - index of the 80% point, or the last recorded index
    # STOPS WHEN: the moment falls to 0.8*Mc or the record ends
    i_end, reached = len(moments) - 1, False
    for i in range(i_cap, len(moments)):
        if moments[i] <= 0.8 * mc:
            i_end, reached = i, True  # main update: post-capping end point
            break

    d_theta = thetas[i_end] - theta_cap
    slope = (moments[i_end] - mc) / d_theta if d_theta > 0 else float('-inf')
    theta_pc = mc / abs(slope) if slope < 0 else float('inf')
    return dict(Mc=mc, theta_cap=theta_cap,
                theta_p=max(theta_cap - my_strain_rotation, 0.0),
                theta_pc=theta_pc, slope=slope, reached_80=reached)


def main():
    """Report HF-implied IMK parameters for all twenty columns.

    PURPOSE:     Give the per-storey post-capping slope and theta_pc needed to
                 refit the intermediate-fidelity springs.
    INPUTS:      none.
    PROCESS:     Reads gravity axial loads and HingeRadau hinge lengths from
                 the HF model, runs a moment-rotation analysis per column, and
                 tabulates the IMK parameters against the IF values.
    OUTPUTS:     None; prints a table and writes outputs/imk_backbones.json.
    ASSUMPTIONS: Rotation equals curvature times the hinge length, which is the
                 HingeRadau idealisation the HF frame model already uses.
    """
    loads, model = gravity_axial_loads()
    lps = {int(k): v for k, v in model['hinge_lengths_mm'].items()
           if str(k).startswith('30')}
    sections = rc.columns(eps_su=0.10)
    by_tag = {s['element']: s for s in sections.values()}
    eps_y = mb.FY / mb.ES
    out = {}

    print('IMK BACKBONE FROM HF FIBRE HINGES  (rotation = curvature x Lp)')
    print(f"{'ele':>7}{'st':>4}{'Lp':>7}{'My':>8}{'Mc':>8}{'Mc/My':>7}"
          f"{'th_p':>8}{'th_pc':>8}{'slope':>11}   |   "
          f"{'IF Mc/My':>9}{'IF th_p':>9}{'IF th_pc':>9}")
    # INPUT:      by_tag - {element tag: section dict}; loads - {tag: P kN}
    # OPERATION:  build one column's hinge backbone and reduce it to IMK terms
    # OUTPUT:     printed row and an entry in `out`
    # STOPS WHEN: all twenty columns have been processed
    for ele in sorted(by_tag):
        sec, lp = by_tag[ele], lps[ele]
        storey, interior = (ele // 100) % 10, (ele % 10) in (2, 3)
        th, mo = moment_rotation(sec, loads[ele], lp)

        # rotation at first bar yield, for theta_p
        ys = [v[0] for v in sec['bars']]
        theta_y, my = th[-1], mo[-1]
        # INPUT:      th/mo - hinge rotation (rad) and moment (kN-mm)
        # OPERATION:  find the first point where the extreme bar reaches eps_y
        # OUTPUT:     theta_y, my - yield rotation and yield moment
        # STOPS WHEN: the yield point is found or the record ends
        for i, t in enumerate(th):
            curv = t / lp
            if max(abs(-y * curv) for y in (min(ys), max(ys))) >= eps_y:
                theta_y, my = t, mo[i]  # main update: yield point
                break

        p = imk_parameters(th, mo, theta_y)
        k = 1 if interior else 0
        out[ele] = dict(My=my, **{x: p[x] for x in ('Mc', 'theta_p', 'theta_pc', 'slope')})
        print(f"{ele:>7}{storey:>4}{lp:7.0f}{my/1000:8.0f}{p['Mc']/1000:8.0f}"
              f"{p['Mc']/my:7.3f}{p['theta_p']:8.4f}{p['theta_pc']:8.4f}"
              f"{p['slope']/1000:11.0f}   |   {IF_MC_MY[storey][k]:9.3f}"
              f"{IF_THETA_P[storey][k]:9.4f}{IF_THETA_PC[storey][k]:9.4f}"
              + ('' if p['reached_80'] else '  (0.8Mc not reached)'))

    with open('outputs/imk_backbones.json', 'w', encoding='utf-8') as fh:
        json.dump(out, fh, indent=2)
    print('\nwritten: outputs/imk_backbones.json')


if __name__ == '__main__':
    main()
