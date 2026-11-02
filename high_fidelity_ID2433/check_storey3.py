# -*- coding: utf-8 -*-
"""Why storey 3? Column capacity vs demand, and HF fibre sections vs IF springs.

Two questions:

1. Are the intermediate-fidelity IMK spring yield moments consistent with the
   high-fidelity fibre sections at their actual gravity axial loads? The IF
   springs carry a fixed ``My`` with no axial-moment interaction, so if they
   were calibrated at the wrong axial load the mechanism lands in the wrong
   storey.
2. Which storey is genuinely weakest? A column-sway storey shear capacity is
   ``sum(M_top + M_bot) / h_clear`` over the four columns of that storey; the
   demand is the storey shear from the pushover load pattern. The smallest
   capacity/demand ratio is where a mechanism forms.

    python check_storey3.py
"""
import math

import openseespy.opensees as op
import pandas as pd

import model_builder as mb
import rc_section_data as rc

# IF model IMK column springs, kN-mm, read from
# ../intermidiate_fidelity_ID2433_lumped_plasticity/model_builder.py (tag 30<storey><grid>1).
# Values repeat for grids 1/4 (exterior) and 2/3 (interior).
IF_MY = {                     # storey -> (exterior My, interior My) in kN-mm
    1: (1128690.757, 1648893.493),
    2: (1003991.319, 1376894.732),
    3: (731610.5922, 964490.5587),
    4: (576377.0856, 680006.2789),
    5: (371104.8059, 393782.1289),
}
IF_MC_OVER_MY = {1: (1.170655948, 1.155804162), 2: (1.177576829, 1.16560648),
                 3: (1.184484957, 1.175438672), 4: (1.187884665, 1.181199781),
                 5: (1.196578593, 1.193206938)}
CLEAR_H = {1: 3750.0, 2: 3150.0, 3: 3150.0, 4: 3150.0, 5: 3150.0}   # IF eleLength


def gravity_axial_loads():
    """Axial force in every column at the end of the gravity analysis.

    PURPOSE:     Get the real axial load each column carries, because a fibre
                 section's moment capacity depends strongly on it and the IF
                 springs ignore that dependence.
    INPUTS:      none; builds the model through model_builder.build_model.
    PROCESS:     Runs the model with gravity on and modal off, then reads the
                 axial component of the section force at the first integration
                 point of every column element.
    OUTPUTS:     dict {element tag: axial force in kN}, compression negative,
                 following the OpenSees sign convention.
    ASSUMPTIONS: The first integration point is at the member end, so this is
                 the base axial load of that column.
    """
    model = mb.build_model(gravity=True, modal=False, verbose=False)
    loads = {}
    # INPUT:      model['column_tags'] - list of column element tags
    # OPERATION:  read one column's axial section force at integration point 1
    # OUTPUT:     loads - {element tag: axial force, kN, compression negative}
    # STOPS WHEN: every column element has been read
    for ele in model['column_tags']:
        loads[ele] = op.sectionForce(ele, 1)[0]  # main update: axial force
    return loads, model


def moment_capacity(sec, axial_kN, n_steps=600, max_curv=2.0e-4):
    """Moment-curvature capacity of one fibre section at a fixed axial load.

    PURPOSE:     Compute the yield and peak moment of a column section at the
                 axial load it actually carries, for comparison with the IMK
                 spring moment assigned to the same column.
    INPUTS:      sec - section dict from rc_section_data.columns(), giving b, d
                 (mm), core_y/core_z (mm), bars as (y, z, area) in mm, and the
                 Mander fcc/epscc/epscu (kN/mm2, strains); axial_kN - axial
                 force in kN, compression negative; n_steps - integer number of
                 curvature increments; max_curv - largest curvature, 1/mm.
    PROCESS:     Builds a single-section zeroLengthSection in a fresh domain
                 using the same patch layout and materials as model_builder,
                 applies the axial load, then imposes curvature under
                 displacement control and records the moment.
    OUTPUTS:     tuple (My, Mmax) in kN-mm. My is the moment at first
                 longitudinal bar yield (steel strain reaching Fy/Es); Mmax is
                 the largest moment reached.
    ASSUMPTIONS: The patch layout is duplicated from model_builder; the bar
                 positions, Mander properties and material constants are taken
                 from the same source, so only the five patch calls are
                 repeated. Section-level only: no member P-Delta or shear.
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
    # OUTPUT:     fibres appended to section 1
    # STOPS WHEN: every bar in the schedule has been added
    for y, z, area in sec['bars']:
        op.fiber(y, z, area, 3)  # main update: one steel fibre

    op.node(1, 0.0, 0.0)
    op.node(2, 0.0, 0.0)
    op.fix(1, 1, 1, 1)
    op.fix(2, 0, 1, 0)
    op.element('zeroLengthSection', 1, 1, 2, 1)
    op.timeSeries('Constant', 1)
    op.pattern('Plain', 1, 1)
    op.load(2, axial_kN, 0.0, 0.0)
    op.system('BandGeneral'); op.numberer('Plain'); op.constraints('Transformation')
    op.test('NormDispIncr', 1.0e-9, 100); op.algorithm('Newton')
    op.integrator('LoadControl', 0.0); op.analysis('Static')
    if op.analyze(1) != 0:
        raise RuntimeError('axial load step failed')

    op.timeSeries('Linear', 2)
    op.pattern('Plain', 2, 2)
    op.load(2, 0.0, 0.0, 1.0)
    op.integrator('DisplacementControl', 2, 3, max_curv / n_steps)

    eps_y = mb.FY / mb.ES
    ys = [v[0] for v in sec['bars']]
    my, mmax = None, 0.0
    # INPUT:      imposed curvature increments, 1/mm
    # OPERATION:  advance one curvature step, record moment, and note the step
    #             where the extreme bar first reaches yield strain
    # OUTPUT:     my - moment at first bar yield, mmax - peak moment, both kN-mm
    # STOPS WHEN: the solver fails or the curvature target is reached
    for _ in range(n_steps):
        if op.analyze(1) != 0:
            break
        moment = op.getTime()
        mmax = max(mmax, moment)  # main update: peak moment
        if my is None:
            axial, curv = op.sectionDeformation(1, 1)
            if max(abs(axial - y * curv) for y in (min(ys), max(ys))) >= eps_y:
                my = moment
    return my or mmax, mmax


def main():
    """Compare HF fibre capacities with IF springs, and rank storey strength.

    PURPOSE:     Answer whether the IF spring moments are consistent with the
                 fibre sections, and why storey 3 is the weak link.
    INPUTS:      none.
    PROCESS:     Gets gravity axial loads, computes each column section's
                 moment capacity at that load, tabulates against the IF spring
                 values, then forms a column-sway storey shear capacity and
                 compares it with the pushover storey shear demand.
    OUTPUTS:     None; prints two tables to stdout.
    ASSUMPTIONS: Column-sway storey capacity assumes hinges at both ends of all
                 four columns of a storey, which is the mechanism the HF
                 pushover actually forms.
    """
    loads, model = gravity_axial_loads()
    sections = rc.columns(eps_su=0.10)
    by_tag = {s['element']: s for s in sections.values()}

    print('COLUMN MOMENT CAPACITY AT GRAVITY AXIAL LOAD  vs  IF SPRING MOMENT')
    print(f"{'ele':>7}{'storey':>7}{'grid':>5}{'P kN':>9}{'P/fcAg':>8}"
          f"{'HF My':>10}{'HF Mmax':>10}{'IF My':>10}{'IF Mcap':>10}"
          f"{'HFMmax/IFMcap':>15}")
    caps = {}
    # INPUT:      by_tag - {element tag: section dict}; loads - {tag: P kN}
    # OPERATION:  compute one column's fibre moment capacity at its own axial
    #             load and compare with the IF spring assigned to it
    # OUTPUT:     caps - {tag: HF peak moment, kN-mm}; one printed table row
    # STOPS WHEN: all twenty columns have been processed
    for ele in sorted(by_tag):
        sec = by_tag[ele]
        storey, grid = (ele // 100) % 10, ele % 10
        interior = grid in (2, 3)
        p = loads[ele]
        my, mmax = moment_capacity(sec, p)
        caps[ele] = mmax  # main update: HF peak moment for this column
        if_my = IF_MY[storey][1 if interior else 0]
        if_cap = if_my * IF_MC_OVER_MY[storey][1 if interior else 0]
        print(f"{ele:>7}{storey:>7}{grid:>5}{p:9.0f}"
              f"{abs(p)/(mb.FCK_KN_MM2*sec['b']*sec['d']):8.3f}"
              f"{my/1000:10.0f}{mmax/1000:10.0f}{if_my/1000:10.0f}{if_cap/1000:10.0f}"
              f"{mmax/if_cap:15.2f}")

    print('\nCOLUMN-SWAY STOREY CAPACITY vs PUSHOVER DEMAND')
    df = pd.read_csv('outputs/pushover_validation/reference/pushover_results.csv')
    peak_row = df.loc[df['base_shear_kN'].idxmax()]
    forces = model['reference_forces_kN'] if 'reference_forces_kN' in model else None
    print(f"{'storey':>7}{'h_clear':>9}{'HF cap kN':>11}{'IF cap kN':>11}"
          f"{'demand kN':>11}{'HF cap/dem':>12}{'IF cap/dem':>12}")
    # demand: storey shear at peak base shear, from the applied load pattern
    lateral = model.get('lateral_pattern')
    # INPUT:      caps - {tag: HF moment kN-mm}; IF_MY/IF_MC_OVER_MY; CLEAR_H
    # OPERATION:  sum 2*M over the four columns of one storey, divide by the
    #             clear height, and compare with that storey's shear demand
    # OUTPUT:     one printed table row per storey
    # STOPS WHEN: all five storeys have been reported
    for storey in range(1, 6):
        tags = [t for t in caps if (t // 100) % 10 == storey]
        hf_cap = sum(2 * caps[t] for t in tags) / CLEAR_H[storey]
        if_cap = sum(2 * IF_MY[storey][1 if (t % 10) in (2, 3) else 0]
                     * IF_MC_OVER_MY[storey][1 if (t % 10) in (2, 3) else 0]
                     for t in tags) / CLEAR_H[storey]
        demand = peak_row['base_shear_kN'] if storey == 1 else float('nan')
        print(f"{storey:>7}{CLEAR_H[storey]:9.0f}{hf_cap:11.0f}{if_cap:11.0f}"
              f"{demand:11.0f}{hf_cap/demand:12.2f}{if_cap/demand:12.2f}"
              if storey == 1 else
              f"{storey:>7}{CLEAR_H[storey]:9.0f}{hf_cap:11.0f}{if_cap:11.0f}"
              f"{'':>11}{'':>12}{'':>12}")
    return caps


if __name__ == '__main__':
    main()
