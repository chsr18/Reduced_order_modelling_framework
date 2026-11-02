# -*- coding: utf-8 -*-
"""
model_builder.py
================

Single source of truth for the ID2433 high-fidelity OpenSees model.

``build_model()`` is the one and only function here. It is the whole of the
old ``geometry.py``: nodes, supports, optional rigid diaphragms, materials, fibre
sections, elements, masses, the gravity load pattern, the gravity analysis,
the eigen analysis and the Rayleigh damping coefficients.

``geometry.py``, ``pushover_ID2433.py`` and ``nltaID2433.py`` all call it,
so the three analyses always run on an identical structure.

Typical use in an analysis script::

    import model_builder as mb

    m = mb.build_model()            # model + gravity + modal + damping
    ... analysis-specific code, using m['roof_node'] etc ...

Units: kN, mm, s  (so mass is kN/(mm/s^2), stress is kN/mm^2 = GPa).

@author: chsr1
"""

import os
import math

import openseespy.opensees as op
import pandas as pd
import rc_section_data as rc

# --------------------------------------------------------------------------
# Data source and model-wide constants
# --------------------------------------------------------------------------

# folder holding this module and the project data files; use it so the driver
# scripts can be launched from any working directory
HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_XLSX = os.path.join(HERE, "mander_model_confined_concrete.xlsx")

COVER_CONC_TAG = 1      # uniaxialMaterial tag of the unconfined (cover) concrete
STEEL_TAG = 2           # uniaxialMaterial tag of the reinforcement
COL_TRANSF = 1          # geomTransf tag used by columns (PDelta)
BEAM_TRANSF = 2         # geomTransf tag used by beams (Linear)
GRAVITY_TS = 1          # timeSeries tag of the gravity series
GRAVITY_PATTERN = 1     # pattern tag of the gravity load pattern

N_INT_PTS = 10          # Lobatto integration points per force-based element
COL_COVER = 40.0        # clear cover to transverse reinforcement (mm)
BEAM_COVER = 25.0       # clear cover to transverse reinforcement (mm)

# Fibre discretisation.  The section local axes are y = depth d and z = width b,
# so bending about Mz has its lever arm along local y: the count along y is what
# governs flexural strength and must be generous.  (With 1 subdivision the whole
# core collapses onto the neutral axis and contributes no moment at all -- that
# cost the columns ~40% of their capacity.)
#
# The workbook already prescribes these: Sheet2 and Sheet5 both carry 'Nfcore'
# and 'Nfcover' columns, 20 and 4 for every section.  Those are read per row and
# the constants below are only the fallback for a blank cell. The validation
# runner compares 20 and 40 subdivisions for the actual nonlinear frame.
N_FIB_DEPTH = 20        # fallback core subdivisions along local y (depth)
N_FIB_COVER = 4         # fallback subdivisions through the cover thickness
N_FIB_WIDTH = 4         # subdivisions along local z (width); not tabulated, and
                        # it barely affects Mz

# Force-based element state determination.  The default is 10 iterations at a
# tolerance of 1e-16 on dW, which is not enough once a fibre section goes into
# the softening branch -- the element then reports "failed to get compatible
# element forces & deformations" and no amount of global step bisection helps,
# because the failure is inside the element, not in the global Newton loop.
ELE_MAX_ITER = 100      # element compatibility iterations
ELE_TOL = 1.0e-8        # element compatibility tolerance on dW

FCK = 48.2              # expected strength in Sinha 2019 p.51 (MPa)
FCK_KN_MM2 = FCK / 1000.0
EC0 = 29166.6 / 1000.0  # Sinha 2019 p.51, also workbook Sheet7
EPS_C0 = -0.002         # unconfined peak strain used in Mander workbook
FPCU_COVER = 0.0        # no permanent compressive capacity assigned to spalled cover
# Unconfined concrete (column cover and the whole beam section) loses its
# strength gradually and reaches zero at the spalling strain, eps_sp ~ 0.005
# (Mander, Priestley & Park 1988; 0.004-0.006 in the literature). 0.0035 is the
# IS 456 design value for the extreme fibre, a code convention for computing
# flexural capacity -- not the strain at which concrete stops carrying load.
EPS_CU = -0.005         # unconfined concrete strain at zero stress (spalling)
FY = 0.600              # steel yield stress, kN/mm^2 (= 600 MPa)
ES = 2.0e2              # steel elastic modulus, kN/mm^2 (= 200 GPa)
STEEL_HARDENING = 0.01  # post-yield to elastic stiffness ratio b (Fe500 strain hardening)
# Reinforcement is Steel02 (Menegotto-Pinto: Bauschinger effect under reversal)
# wrapped in MinMax so a bar fractures, permanently, once |strain| reaches
# eps_su -- the same steel rupture strain the Priestley core limit uses.
STEEL_BASE_TAG = 902    # Steel02 parent material; fibres use the MinMax wrapper STEEL_TAG
STEEL02_R0 = 18.0       # initial yield-curve transition parameter
STEEL02_CR1 = 0.925     # R0 degradation constants, Menegotto-Pinto defaults
STEEL02_CR2 = 0.15

# --------------------------------------------------------------------------
# Gravity load combination
# --------------------------------------------------------------------------
# Sinha (2019) p.3 places the archetypes in the FEMA P695 methodology, whose
# nonlinear analyses apply 1.05*Dead + 0.25*Live. 'full' reproduces the legacy
# Sheet4 column 'load on node(KN)' = 1.0*Dead + 1.0*Live for regression runs.
GRAVITY_COMBOS = {'full': (1.0, 1.0), 'p695': (1.05, 0.25)}
# Sheet4's headings are swapped against Sinha p.62 (and Sheet7): the column
# headed 'live load' holds 2 kPa, which is the partition + MEP + FF
# superimposed dead load, and the column headed '(partition +MEF+ FF)' holds
# 4 kPa, which is the live load. The values are used, not the headings.
SIDL_KPA, LIVE_KPA = 2.0, 4.0

# --------------------------------------------------------------------------
# Beam-column joints: rigid end zones + scissors joint panel
# --------------------------------------------------------------------------
GRADE_BEAM_DEPTH = 750.0      # mm, Sinha Fig. 11d level 0; columns start at its face
JOINT_NU = 0.2                # Poisson's ratio for the uncracked panel shear modulus
JOINT_PT_COEF = 0.29          # cracking principal tension 0.29*sqrt(f'c) MPa (Priestley 1997)
JOINT_STRENGTH_COEF = {4: 1.5, 3: 1.2}   # IS 13920:2016 cl. 9.1.3, coefficient on sqrt(fck)*A_ej
JOINT_GAMMA_MAX = 0.010       # panel shear strain at strength -- an ASSUMPTION, see sensitivity
JOINT_GAMMA_ULT = 0.050       # end of the flat post-strength branch (numerical only)
JOINT_RIGID_K = 1.0e7         # kN/mm, translational coupling of the two coincident joint nodes
JOINT_RIGID_MAT = 990         # uniaxialMaterial tag of that coupling spring
JOINT_MAT_BASE = 1000         # joint panel uniaxialMaterial tags start here
JOINT_NODE_OFFSET = 1000000   # beam-side node tag = column-side (Sheet6) node tag + this
JOINT_ELE_OFFSET = 5000000    # joint zeroLength element tag = column-side node tag + this
TRANSF_OFFSET_BASE = 10       # geomTransf tags with joint offsets start here

# --------------------------------------------------------------------------
# Column bases: fixed, or the IF model's elastic footing rotational springs
# --------------------------------------------------------------------------
# Copied (read only) from ../intermidiate_fidelity_ID2433_lumped_plasticity/model_builder.py,
# "FOOTING ROTATIONAL STIFFNESS", materials 601-604, kN-mm/rad. Exterior
# columns (grids 1, 4) and interior columns (grids 2, 3). Their derivation is
# not given in the IF code.
FOOTING_K = {'exterior': 6508426305.0, 'interior': 20342903582.0}
FOOTING_RIGID_MAT = 991       # stiff translational coupling of footing and column-base nodes
FOOTING_MAT_BASE = 1100       # footing rotational spring materials start here
FOOTING_NODE_OFFSET = 2000000 # column-base node tag = fixed support node tag + this
FOOTING_ELE_OFFSET = 6000000  # footing zeroLength element tag = support node tag + this


def _fib_count(row, key, default):
    """Fibre count from the workbook row, falling back to the module default."""
    if key in row.index:
        v = row[key]
        if pd.notna(v) and int(v) > 0:
            return int(v)
    return default


def _gravity_loads(xlsx, combo):
    """Nodal gravity loads for the chosen load combination.

    PURPOSE:     Return the vertical load on every floor node, either as the
                 legacy full dead + full live case or the FEMA P695 case.
    INPUTS:      xlsx - str, workbook path; combo - str, 'full' or 'p695'.
    PROCESS:     'full' returns Sheet4 column 'load on node(KN)' unchanged,
                 which is -(D + L). 'p695' rebuilds the two parts from the
                 Sheet4 components, D = beams + columns + slab + 2 kPa
                 superimposed dead and L = the 4 kPa live load, then applies
                 -(1.05 D + 0.25 L). Both intensities are checked against the
                 tributary area so a relabelled workbook cannot pass silently.
    OUTPUTS:     dict {node tag: vertical load in kN, negative = downward}.
    ASSUMPTIONS: Sheet4 holds the 20 floor nodes in its first 20 data rows,
                 with intensities as Sinha p.62 (live 4 kPa, partition +
                 MEP + FF 2 kPa). Self-weight terms are taken as dead load.
    """
    if combo not in GRAVITY_COMBOS:
        raise ValueError(f"gravity_combo must be one of {sorted(GRAVITY_COMBOS)}")
    df = pd.read_excel(xlsx, sheet_name="Sheet4", header=2)
    df = df[df['node'].notna()].iloc[0:20]
    if combo == 'full':
        return {int(r['node']): float(r['load on node(KN)']) for _, r in df.iterrows()}
    k_dead, k_live = GRAVITY_COMBOS[combo]
    live_col = next(c for c in df.columns if 'partition' in str(c))
    loads = {}
    # INPUT:      df - Sheet4 rows, loads in kN, tributary area in m^2
    # OPERATION:  split one node's load into dead and live parts, check the
    #             2 and 4 kPa intensities, and combine with the P695 factors
    # OUTPUT:     loads[node] - vertical load, kN, negative downward
    # STOPS WHEN: all 20 floor-node rows have been processed
    for _, r in df.iterrows():
        area = float(r['tribuary area(m2)'])
        sidl, live = float(r['live load']), float(r[live_col])
        if (abs(sidl - SIDL_KPA * area) > 1e-6 * area
                or abs(live - LIVE_KPA * area) > 1e-6 * area):
            raise ValueError(f"Sheet4 node {r['node']}: expected {SIDL_KPA} and "
                             f"{LIVE_KPA} kPa intensities; the dead/live split is unsafe")
        dead = (float(r['dead load on beams(KN)']) + float(r['dead load of colums(KN)'])
                + float(r['dead load due to slab(KN)']) + sidl)
        loads[int(r['node'])] = -(k_dead * dead + k_live * live)  # main update: node load
    return loads


def _build_joints(node_coords, base_y, connectivity, sections, gravity,
                  gamma_max, verbose):
    """Scissors-model beam-column joints at every floor node.

    PURPOSE:     Give each beam-column joint its own panel shear flexibility,
                 so that, together with rigid end zones on the members, the
                 frame bends over clear lengths and the joint core can distort.
    INPUTS:      node_coords - {node: (x mm, y mm)} from Sheet6;
                 base_y - float, y of the fixed base, mm;
                 connectivity - list of (eleTag, secTag, node1, node2, type)
                 from Sheet3, type 'Beam' or 'Column';
                 sections - {secTag: section dict} with b, d (mm), bars as
                 (y mm, z mm, area mm2) and, for beams, kind == 'Beam';
                 gravity - {node: vertical load kN, negative down};
                 gamma_max - float, panel shear strain at joint strength;
                 verbose - bool, echo each joint.
    PROCESS:     For each non-base node N: a beam-side node N + 1e6 is created
                 at the same point; beams attach there, columns stay on N.
                 A zeroLength joins the two: very stiff in both translations,
                 and in rotation a Hysteretic panel spring (scissors model,
                 Alath & Kunnath 1995) with a trilinear backbone:
                   cracking  tau_cr = p_t*sqrt(1 + f_a/p_t), p_t = 0.29 sqrt(f'c)
                             (Priestley 1997), at gamma_cr = tau_cr / G;
                   strength  tau_max = c*sqrt(fck), c = 1.5 (4 confined faces)
                             or 1.2 (3 faces), IS 13920:2016 cl. 9.1.3, at
                             gamma_max; flat afterwards.
                 Shear stress converts to spring moment through joint
                 equilibrium V_jh = M (1/jd - 1/L_c): M = tau * A_j / lam, with
                 lam = 1/jd - 1/L_c (L_c = storey height above; roof: 1/jd only)
                 and A_j = b_j * h_c, b_j = min(b_c, b_b + h_c).
    OUTPUTS:     tuple (joints, beam_node_of):
                 joints - {N: dict(element, beam_node, material, h_c, b_j, A_j,
                 jd, lam, faces, f_a, tau_cr, tau_max, M_cr, M_max)}, stresses
                 in MPa, moments in kN-mm, lengths in mm;
                 beam_node_of - {N: beam-side node tag}.
    ASSUMPTIONS: The 2D frame is an interior frame, so transverse beams frame
                 into both out-of-plane faces of every joint (interior joints
                 confined on 4 faces, exterior on 3). Joint core dimensions
                 come from the column below. Column axial load is the
                 tributary sum of the gravity loads above. No pinching or
                 cyclic degradation is calibrated: monotonic backbone only.
    """
    sqrt_fc = math.sqrt(FCK)                          # MPa
    p_t = JOINT_PT_COEF * sqrt_fc                     # MPa
    g_shear = EC0 / (2.0 * (1.0 + JOINT_NU))          # kN/mm^2
    op.uniaxialMaterial('Elastic', JOINT_RIGID_MAT, JOINT_RIGID_K)
    joints, beam_node_of = {}, {}
    floor_nodes = sorted((n for n, (_, y) in node_coords.items() if y != base_y),
                         key=lambda n: (node_coords[n][1], node_coords[n][0]))
    # INPUT:      floor_nodes - every beam-column joint node, ordered by y then x
    # OPERATION:  derive one joint's geometry, axial stress and backbone, then
    #             create its beam-side node, panel material and zeroLength
    # OUTPUT:     joints[N], beam_node_of[N]; nodes/materials/elements in domain
    # STOPS WHEN: every non-base node has a joint
    for k, n in enumerate(floor_nodes):
        x, y = node_coords[n]
        below = [c for c in connectivity if c[4] == 'Column' and c[3] == n]
        above = [c for c in connectivity if c[4] == 'Column' and c[2] == n]
        beams = [c for c in connectivity if c[4] == 'Beam' and n in (c[2], c[3])]
        if len(below) != 1 or not beams:
            raise ValueError(f"node {n}: expected one column below and at least one beam")
        sec_below = sections[below[0][1]]
        h_c, b_c = sec_below['d'], sec_below['b']
        b_b = max(sections[c[1]]['b'] for c in beams)
        b_j = min(b_c, b_b + h_c)
        a_j = b_j * h_c                                           # mm^2

        jds = []
        # INPUT:      beams - Sheet3 rows of the beams framing into this joint
        # OPERATION:  lever arm of one beam = area centroid of its top bars
        #             minus that of its bottom bars
        # OUTPUT:     jds - list of lever arms, mm
        # STOPS WHEN: every beam at the joint has been measured
        for c in beams:
            bars = sections[c[1]]['bars']
            top = [(yb, ab) for yb, _, ab in bars if yb > 0]
            bot = [(yb, ab) for yb, _, ab in bars if yb < 0]
            jds.append(sum(yb * ab for yb, ab in top) / sum(ab for _, ab in top)
                       - sum(yb * ab for yb, ab in bot) / sum(ab for _, ab in bot))  # main update
        jd = sum(jds) / len(jds)

        same_line = [m for m, (xm, ym) in node_coords.items() if xm == x and ym != base_y]
        if above:
            sec_above = sections[above[0][1]]
            axial = sum(abs(gravity[m]) for m in same_line if node_coords[m][1] > y)
            area = sec_above['b'] * sec_above['d']
            l_c = node_coords[above[0][3]][1] - y
            lam = 1.0 / jd - 1.0 / l_c
        else:                                   # roof: only the column below
            axial = sum(abs(gravity[m]) for m in same_line if node_coords[m][1] >= y)
            area = b_c * h_c
            lam = 1.0 / jd
        f_a = 1000.0 * axial / area                               # MPa
        faces = 2 + len(beams)       # transverse beams on both out-of-plane faces
        tau_max = JOINT_STRENGTH_COEF[faces] * sqrt_fc            # MPa
        tau_cr = min(p_t * math.sqrt(1.0 + f_a / p_t), 0.9 * tau_max)
        gamma_cr = tau_cr / 1000.0 / g_shear
        m_cr = tau_cr / 1000.0 * a_j / lam                        # kN-mm
        m_max = tau_max / 1000.0 * a_j / lam
        if not gamma_cr < gamma_max < JOINT_GAMMA_ULT:
            raise ValueError(f"joint {n}: backbone strains are not increasing")

        nb = n + JOINT_NODE_OFFSET
        mat = JOINT_MAT_BASE + k
        ele = n + JOINT_ELE_OFFSET
        op.node(nb, x, y)
        op.uniaxialMaterial('Hysteretic', mat,
                            m_cr, gamma_cr, m_max, gamma_max, m_max, JOINT_GAMMA_ULT,
                            -m_cr, -gamma_cr, -m_max, -gamma_max, -m_max, -JOINT_GAMMA_ULT,
                            1.0, 1.0, 0.0, 0.0, 0.0)
        op.element('zeroLength', ele, n, nb, '-mat', JOINT_RIGID_MAT, JOINT_RIGID_MAT,
                   mat, '-dir', 1, 2, 3)
        joints[n] = dict(element=ele, beam_node=nb, material=mat, h_c=h_c, b_j=b_j,
                         A_j=a_j, jd=jd, lam=lam, faces=faces, f_a=f_a,
                         tau_cr=tau_cr, tau_max=tau_max, M_cr=m_cr, M_max=m_max)
        beam_node_of[n] = nb
        if verbose:
            print(f"joint {n}: faces={faces} A_j={a_j:.0f} mm2 jd={jd:.0f} mm "
                  f"tau_cr={tau_cr:.2f} tau_max={tau_max:.2f} MPa "
                  f"M_cr={m_cr/1e3:.0f} M_max={m_max/1e3:.0f} kN-m")
    return joints, beam_node_of


def build_model(xlsx=DEFAULT_XLSX, mass_y=True, gravity=True, hold=True,
                gravity_steps=10, reaction_file=None, modal=True,
                num_modes=10, n_shapes=3, zeta=0.05, damping_modes=(1, 2),
                verbose=True, wipe=True, n_int_pts=N_INT_PTS, fiber_scale=1,
                eps_su=0.10, core_limit='priestley', cover_residual=0.0,
                integration='HingeRadau', hinge_scale=1.0,
                gravity_combo='p695', joints='rigid',
                joint_gamma_max=JOINT_GAMMA_MAX, base='fixed', diaphragm=False):
    """Build the ID2433 frame, run gravity, run eigen, return everything.

    Parameters
    ----------
    xlsx : str
        Workbook holding the model tables (Sheet2..Sheet6).
    mass_y : bool
        True lumps the nodal mass in both X and Y (needed for a full eigen
        solution); False keeps mass in X only.
    gravity : bool
        Run the static load-control gravity analysis after building.
    hold : bool
        After gravity, ``loadConst`` + ``wipeAnalysis`` so the next analysis
        starts from the gravity-loaded state. Needed by pushover and NLTHA.
    gravity_steps : int
        Number of load-control steps used to apply the gravity pattern.
    reaction_file : str or None
        Optional recorder file for the base reactions.
    modal : bool
        Run the eigen analysis and compute the Rayleigh coefficients.
    num_modes, n_shapes : int
        Modes to extract, and how many mode shapes to collect/print.
    zeta, damping_modes : float, tuple
        Damping ratio and the two modes it is anchored to.
    verbose : bool
        Echo every definition, as the original script did.
    wipe : bool
        Wipe any existing OpenSees domain first.
    integration : str
        HingeRadau regularizes end softening with explicit hinge lengths.
        Lobatto retains the legacy distributed formulation for diagnostics.
    hinge_scale : float
        Sensitivity multiplier on 0.5*d_effective + 0.05*(member length/2).
    eps_su : float
        Assumed transverse-steel strain in the Priestley ultimate-strain rule.
        Default 0.10 comes from the existing rowwise workbook, not a test.
    fiber_scale : int
        Multiplier on workbook concrete depth/cover fiber subdivisions.
    core_limit : str
        'priestley' by default; 'legacy' tests the old 2*epscc cutoff.
    cover_residual : float
        Sensitivity parameter, fraction of peak strength retained at EPS_CU.
        Default zero; the default cover material is Concrete02IS.
    gravity_combo : str
        'p695' (default) applies 1.05*Dead + 0.25*Live, the FEMA P695
        combination for nonlinear analysis. 'full' reproduces the legacy
        Sheet4 load, 1.0*Dead + 1.0*Live. Masses are the same either way.
    joints : str
        'rigid' (default): every joint is a rigid block of its real size
        (column depth x beam depth). Members carry rigid end zones up to the
        joint faces, so they bend over their clear lengths, and beams and
        columns meet rigidly -- full beam-column continuity, no joint
        distortion. 'scissors': the same blocks plus a panel spring at every
        joint that lets the block shear (see _build_joints). 'centreline':
        the legacy model, members span node to node and each joint is a
        rigid point of zero size.
    joint_gamma_max : float
        Joint panel shear strain at strength. An assumption; 0.010 default.
    base : str
        'fixed' (default): every column base is fully fixed. 'footing': each
        column base sits on the IF model's elastic footing rotational spring
        (FOOTING_K), translations still fixed -- the IF support condition.
    diaphragm : bool
        False (default): no floor diaphragm; beams deform axially, so a beam
        that cracks and yields can elongate freely, as in the IF model. True:
        the legacy rigid diaphragm (equalDOF in X to the floor's left node),
        which stops the beams elongating and so pushes them into compression.

    Returns
    -------
    dict with the keys
        ``node_coords, base_nodes, floor_levels, floor_nodes,
        floor_master_nodes, roof_node, floor_heights, storey_heights,
        column_tags, beam_tags, element_tags, node_mass, node_load,
        floor_masses, reactions, lambda, omega, freq, period, shapes,
        a0, a1``
    """
    # ======================================================================
    # 1. MODEL DEFINITION
    # ======================================================================
    if wipe:
        op.wipe()
    op.model('basic', '-ndm', 2, '-ndf', 3)

    # ---------------------------------------------------------------- nodes
    node_coords = {}
    df = pd.read_excel(xlsx, sheet_name="Sheet6", header=3)
    df = df[df['absicca(x)'].notna()]
    df = df[df['node'].notna()]
    for _, row in df.iloc[0:28].iterrows():
        node = int(row["node"])
        x_co = int(row["absicca(x)"])
        y_co = int(row["ordinate(y)"])
        node_coords[node] = (x_co, y_co)
        op.node(node, x_co, y_co)
        if verbose:
            print(f"defined node : ID={node, x_co, y_co}")

    base_y = min(y for _, y in node_coords.values())
    floor_levels = sorted({y for _, y in node_coords.values() if y != base_y})
    floor_nodes = {
        y: sorted([n for n, (_, ny) in node_coords.items() if ny == y],
                  key=lambda n: node_coords[n][0])
        for y in floor_levels
    }

    # ----------------------------------------------- supports (fixed base)
    base_nodes = sorted(n for n, (_, y) in node_coords.items() if y == base_y)
    for node in base_nodes:
        op.fix(node, 1, 1, 1)
        if verbose:
            print(f"fixed base node: ID={node}")

    # --------------------------------- optional footing rotational springs
    # The support node stays fixed (its reactions are the base reactions); the
    # column starts at a coincident node joined to it by a zeroLength that is
    # very stiff in both translations and has the IF footing spring in rotation.
    if base not in ('fixed', 'footing'):
        raise ValueError("base must be 'fixed' or 'footing'")
    footing_node_of, footing_elements = {}, []
    if base == 'footing':
        op.uniaxialMaterial('Elastic', FOOTING_RIGID_MAT, JOINT_RIGID_K)
        x_ends = (min(node_coords[n][0] for n in base_nodes),
                  max(node_coords[n][0] for n in base_nodes))
        # INPUT:      base_nodes - fixed support nodes; FOOTING_K, kN-mm/rad
        # OPERATION:  create the column-base node, its rotational spring
        #             material and the zeroLength joining it to the support
        # OUTPUT:     footing_node_of[support] = column-base node; footing_elements
        # STOPS WHEN: every support has its footing spring
        for i, node in enumerate(base_nodes):
            x, y = node_coords[node]
            kind = 'exterior' if x in x_ends else 'interior'
            nb, ele, mat = node + FOOTING_NODE_OFFSET, node + FOOTING_ELE_OFFSET, FOOTING_MAT_BASE + i
            op.node(nb, x, y)
            op.uniaxialMaterial('Elastic', mat, FOOTING_K[kind])
            op.element('zeroLength', ele, node, nb, '-mat', FOOTING_RIGID_MAT, FOOTING_RIGID_MAT,
                       mat, '-dir', 1, 2, 3)
            footing_node_of[node] = nb  # main update: column now starts at nb
            footing_elements.append(ele)
            if verbose:
                print(f"footing spring: support={node} column base={nb} {kind} "
                      f"k={FOOTING_K[kind] / 1e6:.3g} kN-m/rad")

    # --------------------------------------------------- rigid diaphragms
    # Each floor's left-most node is its reference ("master") node: the roof
    # one is the pushover control node. With diaphragm=True the horizontal DOF
    # of every other floor node is tied to it; with diaphragm=False the beams
    # are axially free (they can shorten and elongate), as in the IF model.
    floor_master_nodes = []
    # INPUT:      floor_nodes - {floor y: node tags sorted left to right}
    # OPERATION:  pick one floor's reference node; tie the rest if diaphragm
    # OUTPUT:     floor_master_nodes; equalDOF constraints when diaphragm=True
    # STOPS WHEN: every floor level is done
    for y in floor_levels:
        floor = floor_nodes[y]
        master = floor[0]
        floor_master_nodes.append(master)  # main update: reference node of this floor
        if not diaphragm:
            continue
        for node in floor[1:]:
            op.equalDOF(master, node, 1)
            if verbose:
                print(f"assigned rigid diaphragm: master={master}, slave={node}")

    # ------------------------------------------------------------ materials
    # Concrete02IS preserves the reference Ec and epsco independently, with
    # continuous linear softening to zero at the source unconfined limit.
    # No concrete tension is credited. Residual capacity is sensitivity-only.
    if n_int_pts < 3 or fiber_scale < 1 or not 0 <= cover_residual < 1:
        raise ValueError("Invalid discretization or residual strength")
    op.uniaxialMaterial('Concrete02IS', COVER_CONC_TAG, EC0,
                        -FCK_KN_MM2, EPS_C0, -cover_residual*FCK_KN_MM2,
                        EPS_CU, 0.1, 0.0, EC0)
    op.uniaxialMaterial('Steel02', STEEL_BASE_TAG, FY, ES, STEEL_HARDENING,
                        STEEL02_R0, STEEL02_CR1, STEEL02_CR2)
    op.uniaxialMaterial('MinMax', STEEL_TAG, STEEL_BASE_TAG,
                        '-min', -eps_su, '-max', eps_su)   # bar fracture at eps_su
    sections = rc.columns(eps_su=eps_su)
    workbook_columns = pd.read_excel(xlsx, sheet_name="Sheet2", header=1)
    workbook_columns = workbook_columns[workbook_columns['SectionTag'].notna()]
    if set(workbook_columns['SectionTag'].astype(int)) != set(sections):
        raise ValueError("Workbook sections do not match the reviewed ID2433 detailing")
    for _, row in workbook_columns.iterrows():
        tag = int(row['SectionTag'])
        sec = sections[tag]
        if (float(row['b']), float(row['d']), int(row['element tag'])) != (
                sec['b'], sec['d'], sec['element']):
            raise ValueError(f"Section {tag} geometry conflicts with detailing workbook")
        if core_limit == 'legacy':
            sec['epscu'] = 2 * sec['epscc']
        elif core_limit != 'priestley':
            raise ValueError("core_limit must be priestley or legacy")
        op.uniaxialMaterial('Concrete04', sec['material'], -sec['fcc'],
                            -sec['epscc'], -sec['epscu'], EC0)
        b, d, yc, zc = sec['b'], sec['d'], sec['core_y'], sec['core_z']
        nc = _fib_count(row, 'Nfcore', N_FIB_DEPTH)*fiber_scale
        nv = _fib_count(row, 'Nfcover', N_FIB_COVER)*fiber_scale
        op.section('Fiber', tag)
        op.patch('rect', sec['material'], nc, N_FIB_WIDTH, -yc, -zc, yc, zc)
        op.patch('rect', COVER_CONC_TAG, nv, N_FIB_WIDTH, yc, -b/2, d/2, b/2)
        op.patch('rect', COVER_CONC_TAG, nv, N_FIB_WIDTH, -d/2, -b/2, -yc, b/2)
        op.patch('rect', COVER_CONC_TAG, nc, nv, -yc, -b/2, yc, -zc)
        op.patch('rect', COVER_CONC_TAG, nc, nv, -yc, zc, yc, b/2)
        for y, z, area in sec['bars']:
            op.fiber(y, z, area, STEEL_TAG)
        sec['centroid_y'] = 0.0  # paired reinforcement is symmetric
        if verbose:
            print(f"Column section {tag}: Ast={sec['ast']:.2f} mm2, "
                  f"fcc={sec['fcc']*1000:.3f} MPa, epscu={sec['epscu']:.5f}")

    beams = pd.read_excel(xlsx, sheet_name="Sheet5", header=0)
    for _, row in beams[beams['sectiontag'].notna()].iterrows():
        tag = int(row['sectiontag'])
        sec = rc.beam(row)
        sections[tag] = sec
        b, d = sec['b'], sec['d']
        nc = _fib_count(row, 'Nfcore', N_FIB_DEPTH)*fiber_scale
        op.section('Fiber', tag)
        # Beam confinement is deliberately not inferred from column values.
        # This is an unconfined-beam idealization; see PUSHOVER_NOTES.md.
        op.patch('rect', COVER_CONC_TAG, nc, N_FIB_WIDTH, -d/2, -b/2, d/2, b/2)
        for y, z, area in sec['bars']:
            op.fiber(y, z, area, STEEL_TAG)
        # FiberSection2d uses the AREA centroid (concrete plus steel).
        sec['centroid_y'] = sum(y*a for y,_,a in sec['bars'])/(b*d+sec['ast'])

    # ------------------------------------------- connectivity and gravity
    df = pd.read_excel(xlsx, sheet_name="Sheet3", header=0)
    connectivity = [(int(r["eleTag"]), int(r["secTag"]), int(r["node1"]), int(r["node2"]),
                     str(r["Beam_or_column"])) for _, r in df[df['eleTag'].notna()].iterrows()]
    gravity_loads = _gravity_loads(xlsx, gravity_combo)

    # ------------------------------------------------- beam-column joints
    if joints not in ('rigid', 'scissors', 'centreline'):
        raise ValueError("joints must be 'rigid', 'scissors' or 'centreline'")
    if joints == 'scissors':
        joint_info, beam_node_of = _build_joints(node_coords, base_y, connectivity, sections,
                                                 gravity_loads, joint_gamma_max, verbose)
    else:
        joint_info, beam_node_of = {}, {}
    # Half-sizes of each joint block, mm: a column enters the block over half
    # the beam depth, a beam over half the depth of the column below.
    joint_nodes = [n for n, (_, y) in node_coords.items() if y != base_y]
    beam_half = {n: max(sections[c[1]]['d'] for c in connectivity
                        if c[4] == 'Beam' and n in (c[2], c[3])) / 2.0 for n in joint_nodes}
    col_half = {n: sections[next(c[1] for c in connectivity
                                 if c[4] == 'Column' and c[3] == n)]['d'] / 2.0
                for n in joint_nodes}

    # ------------------------------------------ geometric transformations
    op.geomTransf('PDelta', COL_TRANSF)     # columns, centreline model
    op.geomTransf('Linear', BEAM_TRANSF)    # beams, centreline model
    offset_transf = {}                      # (kind, offset_i, offset_j) -> transf tag

    def transf_with_offsets(kind, off_i, off_j):
        """geomTransf tag carrying rigid end zones of the given lengths.

        PURPOSE:     Reuse one transformation for every member that enters
                     rigid zones of the same lengths at its two ends.
        INPUTS:      kind - 'Column' (vertical, PDelta) or 'Beam' (horizontal,
                     Linear); off_i, off_j - rigid zone lengths in mm at the
                     member's first (bottom/left) and second (top/right) node.
        PROCESS:     Looks the key up in offset_transf; if new, defines the
                     transformation with '-jntOffset' in global coordinates,
                     pointing from each node into the member.
        OUTPUTS:     int, the geomTransf tag.
        ASSUMPTIONS: Columns run bottom to top and beams left to right in
                     Sheet3, checked where members are created.
        """
        key = (kind, off_i, off_j)
        if key not in offset_transf:
            tag = TRANSF_OFFSET_BASE + len(offset_transf)
            if kind == 'Column':
                op.geomTransf('PDelta', tag, '-jntOffset', 0.0, off_i, 0.0, -off_j)
            else:
                op.geomTransf('Linear', tag, '-jntOffset', off_i, 0.0, -off_j, 0.0)
            offset_transf[key] = tag
        return offset_transf[key]

    # ------------------------------------------------------------- elements
    column_tags, beam_tags = [], []
    hinge_lengths = {}
    # INPUT:      connectivity - Sheet3 members (tag, section, node1, node2, type)
    # OPERATION:  create one member; with 'rigid' or 'scissors' joints give it
    #             rigid end zones up to the joint faces, and with 'scissors'
    #             attach beams to the beam-side joint nodes
    # OUTPUT:     forceBeamColumn elements in the domain; tag lists; hinge lengths
    # STOPS WHEN: every Sheet3 member has been created
    for eleTag, secTag, node1, node2, eleType in connectivity:
        if eleType not in ('Beam', 'Column'):
            raise ValueError(f"unknown element type {eleType!r} for eleTag {eleTag}")
        length = math.dist(node_coords[node1], node_coords[node2])
        if joints in ('rigid', 'scissors'):
            (x1, y1), (x2, y2) = node_coords[node1], node_coords[node2]
            if eleType == 'Column':
                if not (x1 == x2 and y2 > y1):
                    raise ValueError(f"column {eleTag} must run bottom to top")
                off_i = GRADE_BEAM_DEPTH / 2.0 if y1 == base_y else beam_half[node1]
                off_j = beam_half[node2]
                end_i, end_j = node1, node2
            else:
                if not (y1 == y2 and x2 > x1):
                    raise ValueError(f"beam {eleTag} must run left to right")
                off_i, off_j = col_half[node1], col_half[node2]
                # rigid joints: the beam meets the column at the same node
                end_i, end_j = beam_node_of.get(node1, node1), beam_node_of.get(node2, node2)
            transf = transf_with_offsets(eleType, off_i, off_j)
            clear = length - off_i - off_j
        else:
            transf = BEAM_TRANSF if eleType == 'Beam' else COL_TRANSF
            end_i, end_j, clear = node1, node2, length
        end_i = footing_node_of.get(end_i, end_i)   # ground columns sit on the footing spring
        if integration == 'HingeRadau':
            # Mattock (1967): Lp = 0.5d_eff + 0.05*shear_span, with the
            # inflection point at half the member's flexible (clear) length.
            # Explicit modelling assumption, varied in the validation study.
            lp = hinge_scale*(0.5*sections[secTag]['effective_depth'] + 0.05*clear/2)
            if not (lp > 0 and 8*lp < clear):
                raise ValueError(f'Hinge regions overlap for element {eleTag}: Lp={lp}')
            op.beamIntegration('HingeRadau', eleTag, secTag, lp, secTag, lp, secTag)
            op.element('forceBeamColumn', eleTag, end_i, end_j, transf, eleTag,
                       '-iter', ELE_MAX_ITER, ELE_TOL)
            hinge_lengths[eleTag] = lp
        elif integration == 'Lobatto':
            op.element('nonlinearBeamColumn', eleTag, end_i, end_j,
                       n_int_pts, secTag, transf,
                       '-iter', ELE_MAX_ITER, ELE_TOL, '-integration', 'Lobatto')
        else:
            raise ValueError('integration must be HingeRadau or Lobatto')
        (beam_tags if eleType == 'Beam' else column_tags).append(eleTag)  # main update
        if verbose:
            print(f"element define: ID={eleTag, secTag, end_i, end_j}, type={eleType}, "
                  f"clear length={clear:.0f} mm")

    # -------------------------------------------------------- lumped masses
    node_mass = {}
    df = pd.read_excel(xlsx, sheet_name="Sheet4", header=2)
    df = df[df['node'].notna()]
    for _, row in df.iloc[0:20].iterrows():
        node = int(row["node"])
        mass = float(row["mass on each node(KN/mms^2)"])
        node_mass[node] = mass
        op.mass(node, mass, mass if mass_y else 0.0)
        if verbose:
            print(f"assinged_mass to node : ID={node},node{node} "
                  f"mass={mass:.2f}KN/mms^2")

    # -------------------------------------------------------- gravity loads
    node_load = {}
    op.timeSeries("Linear", GRAVITY_TS)
    op.pattern('Plain', GRAVITY_PATTERN, GRAVITY_TS)
    # INPUT:      gravity_loads - {node: kN} for the chosen combination
    # OPERATION:  apply one floor node's vertical load at the column-side node
    # OUTPUT:     node_load[node]; nodal loads in the gravity pattern
    # STOPS WHEN: all 20 floor nodes are loaded
    for node, load_ in gravity_loads.items():
        node_load[node] = load_
        op.load(node, 0.0, load_, 0.0)  # main update: gravity load at node
        if verbose:
            print(f"gravity_loadassigned: ID={node},force={load_:.0f} KN ")

    # ---------------------------------------------------- derived quantities
    floor_heights = [y - base_y for y in floor_levels]
    _levels = [base_y] + list(floor_levels)
    storey_heights = [_levels[i + 1] - _levels[i] for i in range(len(_levels) - 1)]
    floor_masses = [sum(node_mass.get(n, 0.0) for n in floor_nodes[y])
                    for y in floor_levels]

    model = {
        'sections': sections,
        'element_sections': {v['element']: k for k,v in sections.items()},
        'n_int_pts': 6 if integration == 'HingeRadau' else n_int_pts,
        'hinge_lengths_mm': hinge_lengths,
        'assumptions': {'eps_su': eps_su, 'core_limit': core_limit,
                        'cover_residual': cover_residual, 'fiber_scale': fiber_scale,
                        'beam_confinement': 'unconfined', 'Ec': EC0,
                        'steel': 'Steel02 + MinMax fracture at +/-eps_su',
                        'steel_hardening': STEEL_HARDENING,
                        'integration': integration, 'hinge_scale': hinge_scale,
                        'hinge_length_rule': 'Mattock: 0.5d_eff + 0.05(L/2), L = '
                        + ('node-to-node length' if joints == 'centreline' else 'clear length'),
                        'gravity_combination': '{}: {}*Dead + {}*Live'.format(
                            gravity_combo, *GRAVITY_COMBOS[gravity_combo]),
                        'joints': joints, 'joint_gamma_max': joint_gamma_max,
                        'base': base, 'diaphragm': diaphragm},
        'joints': joint_info,
        'joint_elements': sorted(j['element'] for j in joint_info.values()),
        'footing_elements': footing_elements,
        'node_coords': node_coords,
        'base_y': base_y,
        'base_nodes': base_nodes,
        'floor_levels': floor_levels,
        'floor_nodes': floor_nodes,
        'floor_master_nodes': floor_master_nodes,
        'roof_node': floor_master_nodes[-1],
        'floor_heights': floor_heights,
        'storey_heights': storey_heights,
        'floor_masses': floor_masses,
        'column_tags': column_tags,
        'beam_tags': beam_tags,
        'element_tags': sorted(column_tags + beam_tags),
        'node_mass': node_mass,
        'node_load': node_load,
        'reactions': {}, 'lambda': [], 'omega': [], 'freq': [],
        'period': [], 'shapes': {}, 'a0': None, 'a1': None,
    }

    if verbose:
        print(f"Model from {os.path.basename(xlsx)}: {len(node_coords)} nodes, "
              f"{len(base_nodes)} supports, {len(floor_levels)} floors, "
              f"{len(column_tags)} columns, {len(beam_tags)} beams, "
              f"masters={floor_master_nodes}")

    # ======================================================================
    # 2. GRAVITY ANALYSIS
    # ======================================================================
    if gravity:
        op.system('BandGeneral')
        op.constraints('Transformation')
        op.numberer('RCM')
        op.test('NormUnbalance', 1.0e-5, 100, 0)
        op.algorithm('Newton')
        op.integrator('LoadControl', 1.0 / gravity_steps)

        if reaction_file:
            op.recorder('Node', '-file', reaction_file, '-time',
                        '-node', *base_nodes, '-dof', 1, 2, 3, 'reaction')

        op.analysis('Static')
        ok = op.analyze(gravity_steps)
        if ok != 0:
            raise RuntimeError(f"gravity analysis failed (analyze returned {ok})")

        op.reactions()
        model['reactions'] = {n: op.nodeReaction(n, 2) for n in base_nodes}
        if verbose:
            for node, ry in model['reactions'].items():
                print(f"reaction at node {node} in y direction:  {ry}")
            print("total vertical base reaction: "
                  f"{sum(model['reactions'].values()):.3f} kN")

        # freeze the gravity loads so the next analysis starts from this state
        if hold:
            op.loadConst('-time', 0.0)
            op.wipeAnalysis()

    # ======================================================================
    # 3. MODAL ANALYSIS AND RAYLEIGH DAMPING
    # ======================================================================
    if modal:
        lambdas = op.eigen(num_modes)
        omegas = [lam ** 0.5 for lam in lambdas]
        freqs = [w / (2 * math.pi) for w in omegas]
        periods = [1.0 / f for f in freqs]

        if verbose:
            print(f"Natural periods (s): {[f'{T:.3f}' for T in periods]}")
            print(f"Angular frequencies (rad/s): {[f'{w:.3f}' for w in omegas]}")
            print(f"Natural frequencies (Hz): {[f'{f:.3f}' for f in freqs]}")

        nodes_list = [base_nodes[0]] + list(floor_master_nodes)
        shapes = {}
        for m in range(1, min(n_shapes, num_modes) + 1):
            shapes[m] = {}
            if verbose:
                print(f"modeshape: {m}")
            for n in nodes_list:
                vec = op.nodeEigenvector(n, m)
                shapes[m][n] = tuple(vec)
                if verbose:
                    print(f"vec:  {vec}")

        # classical Rayleigh damping anchored to two modes
        w_i = omegas[damping_modes[0] - 1]
        w_j = omegas[damping_modes[1] - 1]
        a0 = zeta * 2.0 * w_i * w_j / (w_i + w_j)
        a1 = 2.0 * zeta / (w_i + w_j)

        model.update({'lambda': lambdas, 'omega': omegas, 'freq': freqs,
                      'period': periods, 'shapes': shapes, 'a0': a0, 'a1': a1})
        if verbose:
            print(f"Rayleigh damping ({zeta:.0%}, modes {damping_modes}): "
                  f"a0={a0:.6f}, a1={a1:.6f}")

    return model


if __name__ == "__main__":
    m = build_model(verbose=False)
    print("floor master nodes :", m['floor_master_nodes'])
    print("storey heights     :", m['storey_heights'])
    print("floor masses       :", [f"{x:.4f}" for x in m['floor_masses']])
    print("periods (s)        :", [f"{t:.3f}" for t in m['period'][:3]])
    print("rayleigh a0, a1    :", m['a0'], m['a1'])
