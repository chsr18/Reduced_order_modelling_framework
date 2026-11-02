"""Auditable ID2433 pushover (kN, mm, s); no analysis runs on import.

Only converged, equilibrium-checked points form the capacity curve. A numerical
failure is not classified as collapse. See PUSHOVER_NOTES.md for assumptions.
"""
import argparse
import csv
import hashlib
import importlib
import json
from pathlib import Path
import numpy as np
import openseespy.opensees as op
import model_builder as mb


def lateral_force_distribution(model, pattern='mode1', mode=1, k=2., total_base_shear=1.):
    """Reference lateral force at every floor node.

    PURPOSE:     Build the pushover load pattern, node by node.
    INPUTS:      model - dict from mb.build_model (floor nodes, masses, mode
                 shapes); pattern - 'mode1', 'power' or 'uniform'; mode - int,
                 mode used by 'mode1'; k - float, height exponent for 'power';
                 total_base_shear - float, kN, sum of all reference forces.
    PROCESS:     Floor share F_i ~ m_i*phi_i (mode1), m_i*h_i^k (power) or m_i
                 (uniform), with phi_i read at the floor's reference node. Each
                 floor force is then split over that floor's nodes in proportion
                 to their lumped mass, i.e. where the floor's inertia acts.
    OUTPUTS:     tuple (dict {node: horizontal force kN}, pattern name).
    ASSUMPTIONS: With a rigid diaphragm the split is irrelevant (the diaphragm
                 sums the node forces); without one it keeps the beams from
                 carrying a whole floor's force axially to one node.
    """
    masters = model['floor_master_nodes']
    masses = np.asarray(model['floor_masses'])
    if pattern == 'mode1':
        phi = np.array([model['shapes'][mode][n][0] for n in masters])
        terms = masses*phi*np.sign(phi[-1])
    elif pattern == 'power':
        terms = masses*np.asarray(model['floor_heights'])**k
    elif pattern == 'uniform':
        terms = masses
    else:
        raise ValueError(pattern)
    if np.any(terms <= 0) or not np.isfinite(terms).all():
        raise ValueError('Pushover requires a positive lateral distribution')
    # Unit reference base shear in kN: load factor equals applied shear in kN.
    floor_force = total_base_shear*terms/terms.sum()
    forces = {}
    # INPUT:      floor_force - kN per floor, bottom to top; node_mass per node
    # OPERATION:  split one floor's force over its nodes by lumped mass
    # OUTPUT:     forces[node] - kN
    # STOPS WHEN: every floor is split
    for y, f_floor, m_floor in zip(model['floor_levels'], floor_force, masses):
        for n in model['floor_nodes'][y]:
            forces[n] = f_floor*model['node_mass'][n]/m_floor  # main update: node force
    return forces, pattern


def floor_displacements(model):
    """Horizontal displacement of every floor, mm.

    PURPOSE:     One displacement per floor that stays meaningful when there is
                 no diaphragm and the floor's nodes move by different amounts.
    INPUTS:      model - dict from mb.build_model (floor_levels, floor_nodes).
    PROCESS:     Mean of op.nodeDisp(node, 1) over the floor's nodes.
    OUTPUTS:     numpy array, mm, floor 1 to roof (total, not from gravity).
    ASSUMPTIONS: Equal weighting of the nodes; with a diaphragm all are equal.
    """
    # INPUT:      floor_nodes - {floor y: node tags}
    # OPERATION:  average the X displacement of one floor's nodes
    # OUTPUT:     array of floor displacements, mm
    # STOPS WHEN: every floor is averaged
    return np.array([np.mean([op.nodeDisp(n, 1) for n in model['floor_nodes'][y]])
                     for y in model['floor_levels']])  # main update: floor mean


def roof_spread(model):
    """Difference in X displacement between the right and left roof nodes, mm.

    PURPOSE:     Measure how much the roof beams have elongated in total.
    INPUTS:      model - dict from mb.build_model.
    PROCESS:     nodeDisp(right roof node) - nodeDisp(left roof node).
    OUTPUTS:     float, mm; positive = the roof has lengthened.
    ASSUMPTIONS: Zero by construction with a rigid diaphragm.
    """
    roof = model['floor_nodes'][model['floor_levels'][-1]]
    return op.nodeDisp(roof[-1], 1) - op.nodeDisp(roof[0], 1)


def setup_static(model, increment, algorithm, tolerance):
    op.wipeAnalysis()
    op.constraints('Transformation')
    op.numberer('RCM')
    op.system('UmfPack')
    op.test('NormUnbalance', tolerance, 100, 0)
    op.algorithm(*algorithm)
    op.integrator('DisplacementControl', model['roof_node'], 1, increment)
    op.analysis('Static')


def material_state(model):
    """Edge strain = axial strain - (y - area centroid)*curvature.

    Edge limits conservatively precede crushing of the outermost discrete fiber.
    When the model has scissors joints, also reports the largest joint panel
    moment as a fraction of its cracking moment (joint_crack_ratio) and of its
    strength (joint_utilization), with the joint's column-side node.
    """
    state = dict(core_utilization=0., cover_compression=0., steel_abs_strain=0.,
                 core_element=None, core_ip=None, cover_element=None, steel_element=None)
    for ele, tag in model['element_sections'].items():
        sec = model['sections'][tag]
        yc = sec['centroid_y']
        steel_ys = [v[0]-yc for v in sec['bars']]
        for ip in range(1, model['n_int_pts']+1):
            axial, curvature = op.sectionDeformation(ele, ip)
            cover = max(0., -(axial-(sec['d']/2-yc)*curvature),
                        -(axial-(-sec['d']/2-yc)*curvature))
            steel = max(abs(axial-min(steel_ys)*curvature), abs(axial-max(steel_ys)*curvature))
            if cover > state['cover_compression']:
                state.update(cover_compression=cover, cover_element=ele)
            if steel > state['steel_abs_strain']:
                state.update(steel_abs_strain=steel, steel_element=ele)
            if 'epscu' in sec:      # any confined core: columns, and model_builder_2 beam hinges
                yc_core = sec['core_y']
                core = max(0., -(axial-(yc_core-yc)*curvature), -(axial-(-yc_core-yc)*curvature))
                util = core/sec['epscu']
                if util > state['core_utilization']:
                    state.update(core_utilization=util, core_element=ele, core_ip=ip)
    state.update(joint_crack_ratio=0., joint_utilization=0., joint_node=None)
    # INPUT:      model['joints'] - {node: joint dict with element, M_cr, M_max (kN-mm)}
    # OPERATION:  read one joint panel's moment and compare with its cracking
    #             moment and its strength
    # OUTPUT:     state joint_crack_ratio, joint_utilization, joint_node
    # STOPS WHEN: every joint has been checked (none in a centreline model)
    for node, j in (model.get('joints') or {}).items():
        moment = abs(op.eleResponse(j['element'], 'basicForce')[2])
        state['joint_crack_ratio'] = max(state['joint_crack_ratio'], moment / j['M_cr'])
        if moment / j['M_max'] > state['joint_utilization']:
            state.update(joint_utilization=moment / j['M_max'], joint_node=node)  # main update
    return state


def run_pushover(output='outputs/pushover_validation/reference', target=800., pattern='mode1',
                 step=.5, min_step=.0005, n_int_pts=10, fiber_scale=1, tolerance=1e-4,
                 eps_su=.10, core_limit='priestley', cover_residual=0., strength_loss=.20,
                 integration='HingeRadau', hinge_scale=1., gravity_combo='p695',
                 joints='rigid', joint_gamma_max=mb.JOINT_GAMMA_MAX, base='fixed',
                 diaphragm=False, builder='model_builder'):
    if min(target,step,min_step,tolerance) <= 0 or min_step > step:
        raise ValueError('Invalid target, increment, or tolerance')
    # builder: 'model_builder' (default, the original model) or 'model_builder_2'
    # (beam hinge zones confined); both expose the same build_model and constants
    bm = importlib.import_module(builder)
    out = Path(output).resolve()
    out.mkdir(parents=True, exist_ok=True)
    input_hashes = {str(p):hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in
        (bm.DEFAULT_XLSX,bm.rc.DETAIL_XLSX,Path(bm.__file__),Path(__file__),Path(bm.rc.__file__))}
    op.logFile(str(out/'opensees.log'), '-noEcho')
    model = bm.build_model(verbose=False, n_int_pts=n_int_pts, fiber_scale=fiber_scale,
                           eps_su=eps_su, core_limit=core_limit, cover_residual=cover_residual,
                           integration=integration, hinge_scale=hinge_scale,
                           gravity_combo=gravity_combo, joints=joints,
                           joint_gamma_max=joint_gamma_max, base=base, diaphragm=diaphragm)
    forces, label = lateral_force_distribution(model, pattern)
    masters, base = model['floor_master_nodes'], model['base_nodes']
    u_gravity = floor_displacements(model)
    ctrl_gravity = op.nodeDisp(model['roof_node'],1)
    spread_gravity = roof_spread(model)
    weight = -sum(model['node_load'].values())
    gravity_error = abs(sum(model['reactions'].values())-weight)
    if gravity_error > 1e-5*weight:
        raise RuntimeError('Gravity does not balance applied load')
    initial_state = material_state(model)
    op.timeSeries('Linear',2)
    op.pattern('Plain',2,2)
    for n, fx in forces.items():
        op.load(n,float(fx),0.,0.)
    op.reactions()
    v0 = -sum(op.nodeReaction(n,1) for n in base)
    records = [dict(roof_disp_mm=0.,base_shear_kN=v0,load_factor=0.,
        equilibrium_error_kN=abs(v0),vertical_error_kN=gravity_error,increment_mm=0.,
        max_storey_drift=0.,roof_spread_mm=0.,**initial_state,
        **{f'floor_{i+1}_disp_mm':0. for i in range(len(masters))})]
    attempts, events = [], {}
    status, termination, peak, next_report = 'target_reached', {}, 0., 25.
    algorithms = (('Newton',),('KrylovNewton',),('NewtonLineSearch','-type','Bisection'))
    while records[-1]['roof_disp_mm'] < target-1e-8:
        before = op.nodeDisp(model['roof_node'],1)
        increment = min(step,target-records[-1]['roof_disp_mm'])
        success = False
        while increment >= min_step*(1-1e-9):
            for algorithm in algorithms:
                setup_static(model,increment,algorithm,tolerance)
                code = op.analyze(1)
                attempts.append(dict(start_mm=before-ctrl_gravity,increment_mm=increment,
                    algorithm=algorithm[0],code=code,iterations=op.testIter()))
                if code == 0:
                    success = True
                    break
                if abs(op.nodeDisp(model['roof_node'],1)-before) > 1e-7:
                    raise RuntimeError('Failed analysis did not restore committed displacement')
            if success:
                break
            increment /= 2
        if not success:
            status = 'numerical_nonconvergence'
            termination = dict(last_converged_mm=records[-1]['roof_disp_mm'],
                next_increment_mm=increment,message='Not a demonstrated collapse point')
            break
        floor_u = floor_displacements(model)-u_gravity
        u = float(floor_u[-1])            # roof displacement = mean of the roof nodes
        op.reactions()
        v = -sum(op.nodeReaction(n,1) for n in base)
        applied = op.getLoadFactor(2)*sum(forces.values())
        vertical_error = abs(sum(op.nodeReaction(n,2) for n in base)-weight)
        balance = abs(v-applied)
        if not np.isfinite([u,v,applied,*floor_u]).all() or (
                balance > max(1e-3,1e-6*abs(applied)) or vertical_error > 1e-3):
            status = 'equilibrium_check_failed'
            termination = dict(roof_disp_mm=u,base_shear_kN=v,
                horizontal_error_kN=balance,vertical_error_kN=vertical_error)
            break
        if abs((op.nodeDisp(model['roof_node'],1)-before)-increment) > 1e-6:
            raise RuntimeError('Roof control increment was not satisfied')
        drifts = np.diff(np.r_[0.,floor_u])/np.asarray(model['storey_heights'])
        state = material_state(model)
        record = dict(roof_disp_mm=u,base_shear_kN=v,load_factor=op.getLoadFactor(2),
            equilibrium_error_kN=balance,vertical_error_kN=vertical_error,
            increment_mm=increment,max_storey_drift=float(max(abs(drifts))),
            roof_spread_mm=roof_spread(model)-spread_gravity,**state,
            **{f'floor_{i+1}_disp_mm':float(x) for i,x in enumerate(floor_u)})
        for event, occurred in (
            ('first_steel_yield',state['steel_abs_strain'] >= bm.FY/bm.ES),
            ('first_cover_peak',state['cover_compression'] >= abs(bm.EPS_C0)),
            ('first_cover_ultimate',state['cover_compression'] >= abs(bm.EPS_CU)),
            ('first_joint_cracking',state['joint_crack_ratio'] >= 1.)):
            if occurred and event not in events:
                events[event] = dict(record)
        if state['core_utilization'] >= 1.:
            status, termination = 'core_strain_limit', dict(record)
            break
        records.append(record)
        peak = max(peak,v)
        if u >= next_report:
            print(f'{u:8.2f} mm  V={v:9.2f} kN  core={state["core_utilization"]:.3f} '
                  f'balance={balance:.2e} kN',flush=True)
            next_report += 25.
        if strength_loss is not None and peak > 0 and v < (1-strength_loss)*peak:
            status, termination = 'strength_loss_limit',dict(record)
            break
        if max(abs(drifts)) >= .10:
            status, termination = 'storey_drift_limit',dict(record)
            break
    def save_csv(name,rows):
        with (out/name).open('w',newline='',encoding='utf-8') as f:
            writer = csv.DictWriter(f,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    save_csv('pushover_results.csv',records)
    if attempts:
        save_csv('solver_attempts.csv',attempts)
    peak_record = max(records,key=lambda r:r['base_shear_kN'])
    summary = dict(status=status,termination=termination,pattern=label,builder=builder,
        reference_forces_kN=forces,target_mm=target,step_mm=step,minimum_step_mm=min_step,
        residual_norm_tolerance=tolerance,accepted_steps=len(records)-1,
        failed_attempts=sum(r['code']!=0 for r in attempts),last_converged=records[-1],
        peak=peak_record,events=events,gravity_weight_kN=weight,
        gravity_balance_error_kN=gravity_error,seismic_weight_kN=sum(model['floor_masses'])*9810.,
        periods_s=model['period'][:3],assumptions=model['assumptions'],n_int_pts=model['n_int_pts'],
        hinge_lengths_mm=model['hinge_lengths_mm'],
        opensees_version=op.version(),
        max_horizontal_balance_error_kN=max(r['equilibrium_error_kN'] for r in records),
        max_vertical_balance_error_kN=max(r['vertical_error_kN'] for r in records),
        input_sha256=input_hashes)
    (out/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    (out/'section_inputs.json').write_text(json.dumps(model['sections'],indent=2),encoding='utf-8')
    final_sections = {e:[dict(force=op.sectionForce(e,i),deformation=op.sectionDeformation(e,i))
        for i in range(1,model['n_int_pts']+1)] for e in model['element_tags']}
    (out/'terminal_section_states.json').write_text(json.dumps(final_sections),encoding='utf-8')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8,5))
    ax.plot([r['roof_disp_mm'] for r in records],[r['base_shear_kN'] for r in records])
    ax.set(xlabel='Roof displacement from gravity equilibrium (mm)',ylabel='Base shear (kN)',
        title=f'ID2433 pushover: {pattern}\nTermination: {status}')
    ax.grid(alpha=.25)
    fig.tight_layout()
    fig.savefig(out/'pushover_curve.png',dpi=180)
    plt.close(fig)
    print(json.dumps(dict(status=status,steps=len(records)-1,last_mm=records[-1]['roof_disp_mm'],
        peak_kN=peak_record['base_shear_kN']),indent=2))
    op.wipe()
    return summary


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',default='outputs/pushover_validation/reference')
    p.add_argument('--target',type=float,default=800.)
    p.add_argument('--pattern',choices=['mode1','power','uniform'],default='mode1')
    p.add_argument('--step',type=float,default=.5)
    p.add_argument('--min-step',type=float,default=.0005)
    p.add_argument('--n-int-pts',type=int,default=10)
    p.add_argument('--fiber-scale',type=int,default=1)
    p.add_argument('--tolerance',type=float,default=1e-4)
    p.add_argument('--eps-su',type=float,default=.10)
    p.add_argument('--core-limit',choices=['priestley','legacy'],default='priestley')
    p.add_argument('--cover-residual',type=float,default=0.)
    p.add_argument('--integration',choices=['HingeRadau','Lobatto'],default='HingeRadau')
    p.add_argument('--hinge-scale',type=float,default=1.)
    p.add_argument('--gravity-combo',choices=sorted(mb.GRAVITY_COMBOS),default='p695')
    p.add_argument('--joints',choices=['rigid','scissors','centreline'],default='rigid')
    p.add_argument('--joint-gamma-max',type=float,default=mb.JOINT_GAMMA_MAX)
    p.add_argument('--base',choices=['fixed','footing'],default='fixed')
    p.add_argument('--diaphragm',action=argparse.BooleanOptionalAction,default=False)
    p.add_argument('--builder',choices=['model_builder','model_builder_2'],default='model_builder')
    result = run_pushover(**vars(p.parse_args()))
    if result['status'] in ('numerical_nonconvergence','equilibrium_check_failed'):
        raise SystemExit(2)
