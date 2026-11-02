"""Audit/extend extraction with the original frame, preserving accepted steps.

history: reproduce the original three-cycle height-pattern protocol, then
attempt 4.5--6% roof drift. roof_probe: independent positive/negative roof-load
pushovers to exercise Story 5 beyond the range reached by the height pattern.
The latter is supplemental calibration under a different loading path.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'python_scripts/backbone_extraction_full_resolution_ID2433.py'
OUT = ROOT / 'results/simulink/nltha_completion_20260919'


def build(output):
    os.environ['ID2433_CYCLIC_OUTPUT'] = str(output)
    # Execute the existing model and helper definitions, before its protocol.
    # No model properties, geometry, gravity loads, or materials are changed.
    source = SOURCE.read_text(encoding='utf-8')
    prefix = source.split('# DRIFT PROTOCOL: 3 CYCLES AT EACH DRIFT LEVEL')[0]
    scope = {'__file__': str(SOURCE), '__name__': 'calibration_model'}
    exec(compile(prefix, str(SOURCE), 'exec'), scope)
    op = scope['op']
    scope['u_grav_cyclic'] = op.nodeDisp(scope['ctrlNode'], 1)
    return scope


def run_case(name, protocol=None, sign=None, story_limit=120, load_weights=None):
    folder = OUT / name
    folder.mkdir(parents=True, exist_ok=True)
    s = build(folder)
    op = s['op']
    op.logFile(str(folder / 'solver.log'), '-noEcho')
    weights = np.array([4500, 8400, 12300, 16200, 20100], dtype=float)
    weights /= weights.sum()
    if sign is not None:
        op.remove('loadPattern', 100)
        op.pattern('Plain', 101, 100)
        op.load(206043, 1.0, 0.0, 0.0)
        s['latPatternTag'] = 101
        weights = np.array([0., 0., 0., 0., 1.])
        protocol = [sign * .06]
    elif load_weights is not None:
        # Replace only the lateral load pattern. Geometry, gravity loading,
        # materials, control node, analysis protocol and recorders are kept.
        weights = np.asarray(load_weights, dtype=float)
        if weights.shape != (5,) or not np.all(np.isfinite(weights)) or np.any(weights < 0):
            raise ValueError('load_weights must contain five finite nonnegative values')
        weights = weights / weights.sum()
        op.remove('loadPattern', 100)
        op.pattern('Plain', 101, 100)
        for node, weight in zip(s['floor_nodes'], weights):
            op.load(node, float(weight), 0.0, 0.0)
        s['latPatternTag'] = 101

    # Keep tight displacement convergence; reduce step rather than relaxing
    # tolerance or accepting a nonconverged state.
    algorithms = [('Newton',), ('KrylovNewton',), ('NewtonLineSearch', '-type', 'Bisection')]
    completed = []
    status = 'completed'
    failure = None
    for target_id, drift in enumerate(protocol):
        s['active_target_id'] = target_id
        s['active_target_roof_drift'] = drift
        target = s['u_grav_cyclic'] + drift * s['roofHeight']
        print(f'{name}: target {target_id + 1}/{len(protocol)} = {drift*100:g}%', flush=True)
        count = 0
        while abs(target-op.nodeDisp(s['ctrlNode'], 1)) > 1e-6:
            remaining = target-op.nodeDisp(s['ctrlNode'], 1)
            base_step = .25 if sign is not None or abs(drift) <= .01 else .5
            ok = -1
            for divisor in (1, 2, 5, 10, 50, 100):
                increment = np.sign(remaining) * min(abs(remaining), base_step/divisor)
                for algo in algorithms:
                    s['setup_static_analysis'](increment, 'NormDispIncr', 1e-6, 80, algo)
                    ok = op.analyze(1)
                    if ok == 0:
                        break
                if ok == 0:
                    break
            if ok != 0:
                status = 'nonconvergence'
                failure = {'target_id': target_id, 'target_drift': drift,
                           'accepted_roof_drift': s['results'][-1]['roof_drift']}
                break
            if s['record_step']() != 0:
                raise RuntimeError('Nonfinite extraction response')
            count += 1
            if sign is not None and sign*s['story_results'][-1]['interstory_disp_rel_gravity_mm'] >= story_limit:
                status = 'story_limit_reached'
                break
            if count > 40000:
                status = 'step_limit'
                break
        if status == 'completed':
            completed.append(drift)
            s['record_load_reversal'](target_id, drift)
        # Preserve every accepted point, including any incomplete branch.
        pd.DataFrame(s['story_results']).to_csv(folder/'accepted_stories.csv', index=False)
        pd.DataFrame(s['results']).to_csv(folder/'accepted_roof.csv', index=False)
        if status != 'completed':
            break
    frame = pd.DataFrame(s['story_results'])
    summary = {'status': status, 'requested_protocol': protocol,
               'completed_targets': completed, 'failure': failure,
               'floor_load_weights': weights.tolist(),
               'control_node': s['ctrlNode'], 'gravity_reference_matches_control_node': True,
               'source_sha256': hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
               'accepted_steps': len(s['results'])-1,
               'roof_drift_min': min(r['roof_drift'] for r in s['results']),
               'roof_drift_max': max(r['roof_drift'] for r in s['results']),
               'story_ranges_mm': frame.groupby('story').interstory_disp_rel_gravity_mm.agg(['min','max']).to_dict('index')}
    (folder/'summary.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2), flush=True)
    op.wipe()


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('mode', choices=['history', 'modal_history', 'roof_probe', 'monotonic_height'])
    args = parser.parse_args()
    if args.mode == 'history':
        levels = [.0005,.001,.005,.01,.015,.02,.025,.03,.035,.04,.045,.05,.055,.06]
        protocol = [direction*level for level in levels for cycle in range(3) for direction in (1,-1)]
        run_case('extended_history', protocol=protocol)
    elif args.mode == 'modal_history':
        # Match model_and_hysteresis_simulink/cyclic_protocol_ID2433.m exactly.
        masses = np.array([0.265836391, 0.265037462, 0.264068425,
                           0.263099388, 0.258875382])
        first_mode = np.array([0.28719683044215755, 0.5968428503937552,
                               0.873590202676474, 1.1087369305572676,
                               1.2445449715120325])
        modal_weights = masses * first_mode
        modal_weights /= modal_weights.sum()
        levels = [.0005,.001,.005,.01,.015,.02,.025,.03,.035,.04,.045,.05,.055,.06]
        protocol = [direction*level for level in levels for cycle in range(3) for direction in (1,-1)]
        run_case('modal_extended_history', protocol=protocol,
                 load_weights=modal_weights)
    elif args.mode == 'monotonic_height':
        for sign, name in [(1,'monotonic_height_positive'),(-1,'monotonic_height_negative')]:
            run_case(name, protocol=[sign*x for x in [.01,.02,.03,.04,.045,.05,.055,.06]])
    else:
        for sign, name in [(1,'roof_probe_positive'),(-1,'roof_probe_negative')]:
            run_case(name, sign=sign)
