"""Add a continuous, explicitly assumed Story 5 extension from roof probes.

F_extended(d) = F_original(d_end) + F_probe(d) - F_probe(d_end).
This preserves the entire original calibration and uses measured incremental
stiffness beyond it. The force offset is a modeling assumption, not a measured
continuation of the original cyclic path. Half and 1.5 times the measured
force increments are also exported to measure sensitivity to this assumption.
"""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/simulink/nltha_completion_20260919'


def main():
    original = ROOT/'model_and_hysteresis_simulink/input_data/envelope_points_all_roof_drifts.csv'
    base = pd.read_csv(original)
    audit = []
    candidates = {'anchored_probe': [], 'half_probe_increment': [], 'one_and_half_probe_increment': []}
    factors = {'anchored_probe':1.,'half_probe_increment':.5,'one_and_half_probe_increment':1.5}
    for sign, name, direction in [(1,'roof_probe_positive','positive'),(-1,'roof_probe_negative','negative')]:
        path = OUT/name/'accepted_stories.csv'
        probe = pd.read_csv(path).query('story==5')
        d = sign*probe.interstory_disp_rel_gravity_mm.to_numpy()
        f = probe.story_restoring_force.to_numpy()
        assert np.all(np.diff(d)>0) and np.isfinite(f).all()
        old = base[(base.story==5)&(base.direction==direction)]
        anchor = old.loc[old.abs_interstory_displacement_mm.idxmax()]
        end = abs(anchor.interstory_disp_rel_gravity_mm)
        offset = anchor.story_restoring_force - np.interp(end,d,f)
        # One-mm spacing retains the nonlinear shape without thousands of knots.
        grid = np.r_[np.arange(np.ceil(end),120.,1.),120.]
        grid = grid[grid > end+1e-8]
        assert grid[-1] <= d[-1]
        for magnitude in grid:
            measured = float(np.interp(magnitude,d,f))
            for method in candidates:
                force = anchor.story_restoring_force + factors[method]*(measured + offset - anchor.story_restoring_force)
                row = anchor.copy()
                row['interstory_disp_rel_gravity_mm'] = sign*magnitude
                row['story_restoring_force'] = force
                row['abs_interstory_displacement_mm'] = magnitude
                row['abs_restoring_force_kN'] = abs(force)
                # Supplemental points are NOT achieved 6% roof-drift targets.
                # NaN also excludes them from the original <=1.5% yield fit.
                row['target_abs_drift'] = np.nan
                row['roof_drift_percent'] = np.nan
                row['source'] = method+'_supplemental_story5_extension'
                row['target_id'] = np.nan
                row['step_index'] = np.nan
                row['roof_disp_mm'] = np.nan
                candidates[method].append(row)
            audit.append({'direction':direction,'displacement_mm':sign*magnitude,
                          'raw_probe_force_kN':measured,'anchor_offset_kN':float(offset),
                          'extended_force_kN':measured+offset,
                          'source_sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
    for method, rows in candidates.items():
        folder = OUT/method
        folder.mkdir(exist_ok=True)
        data = pd.concat([base,pd.DataFrame(rows)],ignore_index=True)
        data.to_csv(folder/'envelope_points_all_roof_drifts.csv',index=False)
    pd.DataFrame(audit).to_csv(OUT/'story5_extension_audit.csv',index=False)
    meta = {'method':'endpoint-anchored incremental roof-probe extension',
            'formula':'F_old(d_end) + F_probe(d) - F_probe(d_end)',
            'limitation':'Supplemental load path and constant force-offset assumption; not original-path calibration or independent validation.',
            'old_points_unchanged':True,'story5_new_range_mm':[-120.,120.],
            'baseline_sha256':hashlib.sha256(original.read_bytes()).hexdigest()}
    (OUT/'extension_method.json').write_text(json.dumps(meta,indent=2))
    print(json.dumps(meta,indent=2))


if __name__=='__main__':
    main()
