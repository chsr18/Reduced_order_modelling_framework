# -*- coding: utf-8 -*-
"""
nltaID2433.py — non-linear time-history analysis of the ID2433 frame.

The model is built by ``model_builder.py`` — the same module used by
``geometry.py`` and ``pushover_ID2433.py`` — so all three analyses share
one structural definition.

Created on Sun Nov 23 02:42:55 2025
@author: chsr1
"""

import os

import matplotlib.pyplot as plt
import openseespy.opensees as op

import model_builder as mb

try:                                  # OpenSees' own helper, if it is installed
    from ReadRecord import ReadRecord as _read_record
except ImportError:                   # local fallback shipped with this project
    from read_record import read_record as _read_record

# ---------------------------------------------------------------- settings
RECORD_AT2 = os.path.join(os.path.dirname(mb.HERE), 'ground_motions', 'elCentro.at2')  # shared record folder
RECORD_DAT = os.path.join(mb.HERE, 'elCentro.dat')  # script, so it runs from
                                                   # any working directory
G = 9.81 * 1000.0        # mm/s^2
ZETA = 0.05              # Rayleigh damping ratio
DAMPING_MODES = (1, 2)
QUAKE_TS = 2
QUAKE_PATTERN = 2

# --------------------------------- build + gravity + modal + damping
# build_model() does the whole model, the gravity analysis, loadConst, the
# eigen analysis and the Rayleigh coefficients
model = mb.build_model(                       # units : KN, mm, seconds
    reaction_file=os.path.join(mb.HERE, 'node_reaction.out'),
    zeta=ZETA, damping_modes=DAMPING_MODES, verbose=True)
a0, a1 = model['a0'], model['a1']

# ------------------------------------------------------- ground motion
dt, n_pts = _read_record(RECORD_AT2, RECORD_DAT)
print(f"ground motion: {os.path.basename(RECORD_AT2)}, dt={dt} s, {n_pts} points")

op.timeSeries('Path', QUAKE_TS, '-filePath', RECORD_DAT, '-dt', dt, '-factor', G)
op.pattern('UniformExcitation', QUAKE_PATTERN, 1, '-accel', QUAKE_TS)

# stiffness-and-mass proportional damping over the whole frame
ele_tags = model['element_tags']
op.region(1, '-eleRange', min(ele_tags), max(ele_tags),
          '-rayleigh', a0, a1, 0.0, 0.0)

# ------------------------------------------------------------- analysis
op.system('BandGeneral')
op.constraints('Plain')
op.test('NormDispIncr', 1.0e-2, 10)
op.algorithm('Newton')
op.numberer('RCM')
op.integrator('Newmark', 0.5, 0.25)
op.analysis('Transient')

masters = model['floor_master_nodes']            # floor 1 .. roof, ascending
storey_heights = model['storey_heights']         # base->1, 1->2, ...

op.recorder('Node', '-file', os.path.join(mb.HERE, 'reactions_nlta.out'), '-time',
            '-node', *model['base_nodes'], '-dof', 1, 2, 3, 'reaction')
op.recorder('Node', '-file', os.path.join(mb.HERE, 'disp_floor_masters.out'), '-time',
            '-node', *masters, '-dof', 1, 'disp')

time = []
disp = {n: [] for n in masters}               # node -> [ux(t)]
drift = {i: [] for i in range(len(masters))}  # storey index (0 = ground->1st)

n_steps = n_pts
time_step = dt

for step in range(n_steps):
    ok = op.analyze(1, time_step)
    if ok != 0:
        print(f"Analysis failed at step {step} (t={step * time_step:.3f} s)")
        break
    time.append(step * time_step)
    ux = [op.nodeDisp(n, 1) for n in masters]
    for n, u in zip(masters, ux):
        disp[n].append(u)
    prev = 0.0                                # base is fixed
    for i, u in enumerate(ux):
        drift[i].append((u - prev) / storey_heights[i])
        prev = u

# ----------------------------------------------------------------- plots
for i, node in enumerate(masters, start=1):
    plt.plot(time, disp[node], label=f'floor {i} (node {node})')
plt.ylabel('Displacement (mm)')
plt.xlabel('Time (s)')
plt.title('Floor displacement histories')
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.show()

for i in range(len(masters)):
    plt.plot(time, drift[i], label=f'storey {i + 1}')
plt.ylabel('Inter-storey drift ratio')
plt.xlabel('Time (s)')
plt.title('Inter-storey drift histories')
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.show()

# ---------------------------------------------------------------- summary
print("\n--- peak response ---")
for i, node in enumerate(masters, start=1):
    print(f"Max displacement floor {i} (node {node}): "
          f"{max(disp[node], key=abs):.2f} mm")
for i in range(len(masters)):
    print(f"Max drift ratio storey {i + 1} "
          f"(h={storey_heights[i]:.0f} mm): {max(drift[i], key=abs):.6f}")
