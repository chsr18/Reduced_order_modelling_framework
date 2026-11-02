"""Condense the frame model's lateral stiffness onto the ROM's five floor DOFs.

Writes python_rom_coupled/frame_condensed_K.csv (5 x 5, kN/mm), the linear
stiffness K_c of the coupled ROM (Patsialis & Taflanidis 2020, Section 2.1:
static condensation of the high-fidelity FEM to one lateral DOF per floor).

Method (flexibility by static analysis, no matrix export needed):
for floor j = 1..5 the gravity-loaded intermediate-fidelity OpenSees frame is
rebuilt and a 100 kN lateral load, spread over that floor's mass nodes in
proportion to node mass, is applied in one linear static step. The change of
the X displacements on the ROM node line (nodes 202043 ... 206043, the line
the backbones and the OpenSees references use) is column j of the flexibility
F (mm/kN); K_c = inv(F), symmetrised. P-delta of the leaning column under
gravity is included, as in the backbones and the time-history references.

    python condense_frame_stiffness_ID2433.py

Needs openseespy and the neighbouring intermidiate_fidelity_ID2433_lumped_plasticity project.
"""

import json
import sys
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
INTERMEDIATE = ROOT.parent / "intermidiate_fidelity_ID2433_lumped_plasticity"
sys.path.insert(0, str(INTERMEDIATE))
import openseespy.opensees as op  # noqa: E402
from model_builder import build_intermediate_fidelity_model  # noqa: E402

NODE_LINE = (202043, 203043, 204043, 205043, 206043)   # floors 1 ... roof
FLOOR_PREFIXES = (202, 203, 204, 205, 206)
LOAD_TOTAL_KN = 100.0                                  # small: the frame stays linear
OUT_CSV = HERE / "frame_condensed_K.csv"
GRAVITY_DIR = HERE / "_condensation_gravity"


def floor_flexibility(prefix):
    """Node-line displacement per kN of lateral load on one floor.

    PURPOSE:     One column of the 5 x 5 lateral flexibility of the frame.
    INPUTS:      prefix - int, node-tag prefix of the loaded floor (202 = floor 1
                 ... 206 = roof).
    PROCESS:     1) Rebuild the gravity-loaded frame (build_intermediate_fidelity_model).
                 2) Record the node-line X displacements u0.
                 3) Plain pattern: LOAD_TOTAL_KN spread over the floor's nodes with
                    X mass > 1e-3, in proportion to node mass.
                 4) One static step (Newton, LoadControl 1.0); u1 = new displacements.
                 5) Column = (u1 - u0) / LOAD_TOTAL_KN.
    OUTPUTS:     np.ndarray (5,), mm/kN, floors 1 ... roof.
    ASSUMPTIONS: Linear response under 100 kN; the gravity state is the
                 reference configuration (displacements measured from it).
    """
    build_intermediate_fidelity_model(GRAVITY_DIR)
    u0 = np.array([op.nodeDisp(n, 1) for n in NODE_LINE])
    nodes = [n for n in op.getNodeTags() if n // 1000 == prefix and op.nodeMass(n, 1) > 1e-3]
    mass = np.array([op.nodeMass(n, 1) for n in nodes])
    op.timeSeries("Linear", 901)
    op.pattern("Plain", 901, 901)
    # INPUT:      nodes, mass - the loaded floor's mass nodes (kN s^2/mm)
    # OPERATION:  apply this node's mass-proportional share of the floor load in X
    # OUTPUT:     nodal loads of pattern 901 (kN)
    # STOPS WHEN: every mass node of the floor is loaded
    for node, m in zip(nodes, mass):
        op.load(node, LOAD_TOTAL_KN * m / mass.sum(), 0.0, 0.0)  # main update: nodal load
    op.wipeAnalysis()
    op.constraints("Transformation")
    op.numberer("RCM")
    op.system("UmfPack")
    op.test("NormDispIncr", 1e-10, 50)
    op.algorithm("Newton")
    op.integrator("LoadControl", 1.0)
    op.analysis("Static")
    if op.analyze(1) != 0:
        raise RuntimeError(f"Static step failed for floor prefix {prefix}.")
    return (np.array([op.nodeDisp(n, 1) for n in NODE_LINE]) - u0) / LOAD_TOTAL_KN


def main():
    """Build K_c, check it and write the CSV with a small provenance JSON.

    PURPOSE:     Produce the coupled ROM's linear stiffness.
    INPUTS:      none.
    PROCESS:     F = [floor_flexibility(p) for p in FLOOR_PREFIXES] (columns);
                 K_c = inv(F), symmetrised; periods from eig(K_c, M_ROM) printed.
    OUTPUTS:     frame_condensed_K.csv (rows/columns floor_1 ... floor_5, kN/mm)
                 and frame_condensed_K.json (method, date, asymmetry, periods).
    ASSUMPTIONS: ROM floor masses equal the frame's floor mass sums.
    """
    # INPUT:      FLOOR_PREFIXES - the five loaded floors
    # OPERATION:  one flexibility column per loaded floor
    # OUTPUT:     F (5 x 5, mm/kN)
    # STOPS WHEN: all five floors are loaded
    F = np.column_stack([floor_flexibility(p) for p in FLOOR_PREFIXES])
    K = np.linalg.inv(F)
    asymmetry = float(np.abs(K - K.T).max() / np.abs(K).max())
    K = 0.5 * (K + K.T)
    names = [f"floor_{i}" for i in range(1, 6)]
    pd.DataFrame(K, index=names, columns=names).to_csv(OUT_CSV)

    sys.path.insert(0, str(HERE))
    from rom_id2433_coupled import rom_matrices
    w2 = np.sort(np.linalg.eigvals(np.linalg.solve(rom_matrices().M, K)).real)
    periods = (2 * np.pi / np.sqrt(w2)).tolist()
    (HERE / "frame_condensed_K.json").write_text(json.dumps({
        "created": date.today().isoformat(),
        "method": "flexibility by static analysis of the gravity-loaded frame; "
                  "100 kN per floor, spread by node mass; node line 202043-206043",
        "relative_asymmetry_before_symmetrising": asymmetry,
        "periods_with_rom_masses_s": periods}, indent=2) + "\n", encoding="utf-8")
    np.set_printoptions(precision=2, suppress=True, linewidth=140)
    print("K_c (kN/mm):\n", K)
    print("periods (s):", np.round(periods, 3), " asymmetry:", f"{asymmetry:.1e}")
    print(f"Saved {OUT_CSV}")


if __name__ == "__main__":
    main()
