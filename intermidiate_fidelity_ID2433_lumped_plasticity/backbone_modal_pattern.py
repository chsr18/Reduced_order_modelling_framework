"""Backbone extraction - method 2 of 4: MODAL (FIRST-MODE) PATTERN.

Load pattern : F_i = m_i * phi_i1 / sum(m * phi_1), floor mass times
               first-mode displacement, computed from the model at run time
               (Floor 1 ... roof = 0.071, 0.146, 0.213, 0.269, 0.302).
Control      : roof drift at node 306; targets +/-0.05 ... 4.5 %, 3 cycles each
               (the same protocol as the height pattern).
Results      : backbone_extraction_results/modal_pattern/
               global response curve : global_response/global_response_curve.png
               backbone              : backbone_data/modal_pattern_backbone_points.csv

All the work is done by backbone_extraction_main.py; this file only names the
pattern. Run:  python backbone_modal_pattern.py   (takes several minutes)
"""

from backbone_extraction_main import run_backbone_extraction


if __name__ == "__main__":
    run_backbone_extraction("modal_pattern")
