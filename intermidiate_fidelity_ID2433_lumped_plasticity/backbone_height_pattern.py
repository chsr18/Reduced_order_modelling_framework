"""Backbone extraction - method 1 of 4: HEIGHT PATTERN.

Load pattern : F_i = h_i / sum(h), floor force proportional to floor height
               (Floor 1 ... roof = 0.073, 0.137, 0.200, 0.263, 0.327).
Control      : roof drift at node 306; targets +/-0.05 ... 4.5 %, 3 cycles each.
Extra        : if a roof-drift target cannot converge, Story 5 is pushed on to
               +/-120 mm by the post-failure extension probe.
Results      : backbone_extraction_results/height_pattern/
               global response curve : global_response/global_response_curve.png
               backbone              : backbone_data/height_pattern_backbone_points.csv

All the work is done by backbone_extraction_main.py; this file only names the
pattern. Run:  python backbone_height_pattern.py   (takes several minutes)
"""

from backbone_extraction_main import run_backbone_extraction


if __name__ == "__main__":
    run_backbone_extraction("height_pattern")
