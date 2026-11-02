"""Backbone extraction - method 4 of 4: STORY 5 MODAL PATTERN.

Load pattern : SRSS-conditioned combination of the frame's own modes for
               Story 5 shear, roof force = 1
               (Floor 1 ... roof = -0.089, -0.142, -0.052, 0.338, 1.000).
Control      : Story 5 drift; the roof (node 306) is moved by displacement
               control and steered until Story 5 reaches each target:
               +/-0.1 ... 8 %, 3 cycles each (same protocol as Stories 1-4).
Results      : backbone_extraction_results/story5_modal_pattern/
               global response curve : global_response/global_response_curve.png
               backbone              : backbone_data/story5_modal_pattern_backbone_points.csv
               (use only Story 5's backbone from this run)

All the work is done by backbone_extraction_main.py; this file only names the
pattern. Run:  python backbone_story5_modal_pattern.py   (takes several minutes)
"""

from backbone_extraction_main import run_backbone_extraction


if __name__ == "__main__":
    run_backbone_extraction("story5_modal_pattern")
