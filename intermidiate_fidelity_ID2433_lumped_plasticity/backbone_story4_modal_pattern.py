"""Backbone extraction - method 3 of 4: STORY 4 MODAL PATTERN.

Load pattern : SRSS-conditioned combination of the frame's own modes for
               Story 4 shear, roof force = 1
               (Floor 1 ... roof = -0.076, -0.067, 0.157, 0.676, 1.000).
Control      : Story 4 drift; the roof (node 306) is moved by displacement
               control and steered until Story 4 reaches each target:
               +/-0.1 ... 6 %, 3 cycles each.
Results      : backbone_extraction_results/story4_modal_pattern/
               global response curve : global_response/global_response_curve.png
               backbone              : backbone_data/story4_modal_pattern_backbone_points.csv
               (use only Story 4's backbone from this run)

All the work is done by backbone_extraction_main.py; this file only names the
pattern. Run:  python backbone_story4_modal_pattern.py   (takes several minutes)
"""

from backbone_extraction_main import run_backbone_extraction


if __name__ == "__main__":
    run_backbone_extraction("story4_modal_pattern")
