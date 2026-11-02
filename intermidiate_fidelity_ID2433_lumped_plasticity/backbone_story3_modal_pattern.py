"""Backbone extraction: STORY 3 MODAL PATTERN (with isolation pair).

Load pattern : SRSS-conditioned combination of the frame's own modes for
               Story 3 shear, roof force = 1
               (Floor 1 ... roof = 0.042, 0.239, 0.637, 0.908, 1.000),
               plus an isolation pair P = 0.40 (+P at Floor 3, -P at Floor 2),
               which raises Story 3 shear only.
Control      : Story 3 drift; the roof (node 306) is moved by displacement
               control and steered until Story 3 reaches each target:
               +/-0.1 ... 8 %, 3 cycles each.
Results      : backbone_extraction_results/story3_modal_pattern/
               backbone : backbone_data/story3_modal_pattern_backbone_points.csv
               (use only Story 3's backbone from this run)

All the work is done by backbone_extraction_main.py; this file only names the
pattern. Run:  python backbone_story3_modal_pattern.py   (takes several minutes)
"""

from backbone_extraction_main import run_backbone_extraction


if __name__ == "__main__":
    run_backbone_extraction("story3_modal_pattern")
