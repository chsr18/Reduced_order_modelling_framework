"""Backbone extraction: STORY 2 MODAL PATTERN (with isolation pair).

Load pattern : SRSS-conditioned combination of the frame's own modes for
               Story 2 shear, roof force = 1
               (Floor 1 ... roof = 0.354, 0.828, 1.063, 1.066, 1.000),
               plus an isolation pair P = 0.55 (+P at Floor 2, -P at Floor 1),
               which raises Story 2 shear only.
Control      : Story 2 drift; the roof (node 306) is moved by displacement
               control and steered until Story 2 reaches each target:
               +/-0.1 ... 8 %, 3 cycles each.
Results      : backbone_extraction_results/story2_modal_pattern/
               backbone : backbone_data/story2_modal_pattern_backbone_points.csv
               (use only Story 2's backbone from this run)

All the work is done by backbone_extraction_main.py; this file only names the
pattern. Run:  python backbone_story2_modal_pattern.py   (takes several minutes)
"""

from backbone_extraction_main import run_backbone_extraction


if __name__ == "__main__":
    run_backbone_extraction("story2_modal_pattern")
