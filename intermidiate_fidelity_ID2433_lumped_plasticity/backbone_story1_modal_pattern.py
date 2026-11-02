"""Backbone extraction: STORY 1 MODAL PATTERN (with isolation pair).

Load pattern : SRSS-conditioned combination of the frame's own modes for
               Story 1 shear, roof force = 1
               (Floor 1 ... roof = 0.762, 1.230, 1.301, 1.144, 1.000),
               plus an isolation pair P = 0.80 at Floor 1 (Story 1 has no
               floor below it), which raises Story 1 shear only.
Control      : Story 1 drift; the roof (node 306) is moved by displacement
               control and steered until Story 1 reaches each target:
               +/-0.1 ... 8 %, 3 cycles each.
Results      : backbone_extraction_results/story1_modal_pattern/
               backbone : backbone_data/story1_modal_pattern_backbone_points.csv
               (use only Story 1's backbone from this run)

All the work is done by backbone_extraction_main.py; this file only names the
pattern. Run:  python backbone_story1_modal_pattern.py   (takes several minutes)
"""

from backbone_extraction_main import run_backbone_extraction


if __name__ == "__main__":
    run_backbone_extraction("story1_modal_pattern")
