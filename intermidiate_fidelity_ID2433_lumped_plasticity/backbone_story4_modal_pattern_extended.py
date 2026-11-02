"""Backbone extraction: STORY 4 MODAL PATTERN, EXTENDED (with isolation pair).

Load pattern : SRSS-conditioned combination of the frame's own modes for
               Story 4 shear, roof force = 1
               (Floor 1 ... roof = -0.076, -0.067, 0.157, 0.676, 1.000),
               plus an isolation pair P = 0.25 (+P at Floor 4, -P at Floor 3),
               which raises Story 4 shear only, so Story 5 no longer gives
               way first as it did in backbone_story4_modal_pattern.py.
Control      : Story 4 drift; the roof (node 306) is moved by displacement
               control and steered until Story 4 reaches each target:
               +/-0.1 ... 8 %, 3 cycles each.
Results      : backbone_extraction_results/story4_modal_pattern_extended/
               backbone : backbone_data/story4_modal_pattern_extended_backbone_points.csv
               (use only Story 4's backbone from this run)

All the work is done by backbone_extraction_main.py; this file only names the
pattern. Run:  python backbone_story4_modal_pattern_extended.py   (takes several minutes)
"""

from backbone_extraction_main import run_backbone_extraction


if __name__ == "__main__":
    run_backbone_extraction("story4_modal_pattern_extended")
