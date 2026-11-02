"""Fresh intermediate-fidelity run: one positive/negative pair per drift level."""
import os
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "single_cycle_comparison"
os.environ["ID2433_CYCLIC_OUTPUT"] = str(OUT)
os.environ["ID2433_CYCLES_PER_LEVEL"] = "1"
os.environ["ID2433_EXPORT_COMPARISON"] = "1"
os.environ["MPLBACKEND"] = "Agg"
runpy.run_path(str(ROOT / "python_scripts" / "backbone_extraction_full_resolution_ID2433.py"), run_name="__main__")
