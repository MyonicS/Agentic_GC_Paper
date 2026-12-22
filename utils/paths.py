"""Where things are. Everything is relative to the repository, so the notebook runs from any place."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"                                   # the dataset from Zenodo
EXPORT1 = DATA / "2026-12-01-alcohol-mixuture"         # campaign 1, liquid-injection GC
EXPORT2 = DATA / "2026-12-09-calibration-bottle"       # campaign 2, on-line GC
DRAWINGS = ROOT / "drawings"                           # panels and figures drawn by hand
ICONS = DRAWINGS / "icons"
RES = ROOT / "results"                                 # tables written by the notebook
FIG = ROOT / "figures"                                 # figures written by the notebook
WORK = ROOT / ".work"                                  # scratch copies of the agent's folders
for d in (RES, FIG):
    d.mkdir(exist_ok=True)
