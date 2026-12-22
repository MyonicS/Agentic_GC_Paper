"""Read a GC-agent campaign export (data.h5) and stand in for `lab_agent_gate.analysis`.

The agent's scripts read their data through `lab_agent_gate.analysis` (injections(), trace(),
check_assignments(), ...), which is part of GC-agent and not installed here. `install_shim()` registers a
small module under that name that answers the same calls from data.h5, so the agent's own code
(processing, model, judging) runs unchanged.

Layout of data.h5 (see the export's README.md): a table is a group with one dataset per column, the
`columns` attr (JSON) gives their order, and each dataset's `kind` attr is `number`, `text` (empty when
missing) or `time` (ISO 8601 UTC, empty when missing).
"""
from __future__ import annotations

import json
import os
import shutil
import sys
import types
from contextlib import contextmanager
from pathlib import Path

import h5py
import numpy as np
import pandas as pd


def read_table(g: h5py.Group) -> pd.DataFrame:
    """One data.h5 table group as a DataFrame; missing text/time values become NaN/NaT."""
    cols = {}
    for c in json.loads(g.attrs["columns"]):
        d, kind = g[c], g[c].attrs["kind"]
        if kind == "number":
            cols[c] = d[()]
        elif kind == "time":
            cols[c] = pd.to_datetime(pd.Series(d.asstr()[()]).replace("", None), utc=True, format="ISO8601")
        else:
            s = pd.Series(d.asstr()[()], dtype=object)
            s[s == ""] = np.nan
            cols[c] = s
    return pd.DataFrame(cols)


class CampaignH5:
    """The tables of a campaign export, read once; traces read on demand."""

    def __init__(self, path: str | Path):
        self.path = Path(path)
        with h5py.File(self.path) as f:
            self.attrs = dict(f.attrs)
            self.injections = read_table(f["injections"])
            self.assignments = read_table(f["results/assignments"])
            self.peaks = read_table(f["results/peaks"])

    def trace(self, row) -> tuple[np.ndarray, np.ndarray]:
        """(retention_time in min, signal) of one injection-table row."""
        with h5py.File(self.path) as f:
            g = f[row["trace_path"]]
            return g["retention_time"][()], g["signal"][()]

    def processing_hash(self) -> str:
        h = self.assignments["processing"].dropna().unique()
        return str(h[0]) if len(h) == 1 else ",".join(map(str, h))


@contextmanager
def in_dir(path: Path):
    """Run a block with `path` as the working directory (the agent's code uses relative paths)."""
    old = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(old)


def forget_agent_code(work: Path):
    """Unload the agent's modules: both campaigns have, for example, a `processing.py` of their own."""
    work = str(Path(work).resolve())
    for name, m in list(sys.modules.items()):
        if str(getattr(m, "__file__", None) or "").startswith(work):
            del sys.modules[name]
    # its scripts also add relative paths such as ".", which Python would keep resolving to the first campaign
    sys.path[:] = [p for p in sys.path if p == "" or (Path(p).is_absolute() and not p.startswith(work))]
    for p in [p for p in sys.path_importer_cache if not Path(p).is_absolute() or p.startswith(work)]:
        del sys.path_importer_cache[p]


def working_copy(data: CampaignH5, export: Path, work: Path) -> Path:
    """A fresh copy of the agent's folder in `work/<campaign>`, its assignments.csv taken from data.h5.

    The agent's code writes into its campaign folder, so it runs on this copy and `export` is never
    written to. Images, PDFs and HDF5 files are not needed and are left out.
    """
    cdir = Path(work) / Path(export).name
    forget_agent_code(Path(work))
    if cdir.exists():
        shutil.rmtree(cdir)
    shutil.copytree(Path(export) / "agent", cdir,
                    ignore=shutil.ignore_patterns("*.png", "*.pdf", "*.h5", "__pycache__"))
    data.assignments.to_csv(cdir / "assignments.csv", index=False)
    for p in ("analysis/s3", "analysis/s2b", "analysis", ""):
        if str(cdir / p) not in sys.path:
            sys.path.insert(0, str(cdir / p))
    return cdir


def judge_campaign(export: str | Path, work: str | Path):
    """Judge every mixture injection from data.h5 with the agent's own `analysis/report_prep.py`.

    Returns (data, J, BP, cdir): the CampaignH5, the judged injections, the predictions made before each
    batch, and the working copy of the agent's folder (its record is written to cdir/report/record).
    """
    export = Path(export)
    data = CampaignH5(export / "data.h5")
    install_shim(data)
    cdir = working_copy(data, export, Path(work))
    with in_dir(cdir):
        import report_prep
        J, BP = report_prep.judge_all()
    return data, J, BP, cdir


def install_shim(data: CampaignH5) -> types.ModuleType:
    """Register `lab_agent_gate.analysis` answering from `data`. Returns the module."""
    analysis = types.ModuleType("lab_agent_gate.analysis")
    analysis.__doc__ = f"stand-in reading {data.path}"
    analysis.injections = lambda *a, **k: data.injections.copy()
    analysis.trace = data.trace
    analysis.check_assignments = lambda *a, **k: data.assignments.copy()
    analysis.check_peaks = lambda *a, **k: data.peaks.copy()
    analysis.processing_hash = lambda *a, **k: data.processing_hash()
    analysis.ASSIGNMENT_COLUMNS = list(data.assignments.columns)
    analysis.PEAK_COLUMNS = list(data.peaks.columns)
    pkg = types.ModuleType("lab_agent_gate")
    pkg.__path__ = []
    pkg.analysis = analysis
    sys.modules["lab_agent_gate"] = pkg
    sys.modules["lab_agent_gate.analysis"] = analysis
    return analysis
