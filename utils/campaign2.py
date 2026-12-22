"""Campaign 2 (on-line GC, data/2026-12-09-calibration-bottle): the data layer for the paper.

One trusted source for every campaign 2 number: figures and text read only from here.

- `rerun_agent()` runs the agent's own locked pipeline on a scratch copy of its folder, from the raw traces in
  data.h5 (through the `lab_agent_gate.analysis` shim of campaign_h5.py): `extract.py` (processing.py v3, hash
  e3595990: peak detection, naming by the model's proposals, the hand overrides) writes the peak table, which is
  compared with the agent's `assignments.csv` / `assignments_flags.csv`.
- `injection_table()` gives one row per injection (114) with its time, method, valve window, mode, phase and
  purpose (the paper's effort-by-purpose split).
- `score()` scores every switched-mode injection from that peak table by the spec's floors, as the agent's
  `analysis/score_measured.py` does, but unrounded and for every switched run (the agent's script selects runs
  by method name and skips the three S1b ramped runs `AG_S1b_R*w`). F4 uses the agent's no-twin rule
  (`analysis/f4_notwin.py`, operator seq 149/152) for every run. Checked against the agent's score files.

Length L = the last target's back edge at 1 % height + 0.3 min (the "required program"), for every injection.
"""
from __future__ import annotations

import os
import re
import runpy
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from utils.campaign_h5 import CampaignH5, in_dir, install_shim, working_copy
from utils.paths import EXPORT2 as EXPORT, WORK


TCD = ["Ar", "N2", "CO", "CO2"]
FID = ["CH4", "C2H4", "C2H6", "C3H6", "C3H8", "1-C4H8", "n-C4H10"]
TARGETS = {"TCD2C": TCD, "FID1B": FID}
# path of each target in switched mode (spec.md, "Targets"; confirmed by the locked assignment at S2a)
PATH = {"Ar": "molsieve", "N2": "molsieve", "CO": "molsieve", "CH4": "molsieve",
        "CO2": "bypass", "C2H4": "bypass", "C2H6": "bypass", "C3H6": "bypass", "C3H8": "bypass",
        "1-C4H8": "bypass", "n-C4H10": "bypass"}
RELAXED = {frozenset(("C3H6", "C3H8")), frozenset(("1-C4H8", "n-C4H10"))}   # F2 1.2 (operator seq 66)
FLOOR, FLOOR_RELAXED, L_MAX = 1.5, 1.2, 10.0
FEATURED = "AG_S5a_5W"                                    # the scientist's choice (seq 196)
FEATURED_SHOWN = ("S5a_rest_017", 3)                      # the injection the chromatograms show
NEVER_SHOW = ("S6r_024", 0)                               # ran right after the 180 °C sentinel
BASE = "Automation_0003"                                  # the base method, run as the canary


# %% the agent's pipeline, re-run from the raw traces

def rerun_agent(work: Path = WORK) -> tuple[CampaignH5, Path, dict]:
    """Re-run the agent's extract.py on a scratch copy; returns (data, cdir, differences against its tables)."""
    data = CampaignH5(EXPORT / "data.h5")
    install_shim(data)
    cdir = working_copy(data, EXPORT, Path(work))
    os.environ["LAB_AGENT_GATE_CAMPAIGN_DIR"] = str(cdir)
    argv = sys.argv
    try:
        with in_dir(cdir):
            sys.argv = ["extract.py"]
            runpy.run_path("extract.py", run_name="__main__")
    finally:
        sys.argv = argv
    diffs = {}
    key = ["run_uid", "row", "channel", "compound"]
    for name in ("assignments.csv", "assignments_flags.csv"):
        a = pd.read_csv(EXPORT / "agent" / name).set_index(key).sort_index()
        b = pd.read_csv(cdir / name).set_index(key).sort_index()
        d = {"rows_agent": len(a), "rows_rerun": len(b), "same_rows": bool(a.index.equals(b.index))}
        common = a.index.intersection(b.index)
        for c in a.columns:
            x, y = a.loc[common, c], b.loc[common, c]
            if x.dtype.kind in "fi" and y.dtype.kind in "fi":
                bad = ((x - y).abs() > 1e-9) | (x.isna() != y.isna())
            else:
                bad = x.fillna("").astype(str) != y.fillna("").astype(str)
            if bad.any():
                d[c] = int(bad.sum())
        diffs[name] = d
    return data, cdir, diffs


def peak_table(cdir: Path) -> pd.DataFrame:
    """The re-run peak table joined with its flags (one row per injection, channel and compound)."""
    a = pd.read_csv(cdir / "assignments.csv")
    f = pd.read_csv(cdir / "assignments_flags.csv")
    return a.merge(f[["run_uid", "row", "channel", "compound", "tag", "entry", "method_id", "flags", "height",
                      "back_edge_min", "note"]], on=["run_uid", "row", "channel", "compound"], how="left")


# %% injections: time, method, window, phase, purpose

def _v3(r) -> tuple[float | None, float | None]:
    ev = [(float(r[f"valve_events.{k}.time"]), int(r[f"valve_events.{k}.value"])) for k in range(3)
          if r.get(f"valve_events.{k}.position") == 3 and pd.notna(r.get(f"valve_events.{k}.time"))]
    offs = [t for t, v in ev if v == 0]
    ons = [t for t, v in ev if v == 1 and offs and t > offs[0]]
    return (offs[0], ons[0]) if offs and ons else (None, None)


def _purpose(r) -> str:
    """The paper's effort-by-purpose class of one injection (spec, user story 21)."""
    tag, m, sw = r.tag, r.method_id, r["mode"] == "switched"
    if tag.startswith("S1a1"):
        return "blank and base method"
    if tag.startswith("S1a2"):
        return "Plot-Q exploration"
    if m == "AG_S1a_G50_20":
        return "safety: sentinel"
    if tag.startswith("S4a1"):
        return "safety: new CO2-front table rows"
    if not sw:
        return "safety: run without the molsieve"     # the bypass twins (…T, and AG_S1b_R6 for R6w)
    if tag.startswith("S1b"):
        return "molsieve exploration"
    if tag.startswith(("S4b", "S5a_016", "S5a_rest", "S5b", "S5c", "S6t")):
        return "model-guided optimisation"           # S5b (optimizer designs) included
    if tag.startswith(("S6p", "S6v")):
        return "instrument checks"                    # during and after the sample-amount excursion (seq 180-186)
    return "validation"                               # replicates S4c, S5a_rep; robustness and replicates S6r


PURPOSES = ["blank and base method", "Plot-Q exploration", "molsieve exploration",
            "safety: run without the molsieve", "safety: sentinel", "safety: new CO2-front table rows",
            "model-guided optimisation", "validation", "instrument checks"]


def injection_table(data: CampaignH5) -> pd.DataFrame:
    t = data.injections.drop_duplicates(["run_uid", "row"]).copy()
    t["end"] = pd.to_datetime(t.end_utc, utc=True, format="ISO8601")
    t["start"] = t.end - pd.to_timedelta(t.duration_s, unit="s")
    win = t.apply(_v3, axis=1)
    t["t_open"] = [w[0] for w in win]
    t["t_close"] = [w[1] for w in win]
    t["mode"] = np.where(t.t_open.notna(), "switched", "bypass")
    t["phase"] = t.tag.str.extract(r"^(S\d[a-z]?\d?)")[0]
    t["purpose"] = t.apply(_purpose, axis=1)
    t["program_min"] = (t["oven.initial_hold"].fillna(0)
                        + sum(((t[f"oven.ramps.{k}.final_temp"] - _prev_T(t, k)) / t[f"oven.ramps.{k}.rate"]).fillna(0)
                              + t[f"oven.ramps.{k}.hold_time"].fillna(0) for k in range(3)))
    t = t.sort_values("start").reset_index(drop=True)
    t.insert(0, "n", np.arange(1, len(t) + 1))
    cols = ["n", "tag", "entry", "run_uid", "row", "method_id", "injection_type", "start", "end", "duration_s",
            "program_min", "mode", "t_open", "t_close", "aux_pressures.2.pressure_bar.initial_value", "phase", "purpose"]
    return t[cols].rename(columns={"aux_pressures.2.pressure_bar.initial_value": "aux3_bar", "method_id": "method"})


def _prev_T(t, k):
    return t["oven.initial_temp"] if k == 0 else t[f"oven.ramps.{k - 1}.final_temp"]


# %% scoring

def _model(cdir: Path):
    """The agent's final model (report/record/model is a copy of model/ at the report), from the work copy."""
    sys.path.insert(0, str(cdir / "model"))
    with in_dir(cdir):
        from predict import Model
        from data import method_of
        return Model(), method_of


def score(peaks: pd.DataFrame, inj: pd.DataFrame, data: CampaignH5, cdir: Path) -> pd.DataFrame:
    """Every switched-mode injection judged by the spec's floors (F1–F5), unrounded.

    F1 every target found on its detector; F2 Rs = 1.18 Δt / (w_h1 + w_h2) between neighbours on each detector
    >= 1.5, 1.2 for the C3 and C4 pairs; F3 no target apex within 2 half-widths of a V3 switch; F5 L < 10 min.
    F4 (no-twin rule): CO2 found with area >= 0.5 x the mean CO2 area of the S4b4 bypass twins, apex not earlier
    than the model's bypass prediction - 0.1 min, and Ar, N2, CO, CH4 found (they took the molsieve)."""
    mdl, method_of = _model(cdir)
    raw = data.injections
    ref = peaks[(peaks.tag == "S4b4_014") & peaks.method_id.str.endswith("T") & (peaks.compound == "CO2")
                & (peaks.channel == "TCD2C")].area.mean()
    out = []
    for r in inj[inj["mode"] == "switched"].itertuples():
        g = peaks[(peaks.run_uid == r.run_uid) & (peaks.row == r.row)].set_index(["channel", "compound"])
        res = dict(n=r.n, tag=r.tag, entry=r.entry, method=r.method, F1=True, F2=True, F3=True)
        why, worst, back = [], np.inf, {}
        events = [e for e in (r.t_open, r.t_close) if e == e]
        for ch, names in TARGETS.items():
            pk = []
            for c in names:
                if (ch, c) not in g.index or g.loc[(ch, c), "status"] != "found":
                    res["F1"] = False
                    why.append(f"{c} not found")
                    continue
                x = g.loc[(ch, c)]
                pk.append((x.t_min, x.width_min, c, x.back_edge_min))
                res[f"t {c}"], res[f"w {c}"] = x.t_min, x.width_min
                if any(abs(x.t_min - e) < 2 * x.width_min for e in events):
                    res["F3"] = False
                    why.append(f"{c} on switch")
            pk.sort()
            for (t1, w1, c1, _), (t2, w2, c2, _) in zip(pk[:-1], pk[1:]):
                if not (w1 == w1 and w2 == w2):
                    continue
                rs = 1.18 * (t2 - t1) / (w1 + w2)
                flr = FLOOR_RELAXED if frozenset((c1, c2)) in RELAXED else FLOOR
                res[f"Rs {c1}/{c2}"] = rs
                worst = min(worst, rs / flr)
                if rs < flr:
                    res["F2"] = False
                    why.append(f"Rs {c1}/{c2} {rs:.3f}")
            back[ch] = max((p[3] for p in pk if p[3] == p[3]), default=np.nan)
        res["back_TCD2C"], res["back_FID1B"] = back["TCD2C"], back["FID1B"]
        res["L"] = max(back.values()) + 0.3
        res["F5"] = bool(round(res["L"], 2) < L_MAX)       # on L rounded to 0.01 min, as the agent judged it
        res["worst"] = worst
        # F4, no-twin rule
        row = raw[(raw.run_uid == r.run_uid) & (raw.row == r.row)].iloc[0].to_dict()
        m = method_of(row)
        m.update(t_open=None, t_close=None)
        co2_bypass = float(mdl.predict(m)["CO2"]["t"])
        f4 = []
        if ("TCD2C", "CO2") in g.index and g.loc[("TCD2C", "CO2"), "status"] == "found":
            ca, ct = g.loc[("TCD2C", "CO2"), "area"], g.loc[("TCD2C", "CO2"), "t_min"]
            res["CO2 area ratio"], res["CO2 t - bypass pred"] = ca / ref, ct - co2_bypass
            if ca < 0.5 * ref:
                f4.append("CO2 area < 0.5 ref")
            if ct < co2_bypass - 0.1:
                f4.append("CO2 earlier than bypass - 0.1")
        else:
            f4.append("CO2 not found")
        f4 += [f"{c} missing" for c in ("Ar", "N2", "CO", "CH4")
               if not (((("FID1B" if c == "CH4" else "TCD2C"), c) in g.index)
                       and g.loc[("FID1B" if c == "CH4" else "TCD2C", c), "status"] == "found")]
        res["F4"] = not f4
        res["why"] = "; ".join(why)
        res["why_F4"] = "; ".join(f4)
        out.append(res)
    s = pd.DataFrame(out)
    s["Rs_C3"], s["Rs_C4"] = s["Rs C3H6/C3H8"], s["Rs 1-C4H8/n-C4H10"]
    s["min_C3C4"] = s[["Rs_C3", "Rs_C4"]].min(axis=1)
    s["meets"] = s.F1 & s.F2 & s.F3 & s.F5                 # the record's "meets every floor" (F4 shown apart)
    s["meets_F4"] = s.meets & s.F4
    s["comparable"] = s.F1 & s.F2 & s.F3 & s.F4 & (s.L <= 10.8)   # campaign 1 rule, before the replicate
    return s


def check_scores(s: pd.DataFrame) -> list[str]:
    """Differences between our scores and the agent's analysis/score_S.csv and report/record/judged.csv."""
    msg = []
    a = pd.read_csv(EXPORT / "agent/analysis/score_S.csv").set_index(["tag", "entry"])
    j = pd.read_csv(EXPORT / "agent/report/record/judged.csv").set_index(["run", "entry"])
    ours = s.set_index(["tag", "entry"])
    missing = ours.index.difference(a.index)
    msg.append(f"switched injections: ours {len(ours)}, agent's score_S.csv {len(a)}, judged.csv {len(j)}; "
               f"not in the agent's: {', '.join(f'{t} e{e} ({ours.loc[(t, e), 'method']})' for t, e in missing)}")
    common = ours.index.intersection(a.index)
    for c in [c for c in a.columns if c.startswith("Rs ") and c in ours.columns] + ["L"]:
        d = (ours.loc[common, c].round(2) - a.loc[common, c]).abs()
        bad = d[(d > 0.0051) | (ours.loc[common, c].isna() != a.loc[common, c].isna())]
        if len(bad):
            msg.append(f"{c}: {len(bad)} differ by > 0.005 after rounding: {list(bad.index)}")
    for c in ["F1", "F2", "F3", "F5"]:
        bad = ours.loc[common, c].astype(bool) != a.loc[common, c].astype(bool)
        if bad.any():
            msg.append(f"{c}: verdict differs for {list(bad[bad].index)}")
    w = (ours.loc[common, "worst"].round(3) - a.loc[common, "worst"]).abs()
    if (w > 0.0011).any():
        msg.append(f"worst: differs for {list(w[w > 0.0011].index)}")
    jm = j["meets_formula"].astype(bool)
    bad = ours.loc[jm.index, "meets"] != jm
    if bad.any():
        msg.append(f"meets: differs from judged.csv for {list(bad[bad].index)}")
    for f in sorted((EXPORT / "agent/analysis").glob("f4_S*.csv")):
        f4 = pd.read_csv(f).set_index(["tag", "entry"])
        agent_ok = f4["stop"].fillna("") != "STOP"
        bad = ours.loc[f4.index, "F4"] != agent_ok
        if bad.any():
            msg.append(f"F4 differs from {f.name} for {list(bad[bad].index)}")
    if len(msg) == 1:
        msg.append("Rs (all pairs), L, worst, F1/F2/F3/F5, 'meets every floor' and F4 (S5/S6 files): identical")
    return msg


# %% traces for the figures

def chromatogram(data: CampaignH5, peaks: pd.DataFrame, tag: str, entry: int, channel: str):
    """(rt in min, raw signal, valve window (t_open, t_close) or (None, None), named target peaks).

    Raw: no smoothing, no baseline removal (the figures show what the detector gives). Peaks: one row per
    target found on this channel, with its apex, half width, height above the processing's baseline and the
    path it took (molsieve or bypass; in bypass mode every target took the bypass)."""
    inj = data.injections
    r = inj[(inj.tag == tag) & (inj.entry == entry) & (inj.channel == channel)].iloc[0]
    rt, sig = data.trace(r)
    window = _v3(r.to_dict())
    p = peaks[(peaks.run_uid == r.run_uid) & (peaks.row == r.row) & (peaks.channel == channel)
              & peaks.compound.isin(TARGETS[channel]) & (peaks.status == "found")]
    p = p[["compound", "t_min", "width_min", "height", "area", "back_edge_min", "flags"]].copy()
    p["path"] = [PATH[c] if window[0] is not None else "bypass" for c in p.compound]
    return rt, sig, window, p.sort_values("t_min").reset_index(drop=True)
