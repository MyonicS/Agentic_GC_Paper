"""Shared pieces of the paper figures: style, placement in mm, chromatograms, peak labels, structures.

Every figure is drawn at its final size in mm (8.3 cm one column, 17.1 cm two), text 7 pt
Liberation Sans (Arial metrics), and saved as SVG (editable) plus PDF.
"""
from __future__ import annotations

import io
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor

MM = 1 / 25.4  # inch per mm
FS = 7         # pt, every text in the figures
C_BASE, C_OPT = "C0", "C1"
INK, GREY, LIGHT = "#222222", "#777777", "#d9d9d9"
CHANNEL = "FID1A"

# the 16 compounds in elution order on the Rtx-WAX column = their peak numbers 1-16
NAMES = ["methanol", "tetrahydropyran", "2-propanol", "ethanol", "2-butanol", "1-propanol", "2-pentanol",
         "1-butanol", "2-hexanol", "1-pentanol", "1-hexanol", "tetrahydropyran-2-methanol", "1,2-pentanediol",
         "1,5-pentanediol", "1,6-hexanediol", "1,2,6-hexanetriol"]


def style():
    plt.rcParams.update({
        "font.family": "Liberation Sans", "font.size": FS,
        "mathtext.fontset": "custom", "mathtext.rm": "Liberation Sans",
        "mathtext.it": "Liberation Sans:italic", "mathtext.bf": "Liberation Sans:bold", "mathtext.cal": "Liberation Sans",
        "axes.labelsize": FS, "xtick.labelsize": FS, "ytick.labelsize": FS, "legend.fontsize": FS,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
        "axes.labelpad": 2, "axes.spines.top": False, "axes.spines.right": False,
        "legend.frameon": False, "lines.linewidth": 0.7,
        "svg.fonttype": "none", "svg.hashsalt": "agentic-gc", "pdf.fonttype": 42,
    })


def save(fig, stem: Path, pad_mm=0.4):
    """SVG for editing, and PDF. Both without dates, so re-runs give identical files.

    The empty strip below the lowest ink is cut off (pad_mm left), so the caption sits close to the figure.
    Width and top are kept: the figure stays at its final width, and Fig. 3's assembly aligns panel c to the
    top of the left column."""
    w, h = fig.get_size_inches()
    dpi = 400   # lowest ink from a raster render: the tight bbox counts the legend's invisible padding
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, facecolor="white")
    buf.seek(0)
    px = plt.imread(buf)[..., :3]
    rows = np.flatnonzero((px < 0.98).any(axis=(1, 2)))
    y0 = (px.shape[0] - 1 - rows.max()) / dpi if len(rows) else 0.0
    box = Bbox([[0, max(0.0, y0 - pad_mm * MM)], [w, h]])
    fig.savefig(stem.with_suffix(".svg"), dpi=600, bbox_inches=box,   # dpi: rasterized parts only
                metadata={"Date": None})
    fig.savefig(stem.with_suffix(".pdf"), dpi=600, bbox_inches=box,
                metadata={"CreationDate": None, "ModDate": None})


def axes_mm(fig, left, bottom, width, height):
    """Axes placed in mm from the figure's lower-left corner."""
    W, H = fig.get_size_inches() / MM
    return fig.add_axes([left / W, bottom / H, width / W, height / H])


def mm_scale(ax):
    """(data x per mm, data y per mm) of an axes, from its current limits and size."""
    (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
    w_mm, h_mm = ax.get_position().size * ax.figure.get_size_inches() / MM
    return (x1 - x0) / w_mm, (y1 - y0) / h_mm


# %% chromatograms

def chromatogram(data, tag, row, channel=CHANNEL):
    """(injection-table row, rt, baseline-removed signal, named peaks [(number label, t, height)]).

    Compounds assigned to the same peak (co-elution) share one label, e.g. "2–4"."""
    inj = data.injections
    r = inj[(inj.tag == tag) & (inj.row == row) & (inj.channel == channel)].iloc[0]
    rt, sig = data.trace(r)
    sig = sig - np.median(sig)
    a = data.assignments
    a = a[(a.run_uid == r.run_uid) & (a.row == row) & a.compound.isin(NAMES)]
    peaks = {}
    for _, q in a.iterrows():
        peaks.setdefault(round(q.t_min, 4), []).append(NAMES.index(q.compound) + 1)
    out = []
    for t, nums in peaks.items():
        k = np.abs(rt - t) < 0.02
        lab = str(nums[0]) if len(nums) == 1 else f"{min(nums)}–{max(nums)}"
        out.append((lab, t, float(sig[k].max())))
    return r, rt, sig, out


def system_peak(data, run_uid, row, compound="system_acetone"):
    a = data.assignments
    return a[(a.run_uid == run_uid) & (a.row == row) & (a.compound == compound)].t_min.iloc[0]


# %% peak labels with leader lines

def spread(x, widths, lo, hi, gap):
    """Label centres closest to x (sorted) with centre spacing >= (w_i + w_i+1)/2 + gap, within [lo, hi]:
    isotonic regression on the shifted positions, solved by pool-adjacent-violators."""
    x, w = np.asarray(x, float), np.asarray(widths, float)
    s = np.r_[0, (w[:-1] + w[1:]) / 2 + gap]
    c = np.cumsum(s)
    blocks = []  # [sum, count]
    for v in x - c:
        blocks.append([v, 1])
        while len(blocks) > 1 and blocks[-2][0] / blocks[-2][1] > blocks[-1][0] / blocks[-1][1]:
            a, b = blocks.pop(), blocks.pop()
            blocks.append([a[0] + b[0], a[1] + b[1]])
    y = np.concatenate([[b[0] / b[1]] * b[1] for b in blocks])
    y = np.clip(y, lo + w[0] / 2 - c[0], hi - w[-1] / 2 - c[-1])
    return y + c


def label_peaks(ax, peaks, y_text, fan_mm=3.0, gap_mm=0.7, color=INK):
    """peaks: list of (label, t, apex height). Labels sit in a row with their baseline at y_text (data
    units), as close to their peaks as their widths allow. Each leader drops 0.9 mm from its label, slants
    over fan_mm to above its peak, then runs down to it."""
    peaks = sorted(peaks, key=lambda p: p[1])
    x_per_mm, y_per_mm = mm_scale(ax)
    char_mm = 0.556 * FS * 25.4 / 72          # Arial digit advance
    widths = [(len(lab) * char_mm + 0.2) * x_per_mm for lab, *_ in peaks]
    xs = spread([p[1] for p in peaks], widths, *ax.get_xlim(), gap_mm * x_per_mm)
    knee, fan = y_text - 0.9 * y_per_mm, y_text - (0.9 + fan_mm) * y_per_mm
    for (lab, t, h), xl in zip(peaks, xs):
        ax.plot([xl, xl, t, t], [y_text - 0.35 * y_per_mm, knee, fan, h + 0.4 * y_per_mm],
                color=GREY, lw=0.35, solid_joinstyle="round", zorder=1)
        ax.text(xl, y_text, lab, ha="center", va="bottom", color=color)


def leader(ax, x0, y0, x1, y1):
    ax.plot([x0, x1], [y0, y1], color=GREY, lw=0.4, zorder=1)


# %% structures

def mol_coords(smiles, straight=False):
    """(mol, 2D coordinates in RDKit units, bond 1.5) with the longest chain exactly horizontal.

    RDKit's canonical orientation can leave a zigzag chain slightly tilted. The longest path through the
    molecule (carbon ends preferred, so 2-pentanol lies along its C5 chain) is rotated onto the x axis along
    its principal axis, which for a regular zigzag is the chain's direction. With straight=True it is rotated
    along the sum of its second-neighbour vectors instead, which keeps a zigzag with an even number of atoms
    (n-butane) level too: there the principal axis is tilted."""
    m = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(m, canonOrient=True)
    c = m.GetConformer()
    P = np.array([[c.GetAtomPosition(i).x, c.GetAtomPosition(i).y] for i in range(m.GetNumAtoms())])
    if m.GetNumAtoms() > 2:
        dm, carbon = Chem.GetDistanceMatrix(m), [a.GetSymbol() == "C" for a in m.GetAtoms()]
        n = m.GetNumAtoms()
        _, i, j = max((dm[i, j] + 0.1 * (carbon[i] and carbon[j]), i, j) for i in range(n) for j in range(i + 1, n))
        Q = P[list(Chem.GetShortestPath(m, int(i), int(j)))]
        if straight and len(Q) >= 3:
            d = (Q[2:] - Q[:-2]).sum(0)
            d = d / np.linalg.norm(d)
        else:
            d = np.linalg.svd(Q - Q.mean(0))[2][0]
        d = d if d[0] >= 0 else -d
        rot = np.array([[d[0], d[1]], [-d[1], d[0]]])    # rotates d onto +x
        P = (P - Q.mean(0)) @ rot.T
    return m, P


DOUBLE_GAP = 0.5   # mm between the two lines of a double bond, at a 2.4 mm bond


def draw_mol(ax, smiles, x, y, bond_mm=2.4, color=INK, straight=False):
    """Skeletal formula with its bounding box's bottom centre at (x, y), data units. Returns the box
    (x0, x1, y0, y1) in data units. Bonds are lines (double bonds: a second, shorter line inside the chain's
    angle), O(H) is text in the figure font. Only C and terminal O(H) are handled, which is all these figures
    need."""
    m, P = mol_coords(smiles, straight)
    P = P * bond_mm / 1.5                            # RDKit bond length 1.5 -> mm
    mx, my = mm_scale(ax)
    hetero = [a.GetSymbol() != "C" for a in m.GetAtoms()]
    o_half = 0.778 * FS * 25.4 / 72 / 2              # half the width of an "O", mm
    lo = P.min(0) - [o_half + 0.3, 1.1]              # box around the atoms and their labels, mm
    hi = P.max(0) + [o_half + 0.3, 1.1]
    shift = np.array([-(lo[0] + hi[0]) / 2, -lo[1]])

    def D(p):  # mm in the structure -> data
        return x + (p[0] + shift[0]) * mx, y + (p[1] + shift[1]) * my

    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        p, q = P[i].copy(), P[j].copy()
        u = (q - p) / np.linalg.norm(q - p)
        if hetero[i]:
            p += u * 1.05
        if hetero[j]:
            q -= u * 1.05
        lines = [(p, q)]
        if b.GetBondType() == Chem.BondType.DOUBLE:   # second line inside the chain's angle, shortened
            nrm = np.array([-u[1], u[0]])
            other = [P[k.GetIdx()] for at in (i, j) for k in m.GetAtomWithIdx(at).GetNeighbors()
                     if k.GetIdx() not in (i, j)]
            if other:
                side = 1.0 if np.dot(np.mean(other, 0) - (p + q) / 2, nrm) >= 0 else -1.0
                off = side * DOUBLE_GAP * bond_mm / 2.4
                lines.append((p + nrm * off + u * 0.12 * bond_mm, q + nrm * off - u * 0.12 * bond_mm))
            else:                                    # ethylene: two lines about the bond axis
                off = nrm * DOUBLE_GAP * bond_mm / 2.4 / 2
                lines = [(p + off, q + off), (p - off, q - off)]
        for p, q in lines:
            (xa, ya), (xb, yb) = D(p), D(q)
            ax.plot([xa, xb], [ya, yb], color=color, lw=0.6, solid_capstyle="round", zorder=4)
    for a in m.GetAtoms():
        i = a.GetIdx()
        if not hetero[i]:
            continue
        nb = P[a.GetNeighbors()[0].GetIdx()] - P[i]
        h = "H" * a.GetTotalNumHs()
        if nb[0] > 0.3 * bond_mm:                    # bond goes right: write HO, O on the atom
            xt, yt = D(P[i] + [o_half, 0])
            ax.text(xt, yt, h + a.GetSymbol(), ha="right", va="center_baseline", color=color, zorder=4)
        else:
            xt, yt = D(P[i] - [o_half, 0])
            ax.text(xt, yt, a.GetSymbol() + h, ha="left", va="center_baseline", color=color, zorder=4)
    (bx0, by0), (bx1, by1) = D(lo), D(hi)
    return bx0, bx1, by0, by1
