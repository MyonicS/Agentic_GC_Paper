"""Finish and show the figures: PDF from SVG, a PNG preview in the notebook, and simple stacking of images.

Uses rsvg-convert (Debian/Ubuntu: `apt install librsvg2-bin`, macOS: `brew install librsvg`). Without it the SVG
files are still written and shown, but no PDF is made.
"""
import base64
import re
import shutil
import struct
import subprocess

import matplotlib.pyplot as plt
from IPython.display import SVG, Image, display

from utils.paths import FIG

PT = 72 / 25.4          # pt per mm
RSVG = shutil.which("rsvg-convert")


def to_pdf(name):
    if RSVG:
        subprocess.run([RSVG, "-f", "pdf", "-o", str(FIG / f"{name}.pdf"), str(FIG / f"{name}.svg")], check=True)
    else:
        print("rsvg-convert not found: no PDF written")


def show(name, dpi=200):
    """Show figures/<name>.svg in the notebook."""
    plt.close("all")
    svg = FIG / f"{name}.svg"
    if RSVG:
        png = subprocess.run([RSVG, "-d", str(dpi), "-p", str(dpi), "-b", "white", str(svg)], check=True,
                             capture_output=True).stdout
        width_px = struct.unpack(">I", png[16:20])[0]
        display(Image(png, width=round(width_px * 130 / dpi)))      # on screen at 130 dpi, sharp on dense displays
    else:
        display(SVG(filename=str(svg)))


def stack(name, panels, width_mm=159, letter_mm=5, gap_mm=2):
    """figures/<name>.svg: images below each other, each with its letter. panels: (letter, file, width in mm)."""
    y, parts = 0.0, []
    for i, (letter, path, w) in enumerate(panels):
        raw = path.read_bytes()
        if path.suffix == ".svg":
            s = re.sub(r"<\?xml[^>]*\?>|<!DOCTYPE[^>]*>", "", raw.decode())
            vb = [float(v) for v in re.search(r'viewBox="([^"]+)"', s).group(1).split()]
            h = w * vb[3] / vb[2]
            head = re.search(r"<svg([^>]*)>", s)
            attrs = re.sub(r'\s(width|height|x|y)="[^"]*"', "", head.group(1))
            body = f'<svg x="{letter_mm * PT:.3f}" y="{y * PT:.3f}" width="{w * PT:.3f}" height="{h * PT:.3f}"{attrs}>' \
                   + s[head.end():]
        else:
            pw, ph = struct.unpack(">II", raw[16:24])               # size from the PNG header
            h = w * ph / pw
            body = (f'<image x="{letter_mm * PT:.3f}" y="{y * PT:.3f}" width="{w * PT:.3f}" height="{h * PT:.3f}" '
                    f'xlink:href="data:image/png;base64,{base64.b64encode(raw).decode()}"/>')
        parts.append(f'<text x="0" y="{y * PT + 9:.3f}" style="font-family:\'Liberation Sans\';font-size:9pt;'
                     f'font-weight:bold">{letter}</text>{body}')
        y += h + (gap_mm if i < len(panels) - 1 else 0)
    W, H = width_mm * PT, y * PT
    (FIG / f"{name}.svg").write_text(
        f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="{W:.3f}pt" '
        f'height="{H:.3f}pt" viewBox="0 0 {W:.3f} {H:.3f}"><rect width="{W:.3f}" height="{H:.3f}" fill="#fff"/>'
        + "\n".join(parts) + "</svg>\n", encoding="utf-8")
    to_pdf(name)
