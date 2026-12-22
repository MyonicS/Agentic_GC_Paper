"""Render an .excalidraw file to SVG markup, for assembling figures without exporting from Excalidraw.

Covers what the paper's diagrams use, drawn with roughness 0: rectangles (sharp or rounded), ellipses, lines,
arrows (triangle heads), text in Liberation Sans (fontFamily 9) and images embedded in the file (the icons).
Geometry follows Excalidraw's own export: the adaptive corner radius, the text baseline from the font's
metrics, the arrowhead size and angle. A text element with `customData: {"bold": true}` is set bold (panel
letters; Excalidraw itself shows it regular). Anything else (free drawing, other fonts, rough strokes, cropped
images) raises, so a figure never silently loses a part.
"""
from __future__ import annotations

import base64
import json
import math
import re
from html import escape
from pathlib import Path

FONTS = {9: ("Liberation Sans", 1854, -434, 2048)}     # family, ascender, descender, units per em


def _paint(c):
    return "none" if c in (None, "transparent") else c


def _rotate(e, inner):
    if not e.get("angle"):
        return inner
    cx, cy = e["x"] + e["width"] / 2, e["y"] + e["height"] / 2
    return f'<g transform="rotate({math.degrees(e["angle"]):.4f} {cx:.3f} {cy:.3f})">{inner}</g>'


def _stroke(e):
    style = (f'stroke:{_paint(e["strokeColor"])};stroke-width:{e["strokeWidth"]};'
             'stroke-linecap:round;stroke-linejoin:round')
    if e.get("strokeStyle") == "dashed":
        style += f';stroke-dasharray:{8 + e["strokeWidth"]} {8 + e["strokeWidth"]}'
    elif e.get("strokeStyle") == "dotted":
        style += f';stroke-dasharray:1.5 {6 + e["strokeWidth"]}'
    return style


def _image(e, url, op):
    """An SVG icon goes in as a nested <svg>, so it stays vector (rsvg-convert rasterises an <image> of an
    SVG in the PDF at screen resolution); any other image as an <image>."""
    box = f'x="{e["x"]:.3f}" y="{e["y"]:.3f}" width="{e["width"]:.3f}" height="{e["height"]:.3f}"'
    if not url.startswith("data:image/svg+xml;base64,"):
        return f'<image {box} preserveAspectRatio="none" xlink:href="{url}"{op}/>'
    svg = base64.b64decode(url.split(",", 1)[1]).decode()
    svg = re.sub(r"<\?xml[^>]*\?>\s*", "", svg)
    head = re.match(r"\s*<svg([^>]*)>", svg)
    attrs = re.sub(r'\s(width|height|x|y)="[^"]*"', "", head.group(1))
    if "viewBox" not in attrs:
        raise ValueError(f"{e['id']}: SVG image without a viewBox")
    return f'<svg {box}{attrs} preserveAspectRatio="none"{op}>' + svg[head.end():]


def _element(e, files=None):
    t = e["type"]
    if e.get("roughness", 0) != 0:
        raise ValueError(f"{e['id']}: roughness {e['roughness']} (only 0 is rendered)")
    op = f' opacity="{e["opacity"] / 100}"' if e.get("opacity", 100) != 100 else ""
    if t == "rectangle":
        r = 0
        if e.get("roundness"):
            fixed = (e["roundness"].get("value") or 32)
            side = min(e["width"], e["height"])
            r = side * 0.25 if side <= fixed / 0.25 else fixed
        s = (f'<rect x="{e["x"]:.3f}" y="{e["y"]:.3f}" width="{e["width"]:.3f}" height="{e["height"]:.3f}" '
             f'rx="{r:.3f}" style="fill:{_paint(e["backgroundColor"])};{_stroke(e)}"{op}/>')
    elif t == "ellipse":
        s = (f'<ellipse cx="{e["x"] + e["width"] / 2:.3f}" cy="{e["y"] + e["height"] / 2:.3f}" '
             f'rx="{e["width"] / 2:.3f}" ry="{e["height"] / 2:.3f}" '
             f'style="fill:{_paint(e["backgroundColor"])};{_stroke(e)}"{op}/>')
    elif t in ("line", "arrow"):
        if e.get("elbowed"):
            raise ValueError(f"{e['id']}: elbow arrows are not rendered")
        pts = [(e["x"] + px, e["y"] + py) for px, py in e["points"]]
        d = "M " + " L ".join(f"{x:.3f} {y:.3f}" for x, y in pts)
        s = f'<path d="{d}" style="fill:none;{_stroke(e)}"{op}/>'
        for end, head in ((0, e.get("startArrowhead")), (-1, e.get("endArrowhead"))):
            if not head:
                continue
            if head != "triangle":
                raise ValueError(f"{e['id']}: arrowhead {head!r} (only 'triangle' is rendered)")
            (x1, y1), (x0, y0) = (pts[0], pts[1]) if end == 0 else (pts[-1], pts[-2])
            seg = math.hypot(x1 - x0, y1 - y0)
            size = min(15, seg * 0.5)                      # Excalidraw: 15 px, at most half the last segment
            a = math.atan2(y1 - y0, x1 - x0)
            tri = [(x1, y1)] + [(x1 - size * math.cos(a + k * math.radians(25)),
                                 y1 - size * math.sin(a + k * math.radians(25))) for k in (1, -1)]
            s += (f'<path d="M {" L ".join(f"{x:.3f} {y:.3f}" for x, y in tri)} Z" '
                  f'style="fill:{_paint(e["strokeColor"])};{_stroke(e)}"{op}/>')
    elif t == "text":
        if e["fontFamily"] not in FONTS:
            raise ValueError(f"{e['id']}: fontFamily {e['fontFamily']} (only Liberation Sans, 9)")
        fam, asc, desc, upm = FONTS[e["fontFamily"]]
        fs, lh = e["fontSize"], e["fontSize"] * e["lineHeight"]
        base = (lh - (asc - desc) / upm * fs) / 2 + asc / upm * fs   # Excalidraw's vertical offset
        x = {"left": e["x"], "center": e["x"] + e["width"] / 2, "right": e["x"] + e["width"]}[e["textAlign"]]
        anchor = {"left": "start", "center": "middle", "right": "end"}[e["textAlign"]]
        lines = "".join(f'<tspan x="{x:.3f}" y="{e["y"] + i * lh + base:.3f}">{escape(line)}</tspan>'
                        for i, line in enumerate(e["text"].split("\n")))
        bold = "font-weight:bold;" if (e.get("customData") or {}).get("bold") else ""
        s = (f'<text style="{bold}font-family:\'{fam}\';font-size:{fs}px;fill:{_paint(e["strokeColor"])};'
             f'text-anchor:{anchor};white-space:pre"{op}>{lines}</text>')
    elif t == "image":
        f = (files or {}).get(e.get("fileId"))
        if f is None or e.get("crop") or list(e.get("scale", [1, 1])) != [1, 1]:
            raise ValueError(f"{e['id']}: image missing from the file, cropped or flipped")
        s = _image(e, f["dataURL"], op)
    else:
        raise ValueError(f"{e['id']}: element type {t!r} is not rendered")
    return _rotate(e, s)


def render(path: Path):
    """(SVG markup of the drawing, (x, y, width, height) of its frame). The frame is the largest locked
    rectangle with neither stroke nor fill, if the drawing has one (it fixes the panel's size); otherwise the
    elements' bounding box."""
    doc = json.loads(Path(path).read_text())
    els = [e for e in doc["elements"] if not e.get("isDeleted")]
    frames = [e for e in els if e["type"] == "rectangle" and e.get("locked")
              and _paint(e["strokeColor"]) == "none" and _paint(e["backgroundColor"]) == "none"]
    if frames:
        f = max(frames, key=lambda e: e["width"] * e["height"])
        box = (f["x"], f["y"], f["width"], f["height"])
    else:
        x0 = min(e["x"] for e in els)
        y0 = min(e["y"] for e in els)
        box = (x0, y0, max(e["x"] + e["width"] for e in els) - x0, max(e["y"] + e["height"] for e in els) - y0)
    return "\n".join(_element(e, doc.get("files")) for e in els if e not in frames), box
