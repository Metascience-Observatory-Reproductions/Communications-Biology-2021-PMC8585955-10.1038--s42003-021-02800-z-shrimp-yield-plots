"""Read the plotted dots of Figure 3b, 3e and 3f out of the article PDF and convert them to kg/ha.

Needs PyMuPDF (`pip install pymupdf`) and the article PDF saved as
sources/10.1038--s42003-021-02800-z.pdf (open access, not redistributed with this repository).
Writes the two CSV files that the other scripts read:

  axes.csv        the y-axis tick marks of each panel (PDF y coordinate, tick label, whether used)
  <name>.csv      one row per plotted dot: panel, group, colour, dot number (drawing order inside the
                  group), PDF x and y (pt) and the yield read off the y axis (kg/ha)

How it works. Every dot on page 5 is a small filled circle (four Bezier curves, about 0.75 pt wide);
its centre is the centre of its bounding box. Panel b is the area above y = 170 pt, panel e the area
below it and left of x = 380 pt, panel f the area right of x = 380 pt. Dots of a panel are split into
groups by horizontal gaps of more than 8 pt (the boxes of the box plot) and, inside a group, kept in
the order in which the PDF draws them. The y axis of each panel is calibrated from its tick marks (a
short horizontal line with a numeric label): value = c + k * y_pt by least squares. A tick whose
position is more than 0.01 pt away from the line through the others is left out (panel b's 12000 tick
is 0.065 pt off the spacing of the other four); the table printed by this script says which.

Run:  python extract_figure_points.py
"""

import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

import fitz  # PyMuPDF
import numpy as np

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1038--s42003-021-02800-z.pdf"
OUT = HERE / "Communications-Biology-2021-PMC8585955-10.1038--s42003-021-02800-z-shrimp-yield-plots.csv"
AXES = HERE / "axes.csv"
PAGE = 5

GROUPS = {  # panel -> group labels, left to right
    "b": ["A-2011", "B-2011", "A-2012", "B-2012"],
    "e": ["A-2011", "B-2011", "A-2012", "B1-2012", "B2-2012"],
    "f": [f"{w} fish-{y}" for y in range(2013, 2020) for w in ("with", "without")],
}
PANEL_TITLE = {"b": "Fig. 3b (Farm 1)", "e": "Fig. 3e (Farm 2)", "f": "Fig. 3f (Farm 1, 2013-2019)"}


def panel_of(x, y):
    return "b" if y < 170 else ("e" if x < 380 else "f")


def read_page(page):
    dots, ticks, order = [], [], 0
    for d in page.get_drawings(extended=True):
        if d.get("type") in ("clip", "group"):
            continue
        order += 1
        r, ops = d["rect"], [it[0] for it in d["items"]]
        if d.get("type") == "fs" and ops == ["c"] * 4 and 0.6 < r.width < 0.9 and abs(r.width - r.height) < 0.05:
            dots.append({"order": order, "x": (r.x0 + r.x1) / 2, "y": (r.y0 + r.y1) / 2,
                         "fill": tuple(round(float(v), 2) for v in d["fill"])})
        elif d.get("type") == "s" and ops == ["l"] and r.height == 0 and r.width < 4 and d.get("color") == (0.0, 0.0, 0.0):
            ticks.append((r.x0, r.y0))
    return dots, ticks


def calibrate(page, ticks, panel):
    """Tick marks of a panel with their labels -> (c, k, used, dropped) for value = c + k * y_pt."""
    words = [w for w in page.get_text("words") if re.fullmatch(r"\d+", w[4])]
    pts = []
    for x, y in ticks:
        if panel_of(x + 10, y) != panel:
            continue
        lab = [w for w in words if abs((w[1] + w[3]) / 2 - y) < 4 and x - 20 < w[2] <= x + 1]
        if lab:
            pts.append((y, float(lab[0][4])))
    pts.sort()
    used, dropped = list(pts), []
    while len(used) > 3:
        y = np.array([p[0] for p in used])
        v = np.array([p[1] for p in used])
        k, c = np.polyfit(y, v, 1)
        res = np.abs(c + k * y - v) / abs(k)               # residual in pt
        if res.max() <= 0.01:
            break
        i = int(res.argmax())
        dropped.append(used.pop(i))
    y = np.array([p[0] for p in used])
    v = np.array([p[1] for p in used])
    k, c = np.polyfit(y, v, 1)
    return c, k, used, dropped, pts


def main():
    if not PDF.exists():
        sys.exit(f"missing {PDF}: save the open-access article PDF there first")
    page = fitz.open(str(PDF))[PAGE - 1]
    dots, ticks = read_page(page)
    rows, axes_rows = [], []
    cal = {}
    for p in "bef":
        c, k, used, dropped, pts = calibrate(page, ticks, p)
        cal[p] = (c, k)
        res = max(abs(c + k * y - v) for y, v in used)
        print(f"{PANEL_TITLE[p]}: {len(pts)} ticks, {len(used)} used, value = {c:.4f} + {k:.6f} * y_pt, "
              f"largest tick residual {res:.4f} kg/ha" + (f"; left out: {[(round(y, 3), v) for y, v in dropped]}" if dropped else ""))
        for y, v in pts:
            axes_rows.append({"panel": p, "tick_y_pt": f"{y:.3f}", "tick_label": f"{v:g}",
                              "used": int((y, v) in used)})
    by_panel = defaultdict(list)
    for d in dots:
        by_panel[panel_of(d["x"], d["y"])].append(d)
    for p in "bef":
        ds = by_panel[p]
        xs = np.sort([d["x"] for d in ds])
        cuts = xs[np.where(np.diff(xs) > 8)[0]]
        clusters = defaultdict(list)
        for d in ds:
            clusters[int((d["x"] > cuts).sum())].append(d)
        assert len(clusters) == len(GROUPS[p]), (p, len(clusters))
        c, k = cal[p]
        for ci, grp in sorted(clusters.items()):
            grp.sort(key=lambda d: d["order"])
            colour = "red" if grp[0]["fill"][0] > 0.5 else "blue"
            for i, d in enumerate(grp, 1):
                rows.append({"panel": PANEL_TITLE[p], "group": GROUPS[p][ci], "colour": colour, "dot": i,
                             "draw_order": d["order"], "x_pt": f"{d['x']:.4f}", "y_pt": f"{d['y']:.4f}",
                             "value": f"{c + k * d['y']:.4f}"})
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with open(AXES, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(axes_rows[0]))
        w.writeheader()
        w.writerows(axes_rows)
    n = defaultdict(int)
    for r in rows:
        n[(r["panel"], r["group"])] += 1
    print(f"wrote {OUT.name}: {len(rows)} dots in {len(n)} groups; wrote {AXES.name}")
    for (p, g), m in n.items():
        print(f"  {p:28s} {g:18s} {m}")


if __name__ == "__main__":
    main()
