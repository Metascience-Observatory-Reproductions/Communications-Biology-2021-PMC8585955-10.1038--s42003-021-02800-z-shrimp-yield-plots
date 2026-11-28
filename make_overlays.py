"""Overlay the generated values on Figure 3 (panels b, e and f) of the article PDF.

Left: the figure as published. Right: the same figure with
  - every dot that replay.py reproduces circled in red,
  - the generated value (mean + sd * scale(z) of set.seed(123); rnorm) drawn as a cross at the dot's own
    x position and the y position of the generated value,
  - every other dot of the figure circled in grey (the four listed exceptions, the two Farm 2 groups
    A-2011 and A-2012, and all of panel f),
  - each reproduced group labelled with its draws and constants.

Writes overlays/figure_3_overlay.png. Needs PyMuPDF, NumPy and matplotlib. Run replay.py and
extract_figure_points.py first: they write compare.csv, the dots CSV and axes.csv.
"""
import csv
from pathlib import Path

import fitz
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

from replay import DATA, RECIPE  # noqa: E402  (recipe constants, used for the labels only)

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1038--s42003-021-02800-z.pdf"
OUT = HERE / "overlays"
ZOOM = 6          # render scale (pixels per pt)
PAGE = 5
CLIP = fitz.Rect(195, 50, 548, 322)   # panels b, e and f with axes, labels and titles


def main():
    OUT.mkdir(exist_ok=True)
    key = lambda r: (r["panel"], r["group"], int(r["dot"]))
    gen = {key(r): r for r in csv.DictReader(open(HERE / "compare.csv"))}
    # calibration of each panel from the tick marks used by extract_figure_points.py: value = c + k * y_pt
    cal = {}
    for p in "bef":
        t = [(float(a["tick_y_pt"]), float(a["tick_label"])) for a in csv.DictReader(open(HERE / "axes.csv"))
             if a["panel"] == p and a["used"] == "1"]
        k, c = np.polyfit([y for y, _ in t], [v for _, v in t], 1)
        cal[p] = (c, k)
    dots = []
    for r in csv.DictReader(open(DATA)):
        p = r["panel"].split()[1][-1]               # "Fig. 3b (Farm 1)" -> "b"
        g = gen.get(key(r))
        d = {"panel": r["panel"], "group": r["group"], "dot": int(r["dot"]), "x": float(r["x_pt"]),
             "y": float(r["y_pt"]), "rep": g is not None}
        if g:
            c, k = cal[p]
            d["y_gen"] = (float(g["generated"]) - c) / k
            d["diff"] = float(g["diff"])
        dots.append(d)

    doc = fitz.open(PDF)
    page = doc[PAGE - 1]
    pix = page.get_pixmap(matrix=fitz.Matrix(ZOOM, ZOOM), clip=CLIP)
    img = np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]
    ext = [CLIP.x0, CLIP.x1, CLIP.y1, CLIP.y0]

    rep = [d for d in dots if d["rep"]]
    other = [d for d in dots if not d["rep"]]
    fig, axes = plt.subplots(1, 2, figsize=(24, 24 * CLIP.height / CLIP.width / 2 + 1.1), dpi=100)
    for ax in axes:
        ax.imshow(img, extent=ext, interpolation="lanczos")
        ax.set_xlim(CLIP.x0, CLIP.x1)
        ax.set_ylim(CLIP.y1, CLIP.y0)
        ax.axis("off")
    axes[0].set_title("Figure 3 (panels b, e, f) as published", fontsize=13)
    axes[1].set_title(f"Figure 3: {len(rep)} of {len(dots)} dots reproduced by R set.seed(123); rnorm()", fontsize=13)

    ax = axes[1]
    ax.scatter([d["x"] for d in other], [d["y"] for d in other], s=34, facecolors="none", edgecolors="0.45", linewidths=0.6)
    ax.scatter([d["x"] for d in rep], [d["y"] for d in rep], s=44, facecolors="none", edgecolors="#d62728", linewidths=0.8)
    ax.scatter([d["x"] for d in rep], [d["y_gen"] for d in rep], s=18, marker="+", color="black", linewidths=0.7)
    for (panel, grp), (first, n, mean, sd) in RECIPE.items():
        col = [d for d in rep if (d["panel"], d["group"]) == (panel, grp)]
        ax.annotate(f"draws {first}-{first + n - 1}\n{mean} + {sd} z", (np.mean([d["x"] for d in col]), min(d["y"] for d in col) - 3),
                    ha="center", va="bottom", fontsize=6.5, color="#d62728",
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#d62728", lw=0.4, alpha=0.9))
    handles = [
        Line2D([], [], ls="", marker="o", mfc="none", mec="#d62728", label="published dot, reproduced"),
        Line2D([], [], ls="", marker="+", color="black", label="generated value (mean + sd z)"),
        Line2D([], [], ls="", marker="o", mfc="none", mec="0.45", label="published dot, not reproduced"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=11, frameon=False)
    fig.text(0.5, 0.045, f"largest |published - generated| among the reproduced dots: {max(abs(d['diff']) for d in rep):.2f} kg/ha",
             ha="center", fontsize=10, color="0.3")
    fig.subplots_adjust(left=0.005, right=0.995, top=0.94, bottom=0.1, wspace=0.02)
    fig.savefig(OUT / "figure_3_overlay.png")
    plt.close(fig)
    print("wrote", sorted(p.name for p in OUT.glob("*.png")))


if __name__ == "__main__":
    main()
