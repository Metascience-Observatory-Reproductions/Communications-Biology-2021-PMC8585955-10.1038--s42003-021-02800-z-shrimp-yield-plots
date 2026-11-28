"""Consistency checks on the plotted yields; they need no generator beyond replay.py's R port.

Run:  python checks.py        (needs numpy; reads the CSV files written by extract_figure_points.py
                               and replay.py; item 2 also uses sources/42003_2021_2800_MOESM4_ESM.xlsx
                               and openpyxl when they are present)
"""

import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from replay import DATA, EXCEPTIONS, FIG_B, FIG_E, HERE, RECIPE, SEED, TOL, r_set_seed, rnorm_std, scale

rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
groups = defaultdict(list)                      # (panel, group) -> dots in drawing order
for r in rows:
    groups[(r["panel"], r["group"])].append(r)
val = {k: np.array([float(r["value"]) for r in v]) for k, v in groups.items()}

N_STREAM = 40000
rs = r_set_seed(SEED)
z = rnorm_std(rs, N_STREAM)                     # rnorm(40000) after set.seed(123)

# Supplementary Tables 19 and 20 (Supplementary Information, pages 36-37): total ponds, yield mean +/- SD (kg/ha)
TABLE = {
    (FIG_B, "A-2011"): (18, 7332, 2059), (FIG_B, "B-2011"): (28, 1844, 1034),
    (FIG_B, "A-2012"): (18, 1953, 1188), (FIG_B, "B-2012"): (28, 8587, 1655),
    (FIG_E, "A-2011"): (38, 8730, 1187), (FIG_E, "B-2011"): (57, 1450, 820),
    (FIG_E, "A-2012"): (38, 9628, 1471), (FIG_E, "B1-2012"): (25, 6375, 1000),
    (FIG_E, "B2-2012"): (32, 1900, 1500),
}

print("1. What was read from the PDF")
panels = defaultdict(int)
for r in rows:
    panels[r["panel"]] += 1
print("   dots per panel of page 5: " + ", ".join(f"{k}: {v}" for k, v in panels.items()))
axes = list(csv.DictReader(open(HERE / "axes.csv", encoding="utf-8")))
for p in ("b", "e", "f"):
    tk = [(float(a["tick_y_pt"]), float(a["tick_label"]), int(a["used"])) for a in axes if a["panel"] == p]
    used = [t for t in tk if t[2]]
    y, v = np.array([t[0] for t in used]), np.array([t[1] for t in used])
    k, c = np.polyfit(y, v, 1)
    msg = f"   panel {p}: {len(tk)} ticks, {len(used)} used, largest residual {np.abs(c + k * y - v).max():.4f} kg/ha, {abs(k):.1f} kg/ha per pt"
    for t in tk:
        if not t[2]:
            msg += f"; tick {t[1]:g} left out (its position is {abs(c + k * t[0] - t[1]) / abs(k):.3f} pt off the line of the others)"
    print(msg)

print("\n2. Figure 3f is plotted from the supplementary spreadsheet (reading accuracy of the dots)")
xlsx = HERE / "sources" / "42003_2021_2800_MOESM4_ESM.xlsx"
try:
    import openpyxl
    wb = openpyxl.load_workbook(xlsx, data_only=True)
except Exception as exc:                          # noqa: BLE001
    wb = None
    print(f"   skipped: {xlsx.name} or openpyxl not available ({type(exc).__name__})")
if wb is not None:
    sheet = {}
    for ws in wb:
        sec = yc = None
        for r in ws.iter_rows(values_only=True):
            if isinstance(r[0], str) and r[0].startswith("Shrimps production"):
                sec = "without" if "without fish" in r[0] else "with"
            elif r[0] == "Pond":
                yc = [i for i, x in enumerate(r) if isinstance(x, str) and "Yield" in x][0]
            elif sec and isinstance(r[0], (int, float)) and r[yc] is not None:
                sheet.setdefault((ws.title, sec), []).append(float(r[yc]))
    worst, ok, n = 0.0, 0, 0
    for (panel, g), v in val.items():
        if not panel.startswith("Fig. 3f"):
            continue
        w, yr = g.split(" fish-")
        x = np.sort(sheet[(yr, w)])
        if len(x) != len(v):
            print(f"   {g}: {len(v)} dots but {len(x)} spreadsheet rows")
            continue
        d = np.abs(np.sort(v) - x)
        worst, ok, n = max(worst, d.max()), ok + int((d <= 0.5).sum()), n + len(v)
    print(f"   the 14 groups of Figure 3f have the same number of dots as spreadsheet ponds (213); sorted dot values vs sorted "
          f"integer yields: {ok} of {n} within 0.5 kg/ha, largest difference {worst:.2f} kg/ha")
    print("   no spreadsheet or table gives per-pond yields for Figures 3b and 3e (Supplementary Tables 19 and 20 give mean +/- SD only)")
    for p in (FIG_B, FIG_E):
        allv = np.concatenate([v for (pp, g), v in val.items() if pp == p])
        near = np.abs(allv - np.round(allv)) <= 0.1
        print(f"   share of {p} dots within 0.1 kg/ha of a whole number: {near.mean():.2f}")
    allf = np.concatenate([v for (pp, g), v in val.items() if pp.startswith("Fig. 3f")])
    print(f"   share of Fig. 3f dots (whole-number yields) within 0.1 kg/ha of a whole number: "
          f"{(np.abs(allf - np.round(allf)) <= 0.1).mean():.2f}")

print("\n3. Least-squares fit of each reproduced group to its standardised draws (not constrained to whole numbers)")
for (panel, g), (first, n, mean, sd) in RECIPE.items():
    zs = scale(z[first:first + n])
    keep = np.array([(panel, g, i + 1) not in EXCEPTIONS for i in range(n)])
    A = np.c_[np.ones(n), zs]
    (M, S), *_ = np.linalg.lstsq(A[keep], val[(panel, g)][keep], rcond=None)
    res = np.abs(val[(panel, g)] - (mean + sd * zs))[keep].max()
    b_raw, a_raw = np.polyfit(z[first:first + n][keep], val[(panel, g)][keep], 1)
    print(f"   {panel}, {g}: {M:.2f} + {S:.2f} * scale(z) over {keep.sum()} dots; recipe {mean} + {sd}; "
          f"largest difference to the recipe {res:.2f} kg/ha; without the rescaling: {a_raw:.2f} + {b_raw:.2f} * z")

print("\n4. Plotted group mean and SD (all dots) against Supplementary Tables 19 and 20")
for (panel, g), (n_t, m_t, s_t) in TABLE.items():
    v = val[(panel, g)]
    note = ""
    if (panel, g) in RECIPE:
        note = f"   [recipe {RECIPE[(panel, g)][2]} / {RECIPE[(panel, g)][3]}]"
    print(f"   {panel}, {g}: {len(v)} dots (table: {n_t} ponds), mean {v.mean():.1f}, SD {v.std(ddof=1):.1f}; "
          f"table {m_t:,} +/- {s_t:,}{note}")
a = val[(FIG_B, "A-2011")]
top17 = np.sort(a)[1:]
print(f"   Farm 1, A-2011 without its lowest dot ({np.sort(a)[0]:.0f}): {len(top17)} dots, mean {top17.mean():.1f}, SD {top17.std(ddof=1):.1f} "
      "(the text attributes 7,332 +/- 2,059 to 17 ponds without outbreak)")
for (panel, g), (first, n, mean, sd) in RECIPE.items():
    if panel == FIG_B and g in ("B-2011", "A-2012"):
        gen = mean + sd * scale(z[first:first + n])
        print(f"   {g}: generated (unedited) SD {gen.std(ddof=1):.1f}; table prints {TABLE[(panel, g)][2]}")

print("\n5. Controls: start positions and thresholds")
for (panel, g), (first, n, mean, sd) in RECIPE.items():
    v = val[(panel, g)]
    keep = np.array([(panel, g, i + 1) not in EXCEPTIONS for i in range(n)])
    w = sliding_window_view(z, n)
    ws = (w - w.mean(1, keepdims=True)) / w.std(axis=1, ddof=1, keepdims=True)
    gen = mean + sd * ws                                 # recipe constants at every start position
    hits = (np.abs(gen - v) <= TOL)[:, keep].sum(1)
    here = int(hits[first])
    hits[first] = 0
    vz = (v[keep] - v[keep].mean()) / v[keep].std()
    wk = w[:, keep]
    r = ((wk - wk.mean(1, keepdims=True)) / wk.std(1, keepdims=True) * vz).mean(1)
    r2 = r.copy(); r2[first] = 0
    print(f"   {panel}, {g}: {here} of {keep.sum()} dots within {TOL} kg/ha at draw {first}; the most at any of the other "
          f"{len(hits) - 1} start positions 0-{len(hits) - 1} is {int(hits.max())}; correlation with the draws there "
          f"{abs(r[first]):.4f}, best elsewhere {np.abs(r2).max():.3f}")

print("\n6. Groups that are not reproduced: best correlation with n consecutive draws of the same stream")
unmatched = [(FIG_B, "A-2012"), (FIG_E, "A-2011"), (FIG_E, "A-2012")] + [k for k in val if k[0].startswith("Fig. 3f")]
short = 0
for key in unmatched:
    if key == (FIG_B, "A-2012"):
        continue
    v = val[key]
    n = len(v)
    if n < 18:                                   # short groups reach high correlations by chance
        short += 1
        continue
    vz = (v - v.mean()) / v.std()
    w = sliding_window_view(z, n)
    r = ((w - w.mean(1, keepdims=True)) / w.std(1, keepdims=True) * vz).mean(1)
    i = int(np.argmax(np.abs(r)))
    print(f"   {key[0]}, {key[1]} ({n} dots): best |r| = {abs(r[i]):.3f} at start {i} of 0-{len(r) - 1} (reproduced groups: 1.000)")

print(f"   {short} groups of Figure 3f with fewer than 18 dots are not tested (a short group reaches r > 0.95 by chance)")

print("\n7. Where the groups sit in the stream (0-based draws)")
last = None
for (panel, g), (first, n, mean, sd) in sorted(RECIPE.items(), key=lambda kv: kv[1][0]):
    gap = "" if last is None else f"  gap before: {first - last} draws"
    print(f"   draws {first}-{first + n - 1}: {panel}, {g}{gap}")
    last = first + n
print(f"   draws 0-1 precede the first block; the generated groups use {sum(v[1] for v in RECIPE.values())} of the first "
      f"{last} draws")

print("\n8. The four listed exceptions")
for (panel, g, dot), note in EXCEPTIONS.items():
    first, n, mean, sd = RECIPE[(panel, g)]
    gen = mean + sd * scale(z[first:first + n])[dot - 1]
    pub = val[(panel, g)][dot - 1]
    print(f"   {panel}, {g}, dot {dot} (draw {first + dot - 1}): published {pub:.1f}, generated {gen:.1f}, difference {pub - gen:+.1f}")
for g in ("A-2012",):
    first, n, mean, sd = RECIPE[(FIG_B, g)]
    gen = mean + sd * scale(z[first:first + n])
    v = val[(FIG_B, g)]
    print(f"   {g} (Farm 1): mean of generated {gen.mean():.2f}, of plotted {v.mean():.2f} (the two shifts cancel); "
          f"SD generated {gen.std(ddof=1):.1f}, plotted {v.std(ddof=1):.1f}")

kit = HERE / "rngdetect_replay_kit" / "published_values.csv"
if kit.exists():
    print("\n9. The screen's replay kit lists dot coordinates; are they among the extracted ones?")
    allx = np.array([float(r["y_pt"]) for r in rows])
    kv = [float(r["published"]) for r in csv.DictReader(open(kit, encoding="utf-8"))]
    near = sum(float(np.abs(allx - v).min()) <= 0.0006 for v in kv)
    print(f"   {near} of {len(kv)} kit coordinates equal a y coordinate extracted from page 5 to within 0.0006 pt")
