"""Regenerate plotted yields of Figures 3b and 3e from R's set.seed(123); rnorm().

Paper: "A convenient polyculture system that controls a shrimp viral disease with a high transmission
rate", Communications Biology 4, 1276 (2021). https://doi.org/10.1038/s42003-021-02800-z

The values are the heights of the dots in Figure 3b (Farm 1) and Figure 3e (Farm 2): one dot per pond,
total yield of shrimp production in kg/ha. They were read from the vector graphics of the article PDF by
extract_figure_points.py and written to the CSV next to this script. This script regenerates them with
NumPy only:

    set.seed(123)
    z <- rnorm(2774)                       # standard normals, in stream order
    x <- z[(first + 1):(first + n)]        # n consecutive draws of one group
    yield <- mean + sd * (x - mean(x)) / sd(x)       # R's scale(): sample mean 0, sample SD 1

for seven groups of ponds (see RECIPE: first draw, number of ponds, mean, SD), and compares every dot
with the generated value. A dot position in a PDF has no printed digits: the dots are located to about
0.005 pt (0.7 kg/ha in these panels; the same reading of the Figure 3f dots agrees with the integers
of the supplementary spreadsheet to 0.35 kg/ha, see checks.py). The comparison therefore uses a tolerance
of TOL = 1.5 kg/ha (about 0.01 pt) instead of a printed rounding step. The means and SDs are whole
numbers of kg/ha, as printed in Supplementary Tables 19 and 20.

Four dots inside the seven groups do not match their draw (EXCEPTIONS); they are listed, not claimed.

R's generator is implemented here from its documented algorithm (set.seed scrambling, Mersenne Twister,
two uniforms per normal, Wichura's AS241 inverse normal); `Rscript replay.R` gives the same numbers
from R itself.

Run:  python replay.py      (needs only numpy; writes compare.csv and exceptions.csv; exits non-zero
                             on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "Communications-Biology-2021-PMC8585955-10.1038--s42003-021-02800-z-shrimp-yield-plots.csv"
TOL = 1.5          # kg/ha; see the docstring
SEED = 123
N_DRAWS = 2774


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def _poly(coefs, x):
    r = 0.0
    for c in reversed(coefs):
        r = r * x + c
    return r


def qnorm(p):
    """Wichura's AS241 (PPND16), as in R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly([3.3871328727963666080, 1.3314166789178437745e+2, 1.9715909503065514427e+3,
                          1.3731693765509461125e+4, 4.5921953931549871457e+4, 6.7265770927008700853e+4,
                          3.3430575583588128105e+4, 2.5090809287301226727e+3], r) / \
            _poly([1.0, 4.2313330701600911252e+1, 6.8718700749205790830e+2, 5.3941960214247511077e+3,
                   2.1213794301586595867e+4, 3.9307895800092710610e+4, 2.8729085735721942674e+4,
                   5.2264952788528545610e+3], r)
    r = p if q < 0 else 1.0 - p
    r = np.sqrt(-np.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly([1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
                     3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
                     2.27238449892691845833e-2, 7.74545014278341407640e-4], r) / \
            _poly([1.0, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
                   1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4,
                   1.05075007164441684324e-9], r)
    else:
        r -= 5.0
        val = _poly([6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
                     2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
                     2.71155556874348757815e-5, 2.01033439929228813265e-7], r) / \
            _poly([1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
                   7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7,
                   2.04426310338993978564e-15], r)
    return -val if q < 0 else val


def rnorm_std(rs, n):
    """n standard normals as R's default 'Inversion': two uniforms per normal."""
    big = 134217728.0
    out = np.empty(n)
    for k in range(n):
        u1, u2 = unif_rand(rs, 2)
        u = float(int(big * u1)) + u2
        out[k] = qnorm(u / big)
    return out


def scale(x):
    """R's scale(x)[, 1]: centred, divided by the sample SD (n - 1)."""
    return (x - x.mean()) / x.std(ddof=1)


# ---------------------------------------------------------------- the recipe ---------------
FIG_B, FIG_E = "Fig. 3b (Farm 1)", "Fig. 3e (Farm 2)"
# (panel, group) -> (first draw of the block, ponds, mean, SD in kg/ha): value = mean + SD * scale(z[first:first + ponds])
RECIPE = {
    (FIG_B, "A-2011"): (2, 18, 7332, 2059),
    (FIG_B, "B-2011"): (188, 28, 1844, 1304),
    (FIG_B, "A-2012"): (1530, 18, 1953, 1488),
    (FIG_B, "B-2012"): (2746, 28, 8587, 1655),
    (FIG_E, "B-2011"): (1313, 57, 1498, 840),
    (FIG_E, "B1-2012"): (1370, 25, 6542, 1024),
    (FIG_E, "B2-2012"): (1491, 32, 1959, 1127),
}
# dots inside a matched group that differ from their draw by more than TOL: (panel, group, dot) -> note
EXCEPTIONS = {
    (FIG_B, "A-2012", 2): "published about 1000 kg/ha below its draw",
    (FIG_B, "A-2012", 10): "published about 1000 kg/ha above its draw",
    (FIG_E, "B-2011", 9): "published 76.9 kg/ha above its draw",
    (FIG_E, "B2-2012", 21): "published 265 kg/ha above its (negative) draw",
}


def main():
    rs = r_set_seed(SEED)
    z = rnorm_std(rs, N_DRAWS)                       # rnorm(2774) after set.seed(123)

    rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
    out, exc, per_group, worst = [], [], {}, 0.0
    for (panel, group), (first, n, mean, sd) in RECIPE.items():
        sel = [r for r in rows if r["panel"] == panel and r["group"] == group]
        assert len(sel) == n, (panel, group, len(sel))
        gen_all = mean + sd * scale(z[first:first + n])
        ok = 0
        for r in sel:
            i = int(r["dot"])
            pub, gen = float(r["value"]), float(gen_all[i - 1])
            d = pub - gen
            if (panel, group, i) in EXCEPTIONS:
                if abs(d) <= TOL:
                    sys.exit(f"{panel} {group} dot {i} was listed as an exception but matches")
                exc.append({"panel": panel, "group": group, "dot": i, "stream_position": first + i - 1,
                            "y_pt": r["y_pt"], "published": r["value"], "generated": repr(gen),
                            "diff": f"{d:.2e}", "note": EXCEPTIONS[(panel, group, i)]})
                continue
            good = abs(d) <= TOL
            ok += good
            worst = max(worst, abs(d))
            out.append({"panel": panel, "group": group, "dot": i, "stream_position": first + i - 1,
                        "y_pt": r["y_pt"], "published": r["value"], "generated": repr(gen),
                        "diff": "0" if d == 0 else f"{d:.2e}"})
        per_group[(panel, group)] = (ok, n - sum(1 for k in EXCEPTIONS if k[:2] == (panel, group)))

    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    with open(HERE / "exceptions.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(exc[0]))
        w.writeheader()
        w.writerows(exc)

    for (panel, group), (a, n) in per_group.items():
        first, ponds, mean, sd = RECIPE[(panel, group)]
        print(f"{panel}, {group}: {a} of {n} dots within {TOL} kg/ha of {mean} + {sd} * scale(z[{first}..{first + ponds - 1}])")
    print(f"listed exceptions (not claimed): {len(exc)}")
    for e in exc:
        print(f"  {e['panel']}, {e['group']}, dot {e['dot']}: published {float(e['published']):.1f}, "
              f"generated {float(e['generated']):.1f} ({e['note']})")
    tot = sum(a for a, n in per_group.values())
    n_all = sum(n for a, n in per_group.values())
    print(f"largest |published - generated| among claimed dots = {worst:.3f} kg/ha")
    print(f"\n{tot} of {n_all} claimed dots (Figures 3b and 3e) within {TOL} kg/ha of set.seed({SEED}) rnorm() draws")
    sys.exit(0 if tot == n_all and len(exc) == len(EXCEPTIONS) else 1)


if __name__ == "__main__":
    main()
