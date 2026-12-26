#!/usr/bin/env python3
"""
bench_cattania.py [-o bench_cattania]: runs with a - b of the creeping part equal to b - a of the locked part, as in all
simulations of Cattania (2019, section 6 of the SI), against her Fig. 2a (cattania_fig2a.txt, digitised), one to one in a/b, b
and W/L_inf. Two readings of her L_inf, which is 1.32 times mu dc/(pi b sigma (1-a/b)^2) for mu = 30 GPa (her Figs. 1, S2):
  bench_len40   (bench_mu.sh len40)         same W in m: her W/L_inf times 4/3 in our units
  bench_mirror  (bench_cattania.sh mirror)  same W/L_inf in our units

Events: slip rate above 0.1 m/s (her threshold), merged within one hour; a full rupture slips the surface;
earthquakes per cycle = events / full ruptures, first quarter of each run left out. Her values are read from a
colour scale that ends at 10; at a/b 0.75, W/L_inf 416 her text gives about 12.

Writes <o>.txt (one line per simulation, summary at the end) and <o>.png: a, sizes between which partial
ruptures begin; b, earthquakes per cycle.
"""
import os
import sys
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot_phase_diagram as ppd        # noqa: E402

SETS = (("bench_len40", 4.0 / 3.0, "this study, same W in m", "#2a78d6"),
        ("bench_mirror", 1.0, "this study, same W/L$_{inf}$", "#eb6834"))
o = sys.argv[sys.argv.index("-o") + 1] if "-o" in sys.argv else "bench_cattania"
her = {}
for line in open("cattania_fig2a.txt"):
    if line[0] != "#":
        w = [float(q) for q in line.split()]
        her[(w[0], w[1], w[2])] = w[3]
res = {}
for s, fac, lab, col in SETS:
    r = {k[1:]: v for k, v in ppd.read(s).items() if k[0] == "aging"} if os.path.isdir(s) else {}
    res[s] = {}
    for ab, b, x in her:
        v = r.get((b, ab, float("%.4g" % (x * fac)) if fac != 1.0 else x))
        if v is not None:
            res[s][(ab, b, x)] = v


def number(v):
    """earthquakes per cycle, nan without events or without a full rupture"""
    if v["n"] == 0 or v["nfull"] == 0:
        return np.nan
    return v["n"] / v["nfull"]


def bracket(d, lim=1.05):
    """per (a/b, b): largest size below and smallest size above lim events per cycle; d: (a/b, b, X) -> events per cycle"""
    out = {}
    for ab, b in sorted(set(k[:2] for k in d)):
        v = sorted((k[2], d[k]) for k in d if k[:2] == (ab, b) and np.isfinite(d[k]))
        part = [x for x, n in v if n > lim]
        full = [x for x, n in v if n <= lim and (not part or x < part[0])]
        out[(ab, b)] = (full[-1] if full else None, part[0] if part else None)
    return out


num = {s: {k: number(v) for k, v in res[s].items()} for s, _, _, _ in SETS}
with open(o + ".txt", "w") as f:
    f.write("# Cattania (2019) Fig. 2a (digitised) and the same cases computed here; CV: interevent times; nan: no events, -: not run or not finished\n")
    f.write("#  a/b    b  W/L_inf  Cattania |     same W: N  events  full    CV | same W/L_inf: N  events  full    CV\n")
    for k in sorted(her):
        f.write("%5.3f %5.2f %7g %8.2f " % (k + (her[k],)))
        for s, _, _, _ in SETS:
            v = res[s].get(k)
            f.write(" | %14s %7s %5s %6s" % (("-",) * 4 if v is None else
                    ("%.2f" % num[s][k], v["n"], v["nfull"], "%.2f" % v["cv"])))
        f.write("\n")
    for lim, text in ((2.5, "change from 2 to more earthquakes per cycle (more than 2.5)"), (1.05, "onset of partial ruptures (more than 1.05 earthquakes per cycle)")):
        f.write("\n# %s, largest W/L_inf (hers) below and smallest above\n" % text)
        H = bracket(her, lim)
        B = {s: bracket(num[s], lim) for s, _, _, _ in SETS}
        for q in sorted(H):
            f.write("%5.3f %5.2f  Cattania %6s to %6s" % (q + H[q]))
            for s, _, _, _ in SETS:
                f.write("   %s %6s to %6s" % ((s[6:],) + B[s].get(q, ("-", "-"))))
            f.write("\n")
    com = [q for q in her if all(q in num[s] for s, _, _, _ in SETS)]
    for title, use in (("all cases finished here", None), ("cases finished in both sets", com)):
        f.write("\n# summary over %s\n" % title)
        for s, _, _, _ in SETS:
            k = [q for q in (her if use is None else use) if q in num[s]]
            if not k:
                continue
            a, c = np.array([her[q] for q in k]), np.array([num[s][q] for q in k])
            ok = np.isfinite(c)
            cl = ok & ((a > 1.05) == (c > 1.05))
            pa = ok & (a > 1.05) & (c > 1.05)
            f.write("%s: %d of %d cases; no events here %d; same class (full only or partial) %d of %d" %
                    (s, len(k), len(her), (~ok).sum(), cl.sum(), ok.sum()))
            if pa.any():
                d = c[pa] / a[pa]
                f.write("; with partial ruptures in both (%d): N within 25 percent of hers %d, median ratio %.2f, range %.2f to %.2f" %
                        (pa.sum(), (np.abs(d - 1) <= 0.25).sum(), np.median(d), d.min(), d.max()))
            f.write("\n")
            for q, x, y in zip(k, a, c):
                if np.isfinite(y) and (x > 1.05) != (y > 1.05):
                    f.write("   other class: a/b %g b %g W/L_inf %g: Cattania %.2f, here %.2f\n" % (q + (x, y)))
            if (~ok).any():
                f.write("   no events: " + ", ".join("a/b %g b %g W/L_inf %g" % q for q, y in zip(k, ok) if not y) + "\n")

INK, GRID = "#52514e", "#e4e3df"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#b5b4ae", "axes.labelcolor": "k", "xtick.color": INK,
                     "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 2, figsize=(10.2, 4.7))
C = "#77766f"
off = (0.014, 0.0, -0.014)
for i, (br, col) in enumerate([(H, C)] + [(B[s], c) for s, _, _, c in SETS]):
    for (ab, b), (lo, hi) in br.items():
        y = ab + off[i]
        if lo and hi:
            ax[0].plot([lo, hi], [y, y], "-", color=col, lw=4, solid_capstyle="butt")
        elif lo:
            ax[0].annotate("", (lo * 1.5, y), (lo, y), arrowprops=dict(arrowstyle="->", color=col, lw=1.5))
ax[0].axvspan(3, 7, color=GRID, zorder=0, lw=0)
ax[0].text(4.6, 0.96, "estimate\n5 ± 2", ha="center", va="center", color=INK, fontsize=8)
ax[0].set(xscale="log", xlim=(2, 100), ylim=(0.1, 1.0), xlabel=r"W/L$_{inf}$ as given by Cattania", ylabel="a/b (b = 0.02 and 0.01 alternate)")
ax[0].set_yticks(sorted(set(k[0] for k in H)))
ax[0].set_title("a   where partial ruptures begin", loc="left")
x = np.geomspace(5, 700, 50)
ax[1].plot(x, 0.45 * x ** 0.5, "-", color="#b5b4ae", lw=1.2)
ax[1].text(330, 9.6, r"0.45 (W/L$_{inf}$)$^{1/2}$", color=INK, fontsize=8, ha="right")
k = sorted(her)
ax[1].plot([q[2] for q in k], [her[q] for q in k], "o", ms=8, mfc="#d5d4ce", mec=C, label="Cattania (2019), Fig. 2a", zorder=2)
for (s, _, lab, col), m, dx in zip(SETS, "ov", (0.96, 1.04)):
    k = sorted(q for q in num[s] if np.isfinite(num[s][q]))
    ax[1].plot([q[2] * dx for q in k], [num[s][q] for q in k], m, ms=4.5, color=col, mec="w", mew=0.4, label=lab, zorder=3)
ax[1].set(xscale="log", yscale="log", xlim=(0.7, 800), ylim=(0.9, 16), xlabel=r"W/L$_{inf}$ as given by Cattania", ylabel="earthquakes per cycle")
ax[1].set_yticks([1, 2, 3, 4, 6, 8, 12])
ax[1].yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
ax[1].yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
ax[1].set_title("b   earthquakes per cycle", loc="left")
for q in ax:
    q.grid(color=GRID, lw=0.7)
    q.set_axisbelow(True)
h, l = ax[1].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=3, frameon=False)
fig.tight_layout(rect=(0, 0.07, 1, 1))
fig.savefig(o + ".png", dpi=200)
