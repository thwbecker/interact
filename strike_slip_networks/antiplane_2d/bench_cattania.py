#!/usr/bin/env python3
"""
bench_cattania.py [-o bench_cattania]: runs with a - b of the creeping part equal to b - a of the locked part, as in all
simulations of Cattania (2019, section 6 of the SI), against the published Fig. 2a (cattania_fig2a.txt, digitised), one to one in a/b, b
and W/L_inf. Two readings of the published L_inf, which is 1.32 times mu dc/(pi b sigma (1-a/b)^2) for mu = 30 GPa (the published Figs. 1, S2):
  bench_len40   (bench_mu.sh len40)         same W in m: the published W/L_inf times 4/3 in our units
  bench_mirror  (bench_cattania.sh mirror)  same W/L_inf in our units

Events and earthquakes per cycle as in bench_common.py. The published values are read from a
colour scale that ends at 10; at a/b 0.75, W/L_inf 416 the text gives about 12.

Writes <o>.txt (one line per simulation, summary at the end) and <o>.png: a, sizes between which partial
ruptures begin; b, earthquakes per cycle.
"""
import argparse
import os
import sys
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt     # noqa: E402
import matplotlib.ticker            # noqa: E402
import numpy as np                  # noqa: E402

warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import antiplane as pa              # noqa: E402
import bench_common as bc           # noqa: E402

# directory, published W/L_inf to ours, label, colour
SETS = (("bench_len40", bc.SAME_W, "this study, inferred W", "#2a78d6"),
        ("bench_mirror", 1.0, "this study, same W/L$_{inf}$", "#eb6834"))
MORE_THAN_TWO = 2.5                     # earthquakes per cycle: between 2 and more
INK, GRID, PUBLISHED = "#52514e", "#e4e3df", "#77766f"


def bracket(num, limit=pa.N_PARTIAL):
    """{(a/b, b): (largest size with at most limit earthquakes per cycle below the first with more, that one)}; num: {case: N}"""
    out = {}
    for ab, b in sorted(set(k[:2] for k in num)):
        v = sorted((k[2], n) for k, n in num.items() if k[:2] == (ab, b) and np.isfinite(n))
        above = [x for x, n in v if n > limit]
        below = [x for x, n in v if n <= limit and (not above or x < above[0])]
        out[(ab, b)] = (below[-1] if below else None, above[0] if above else None)
    return out


def case_lines(pub, stats):
    """one line per simulation"""
    out = ["# Cattania (2019) Fig. 2a (digitised) and the same cases computed here; "
           "CV: interevent times; nan: no events, -: not run or not finished",
           "#  a/b    b  W/L_inf  Cattania |     same W: N  events  full    CV | same W/L_inf: N  events  full    CV"]
    for k in sorted(pub):
        line = "%5.3f %5.2f %7g %8.2f " % (k + (pub[k],))
        for rd, _, _, _ in SETS:
            v = stats[rd].get(k)
            values = ("-",) * 4 if v is None else ("%.2f" % bc.events_per_cycle(v), v["n"], v["nfull"], "%.2f" % v["cv"])
            line += " | %14s %7s %5s %6s" % values
        out.append(line)
    return out


def interval_lines(pub, num):
    """sizes between which partial ruptures begin, and between which the number per cycle rises above two"""
    out = []
    for limit, title in ((MORE_THAN_TWO, "change from 2 to more earthquakes per cycle (more than 2.5)"),
                         (pa.N_PARTIAL, "onset of partial ruptures (more than 1.05 earthquakes per cycle)")):
        out.append("\n# %s, largest W/L_inf (published) below and smallest above" % title)
        theirs = bracket(pub, limit)
        ours = {rd: bracket(num[rd], limit) for rd in num}
        for q in sorted(theirs):
            out.append("%5.3f %5.2f  Cattania %6s to %6s" % (q + theirs[q]) +
                       "".join("   %s %6s to %6s" % ((rd[6:],) + ours[rd].get(q, ("-", "-"))) for rd in num))
    return out


def summary_lines(pub, num, title, cases):
    """agreement of each set with the published numbers over the given cases"""
    out = ["\n# summary over %s" % title]
    for rd in num:
        used = [k for k in cases if k in num[rd]]
        if not used:
            continue
        a = bc.Agreement(pub, num[rd], used)
        line = "%s: %d of %d cases; no events here %d; same class (full only or partial) %d of %d" % (
            rd, len(used), len(pub), (~a.ok).sum(), a.same_class.sum(), a.ok.sum())
        if a.both.any():
            line += "; with partial ruptures in both (%d): N within 25 percent of the published %d, median ratio %.2f, range %.2f to %.2f" % (
                a.both.sum(), a.within(0.25), np.median(a.ratio), a.ratio.min(), a.ratio.max())
        out.append(line)
        out += ["   other class: a/b %g b %g W/L_inf %g: Cattania %.2f, here %.2f" % k for k in a.other]
        if not a.ok.all():
            out.append("   no events: " + ", ".join("a/b %g b %g W/L_inf %g" % k for k, ok in zip(used, a.ok) if not ok))
    return out


def plot_intervals(ax, intervals):
    """panel a: sizes between which partial ruptures begin; intervals: [(bracket(), colour)]"""
    for (br, colour), offset in zip(intervals, (0.014, 0.0, -0.014)):
        for (ab, _), (lo, hi) in br.items():
            y = ab + offset
            if lo and hi:
                ax.plot([lo, hi], [y, y], "-", color=colour, lw=4, solid_capstyle="butt")
            elif lo:
                ax.annotate("", (lo * 1.5, y), (lo, y), arrowprops=dict(arrowstyle="->", color=colour, lw=1.5))
    ax.axvspan(3, 7, color=GRID, zorder=0, lw=0)
    ax.text(4.6, 0.96, "estimate\n5 ± 2", ha="center", va="center", color=INK, fontsize=8)
    ax.set(xscale="log", xlim=(2, 100), ylim=(0.1, 1.0), xlabel=r"W/L$_{inf}$ as given by Cattania", ylabel="a/b (b = 0.02 and 0.01 alternate)")
    ax.set_yticks(sorted(set(k[0] for k in intervals[0][0])))
    ax.set_title("a   where partial ruptures begin", loc="left")


def plot_numbers(ax, pub, num):
    """panel b: earthquakes per cycle"""
    x = np.geomspace(5, 700, 50)
    ax.plot(x, 0.45 * x ** 0.5, "-", color="#b5b4ae", lw=1.2)
    ax.text(330, 9.6, r"0.45 (W/L$_{inf}$)$^{1/2}$", color=INK, fontsize=8, ha="right")
    cases = sorted(pub)
    ax.plot([k[2] for k in cases], [pub[k] for k in cases], "o", ms=8, mfc="#d5d4ce", mec=PUBLISHED, label="Cattania (2019), Fig. 2a", zorder=2)
    for (rd, _, label, colour), marker, shift in zip(SETS, "ov", (0.96, 1.04)):
        cases = sorted(k for k in num[rd] if np.isfinite(num[rd][k]))
        ax.plot([k[2] * shift for k in cases], [num[rd][k] for k in cases], marker, ms=4.5, color=colour,
                mec="w", mew=0.4, label=label, zorder=3)
    ax.set(xscale="log", yscale="log", xlim=(0.7, 800), ylim=(0.9, 16),
           xlabel=r"W/L$_{inf}$ as given by Cattania", ylabel="earthquakes per cycle")
    ax.set_yticks([1, 2, 3, 4, 6, 8, 12])
    ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_title("b   earthquakes per cycle", loc="left")


def plot(pub, num, fn):
    """figure of the report"""
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#b5b4ae", "axes.labelcolor": "k", "xtick.color": INK,
                         "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(1, 2, figsize=(10.2, 4.7))
    plot_intervals(ax[0], [(bracket(pub), PUBLISHED)] + [(bracket(num[rd]), colour) for rd, _, _, colour in SETS])
    plot_numbers(ax[1], pub, num)
    for a in ax:
        a.grid(color=GRID, lw=0.7)
        a.set_axisbelow(True)
    handles, labels = ax[1].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(fn, dpi=200)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-o", default="bench_cattania", help="name of the output files without ending")
    o = ap.parse_args().o
    pub = bc.published()
    stats = {rd: bc.read_set(rd, pub, factor) for rd, factor, _, _ in SETS}
    num = {rd: {k: bc.events_per_cycle(v) for k, v in stats[rd].items()} for rd in stats}
    common = [k for k in pub if all(k in num[rd] for rd in num)]
    lines = (case_lines(pub, stats) + interval_lines(pub, num) + summary_lines(pub, num, "all cases finished here", pub) +
             summary_lines(pub, num, "cases finished in both sets", common))
    open(o + ".txt", "w").write("\n".join(lines) + "\n")
    plot(pub, num, o + ".png")


if __name__ == "__main__":
    main()
