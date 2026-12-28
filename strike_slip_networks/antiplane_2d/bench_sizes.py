#!/usr/bin/env python3
"""
bench_sizes.py: earthquakes per cycle against W/L_inf (as given by Cattania) in the runs of runs/bench_sizes.sh together with
bench_len40, and hers (cattania_fig2a.txt); last column: second half of the run only. Writes bench_sizes.txt
"""
import os
import sys
import warnings

import numpy as np

warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot_antiplane as pa             # noqa: E402
import plot_phase_diagram as ppd        # noqa: E402


def second_half(d):
    q = pa.params(d)
    on, ln, en = [], [], []
    for r in np.loadtxt(d + "/rsf_catalog.dat", ndmin=2):
        if on and (r[1] - en[-1]) * pa.YR < 3600:
            ln[-1] = max(ln[-1], r[4] * q["ds"])
            en[-1] = max(en[-1], r[2])
            continue
        on.append(r[1])
        ln.append(r[4] * q["ds"])
        en.append(r[2])
    on = np.array(on)
    f = pa.full_ruptures(q, dict(ln=np.array(ln), us=pa.surface_slip(d, q, on)))
    i = np.where(f & (on >= on[-1] / 2))[0]
    return (i[-1] - i[0]) / (len(i) - 1) if len(i) > 1 else np.nan


her = {}
for line in open("cattania_fig2a.txt"):
    if line[0] != "#":
        w = [float(q) for q in line.split()]
        her[(w[0], w[1], float("%.4g" % (w[2] * 4 / 3)))] = w[3]
res = {}
for s in ("bench_len40", "bench_test_sizes"):
    for (law, b, ab, x), v in ppd.read(s).items():
        d = "%s/si_aging_b%g_ab%g_X%g" % (s, b, ab, x)
        res[(ab, b, x)] = (v["n"] / v["nfull"] if v["nfull"] else np.nan, second_half(d) if v["nfull"] else np.nan)
use = sorted(set(k[:2] for k in ppd.np.loadtxt("bench_test_sizes/list.txt").tolist() for k in [tuple(k)]))
with open("bench_sizes.txt", "w") as f:
    f.write("#  a/b    b  W/L_inf  Cattania  this study  second half\n")
    for ab, b in use:
        for k in sorted(set(q for q in list(res) + list(her) if q[:2] == (ab, b) and q[2] > 5)):
            f.write("%6g %4g %8.3g %9s %11s %12s\n" % (ab, b, k[2] * 0.75, "%.2f" % her[k] if k in her else "",
                    *(("%.2f" % v for v in res[k]) if k in res else ("-", "-"))))
        f.write("\n")
print(open("bench_sizes.txt").read())
