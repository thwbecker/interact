#!/usr/bin/env python3
"""
bench_test.py [set ...]: earthquakes per cycle in the sets of runs/bench_test.sh (bench_test/<set>) and in bench_len40 against
Cattania (2019) Fig. 2a, one to one at her W in m. Counted as in bench_cattania.py. For each set: the agreement on the cases
finished in it, next to that of bench_len40 on the same cases, and the mean of ln(N/N of Cattania) for b 0.02 and 0.01 apart
(cases with partial ruptures in one of the two). Writes bench_test.txt
"""
import glob
import os
import sys
import warnings

import numpy as np

warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot_phase_diagram as ppd        # noqa: E402

sets = sys.argv[1:] or sorted(os.path.basename(d) for d in glob.glob("bench_test/*") if os.path.isdir(d))
her = {}
for line in open("cattania_fig2a.txt"):
    if line[0] != "#":
        w = [float(q) for q in line.split()]
        her[tuple(w[:3])] = w[3]


def read(d):
    r = {k[1:]: v for k, v in ppd.read(d).items() if k[0] == "aging"}
    out = {}
    for ab, b, x in her:
        v = r.get((b, ab, float("%.4g" % (x * 4 / 3))))
        if v is not None:
            out[(ab, b, x)] = v["n"] / v["nfull"] if v["nfull"] else np.nan
    return out


def score(num, use):
    a, c = np.array([her[k] for k in use]), np.array([num[k] for k in use])
    b = np.array([k[1] for k in use])
    ok = np.isfinite(c)
    p = ok & (a > 1.05) & (c > 1.05)
    one = ok & ((a > 1.05) | (c > 1.05))
    d = np.log(c / a)
    return "class %2d/%2d  N %2d/%2d  rms %.3f  mean b 0.02 %+.3f  b 0.01 %+.3f" % (
        (ok & ((a > 1.05) == (c > 1.05))).sum(), ok.sum(), (abs(c[p] / a[p] - 1) <= 0.25).sum(), p.sum(),
        np.sqrt(np.mean(d[one] ** 2)), d[one & (b == 0.02)].mean(), d[one & (b == 0.01)].mean())


ref = read("bench_len40")
# a/b 0.825, W/L_inf 47.7 was run apart from the sets (runs/bench_tenth_h.sh)
num = {s: {**read("bench_test/" + s), **read("bench_test/tenth/" + s)} for s in sets if s != "tenth"}
num = {s: v for s, v in num.items() if v}
with open("bench_test.txt", "w") as f:
    f.write("# a/b    b  W/L_inf  Cattania    len40" + "".join("%9s" % s for s in num) + "\n")
    for k in sorted(her):
        if k[2] > 5 and any(k in v for v in num.values()):
            f.write("%5.3f %5.2f %8g %9.2f" % (k + (her[k],)) + "".join(
                "%9s" % ("%.2f" % v[k] if k in v else "-") for v in [ref] + list(num.values())) + "\n")
    f.write("\n# on the cases finished in the set: the set, and bench_len40 on the same cases\n")
    for s, v in num.items():
        use = [k for k in sorted(her) if k in v and k in ref]
        f.write("%-9s %s\n%-9s %s\n" % (s, score(v, use), "  len40", score(ref, use)))
print(open("bench_test.txt").read())
