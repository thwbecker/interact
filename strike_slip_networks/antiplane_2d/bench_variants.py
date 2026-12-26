#!/usr/bin/env python3
"""
bench_variants.py: earthquakes per cycle in the runs of bench_variants.sh against Cattania (2019) Fig. 2a and
bench_fix, bench_mirror (counted as in bench_cattania.py); writes bench_variants.txt. swapb is listed under the
a/b and W/L_inf of the figure, with b exchanged. Last part: all sizes at the four a/b with b 0.01 (bench_fix, and
bench_var/sizes of bench_variants2.sh), hers next to them where she has one.
"""
import os
import sys
import warnings

import numpy as np

warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot_phase_diagram as ppd        # noqa: E402

VAR = ("bench_fix", "bench_mirror", "bench_var/ic2", "bench_var/ic3", "bench_var/fine", "bench_var/vsW2",
       "bench_var/vsab15", "bench_var/swapb", "bench_var/coarse", "bench_var/rtol4", "bench_var/rtol6",
       "bench_var/vsab15e4", "bench_var/vsb20", "bench_var/vsb02",
       "bench_var/vsab30", "bench_var/vsab50", "bench_var/vsab150")
her = {}
for line in open("cattania_fig2a.txt"):
    if line[0] != "#":
        w = [float(q) for q in line.split()]
        her[(w[0], w[1], w[2])] = w[3]
case = [tuple(float(q) for q in line.split()) for line in open("bench_var/list.txt")]
res = {}
for s in VAR:
    r = ppd.read(s) if os.path.isdir(s) else {}
    res[s] = {k[2:3] + k[1:2] + k[3:4]: v for k, v in r.items() if k[0] == "aging"}
with open("bench_variants.txt", "w") as f:
    f.write("# earthquakes per cycle (events, full ruptures); -: not finished\n")
    f.write("# a/b    b  W/L_inf  Cattania" + "".join("%18s" % s.split("/")[-1] for s in VAR) + "\n")
    for k in case:
        f.write("%5.3f %4.2f %7g %8.2f " % (k + (her[k],)))
        for s in VAR:
            q = (k[0], round(0.03 - k[1], 2), k[2]) if s.endswith("swapb") else k
            v = res[s].get(q)
            t = "-"
            if v is not None:
                t = "%.2f (%d, %d)" % (v["n"] / v["nfull"] if v["nfull"] else np.nan, v["n"], v["nfull"])
            f.write("%18s" % t)
        f.write("\n")
    r = dict(res["bench_fix"])
    if os.path.isdir("bench_var/sizes"):
        r.update({k[2:3] + k[1:2] + k[3:4]: v for k, v in ppd.read("bench_var/sizes").items() if k[0] == "aging"})
    f.write("\n# a/b    b  W/L_inf  Cattania  creeping part a - b 0.005\n")
    for ab, b in sorted(set(k[:2] for k in case if k[1] == 0.01)):
        for k in sorted(set(q for q in list(r) + list(her) if q[:2] == (ab, b) and q[2] > 20)):
            v = r.get(k)
            f.write("%5.3f %4.2f %7g %9s  %s\n" % (k + ("%.2f" % her[k] if k in her else "", "-" if v is None else
                    "%.2f (%d, %d)" % (v["n"] / v["nfull"] if v["nfull"] else np.nan, v["n"], v["nfull"]))))
print(open("bench_variants.txt").read())
