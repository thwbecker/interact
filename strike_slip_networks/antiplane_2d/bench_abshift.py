#!/usr/bin/env python3
"""
bench_abshift.py: earthquakes per cycle with a/b 0.015 smaller and larger at the same W in m (runs/bench_num.sh abshift), next to
bench_len40 and Cattania (2019) Fig. 2a. Writes bench_abshift.txt
"""
import os
import sys
import warnings

import numpy as np

warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot_phase_diagram as ppd        # noqa: E402


def num(r, ab, b, x):
    v = r.get(("aging", b, ab, x))
    if v is None:
        return "-"
    return "%.2f" % (v["n"] / v["nfull"] if v["nfull"] else np.nan)


ref = ppd.read("bench_len40")
new = ppd.read("bench_test_abshift")
row = {}
for line in open("bench_test_abshift/list.txt"):
    ab, b, x, n, ab0, x0 = [float(q) for q in line.split()]
    row.setdefault((ab0, b, x0, n), {})[ab < ab0] = num(new, ab, b, x)
with open("bench_abshift.txt", "w") as f:
    f.write("# a/b    b  W/L_inf  Cattania  a/b-0.015   a/b  a/b+0.015\n")
    for (ab, b, x, n), v in sorted(row.items()):
        f.write("%5.3f %5.2f %8.3g %9.2f %10s %6s %9s\n" % (ab, b, 0.75 * x, n, v[True], num(ref, ab, b, x), v[False]))
print(open("bench_abshift.txt").read())
