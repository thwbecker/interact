#!/usr/bin/env python3
"""fd_table.py [out.txt]: fully dynamic aging-law runs near the onset, one line per a/b and W/L_inf, for
plot_phase_diagram.py --fd. Events of the first quarter of a run are left out, as for the quasi-dynamic runs; the
column part2 counts partial ruptures after the second event instead. For each case the run with the finest cells is
used, with equal cells the one with the corrected slip-rate record of 2026-12-24 (new_*)"""
import glob
import os
import re
import sys
import warnings
warnings.simplefilter("ignore")
os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "..")
sys.path.insert(0, ".")
import fdev
import plot_antiplane as pa
R = {}
for d in sorted(glob.glob("*a*v1")):
    m = re.match(r"(new_)?a([\d.]+)_([\d.]+)_c(8|15)v1$", d)
    if not m:
        continue
    try:
        e, v = fdev.events(d)
    except Exception:
        continue
    if len(e) < 6:
        continue
    t, l = e[:, 0], e[:, 1]
    p = pa.params(d)
    log = open(d + "/rsf_solve.log", errors="replace").read()
    done = "wall " in log[-60:]
    end = float(re.search(r"stop ([\d.]+) yr", log)[1])
    k = t > .25 * (end if done else t[-1])
    q = l[k]
    f = int((q >= .9).sum())
    r = (int(m[4]), 1 if m[1] else 0, p["W"] / p["Lb"], len(q), f, len(q) / f if f else float("nan"), int((l[2:] < .9).sum()), int(done), d)
    key = (float(m[2]), float(m[3]))
    if key not in R or r[:2] > R[key][:2]:
        R[key] = r
o = ["#%5s %7s %6s %8s %7s %5s %7s %6s %5s  %s" % ("a/b", "W/Linf", "cells", "W/Lb", "events", "full", "alpha", "part2", "done", "run")]
for (ab, X), r in sorted(R.items()):
    o.append("%6.3f %7g %6.1f %8.1f %7d %5d %7.3f %6d %5d  %s" % (ab, X, {8: 7.7, 15: 15.4}[r[0]], r[2], r[3], r[4], r[5], r[6], r[7], r[8]))
open(sys.argv[1] if len(sys.argv) > 1 else "../fd_runs.txt", "w").write("\n".join(o) + "\n")
print("\n".join(o))
