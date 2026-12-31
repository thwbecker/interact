"""
sweep_table.py [W/hc, or directory in runs/]: accuracy of the schemes and tolerances of sweep.sh. Reference: 5dp with the smallest rtol, 1e-11 or 1e-10. Columns: right-hand sides (the cost);
largest error of the onset of the k-th earthquake and of the mean interval, both over the mean interval of the reference (onsets
within 0.01 yr are one earthquake)
"""
import glob
import os
import re
import sys

import numpy as np

x = sys.argv[1] if len(sys.argv) > 1 else "22"


def onsets(d):
    c = np.atleast_2d(np.loadtxt(d + "/rsf_catalog.dat", comments="#"))
    t = c[:, 1] if c.size else np.zeros(0)
    return t[np.r_[True, np.diff(t) > 0.01]] if len(t) else t


for top in sorted(glob.glob("runs/%s" % x if "_" in x else "runs/X%s_*" % x)):
    ref = max(glob.glob(top + "/5dp_1e-1[01]_1e10"), default="none")
    if not os.path.exists(ref + "/rsf_solve.log") or "\nwall" not in open(ref + "/rsf_solve.log").read():
        print(top, "reference not finished")
        continue
    r = onsets(ref)
    T = np.diff(r[1:]).mean()
    print("%s: %i earthquakes, mean interval %.4f yr" % (top, len(r), T))
    for d in sorted(glob.glob(top + "/*")):
        if not os.path.exists(d + "/rsf_solve.log"):
            continue
        log = open(d + "/rsf_solve.log").read()
        if "\nwall" not in log:                               # "build wall" is in every log
            continue
        found = re.search(r"RHS function evaluations=(\d+)", log)
        if not found:
            print("  %-16s stopped with an error" % os.path.basename(d))
            continue
        n = int(found.group(1))
        try:
            o = onsets(d)
        except Exception as e:
            print("  %-16s %8i  %r" % (os.path.basename(d), n, e))
            continue
        k = min(len(o), len(r))
        print("  %-16s %8i  n %2i  onset %.1e  interval %.1e" % (os.path.basename(d), n, len(o), np.abs(o[:k] - r[:k]).max() / T,
                                                              abs(np.diff(o[1:]).mean() / T - 1) if len(o) > 2 else np.nan))
