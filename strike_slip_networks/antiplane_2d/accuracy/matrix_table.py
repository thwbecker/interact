"""matrix_table.py: runs of matrix.sh against the dense matrix with the same time steps: largest error of an onset over the mean interval"""
import glob
import os
import re

import numpy as np


def onsets(d):
    t = np.atleast_2d(np.loadtxt(d + "/rsf_catalog.dat", comments="#"))[:, 1]
    return t[np.r_[True, np.diff(t) > 0.01]]


for d in sorted(glob.glob("runs/matrix_*/*")):
    dense = d.replace("matrix_", "").rsplit("/", 1)[0] + "/5dp_1e-9_1e10"
    if any("\nwall" not in open(x + "/rsf_solve.log").read() for x in (d, dense)):
        print("%-44s not finished" % d)
        continue
    o, r = onsets(d), onsets(dense)
    k = min(len(o), len(r))
    print("%-44s earthquakes %2i (%2i)  onset %.1e" % (d[5:], len(o), len(r), np.abs(o[:k] - r[:k]).max() / np.diff(r[1:]).mean()))
