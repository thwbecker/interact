#!/usr/bin/env python3
"""
refine_checkpoint.py src new out years: continue the run src (rsf_checkpoint.bin) with the cells of the run new (same case, other
cell size); makes the directory out with the input files of new, the interpolated checkpoint and stop_yr (checkpoint time
+ years). For state laws whose full state cannot be given by an initial stress and slip rate (two state variables).
All values per cell are interpolated linearly, the parts above and below W separately (a jumps there); cells beyond
the outermost centres get the value of the nearest one. Run with -rsf_restart rsf_checkpoint.bin.
"""
import os
import shutil
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot_antiplane as pa             # noqa: E402

src, new, out, yr = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
p, q = pa.params(src), pa.params(new)
x = open(src + "/rsf_checkpoint.bin", "rb").read()
nh = int(np.frombuffer(x, ">i4", 2)[1])
h = np.frombuffer(x, ">f8", nh, 8).copy()
o = 8 + 8 * nh
nv = int(np.frombuffer(x, ">i4", 2, o)[1])
n1, nd = int(h[2]), int(h[3])
if nv != n1 * nd or n1 != int(p["nvw"] + p["nvs"]) or len(x) != o + 8 + 8 * nv:
    sys.exit("refine_checkpoint: unexpected checkpoint layout in " + src)
if abs(p["W"] / q["W"] - 1) > 1e-5 or p["a"] != q["a"] or p["b"] != q["b"]:
    sys.exit("refine_checkpoint: %s and %s are not the same case" % (src, new))
v = np.frombuffer(x, ">f8", nv, o + 8).reshape(n1, nd)
n2 = int(q["nvw"] + q["nvs"])
z1, z2 = (np.arange(n1) + 0.5) * p["ds"], (np.arange(n2) + 0.5) * q["ds"]
w1, w2 = np.arange(n1) < p["nvw"], np.arange(n2) < q["nvw"]
u = np.empty((n2, nd))
for a, b in ((w1, w2), (~w1, ~w2)):
    for k in range(nd):
        u[b, k] = np.interp(z2[b], z1[a], v[a, k])
os.makedirs(out)
for f in ("geom.in", "rsf.dat", "ic.in", "params.txt", "run.opts", "stations.in"):
    shutil.copy(new + "/" + f, out)
h[2] = n2
with open(out + "/rsf_checkpoint.bin", "wb") as f:
    f.write(np.array([np.frombuffer(x, ">i4", 1)[0], nh], ">i4").tobytes() + h.astype(">f8").tobytes())
    f.write(np.array([np.frombuffer(x, ">i4", 1, o)[0], n2 * nd], ">i4").tobytes() + u.astype(">f8").tobytes())
open(out + "/stop_yr", "w").write("%.6f\n" % (h[7] / pa.YR + yr))
print(out, "cells", n1, "->", n2, "values per cell", nd, "time %.3f yr" % (h[7] / pa.YR), "header", h[:9])
for k in range(nd):
    print("  value", k, "source min, max %.6g %.6g" % (v[:, k].min(), v[:, k].max()), "refined %.6g %.6g" % (u[:, k].min(), u[:, k].max()))
