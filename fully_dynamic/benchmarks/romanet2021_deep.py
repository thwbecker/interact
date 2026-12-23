#!/usr/bin/env python3
"""The seamount of run_romanet2021.sh turned by a dip and put deep into the half plane: until the first reflection returns (P, 6 km/s, from 40 km depth: 13 s) the
rupture must be that of the whole plane, so slip at 10.1 s is compared with Romanet and Ozawa as before. Checks the half-plane code (tables, windows,
normal stress coupling) on a dipping, curved fault with rate-and-state friction; the reflected waves themselves are not in it.
usage: romanet2021_deep.py rundir dip_deg depth_km outdir    (rundir: a finished run_romanet2021.sh directory; writes outdir/geom.in etc.)"""
import sys, os, math, shutil
import numpy as np
src, dip, dep, out = sys.argv[1], math.radians(float(sys.argv[2])), float(sys.argv[3])*1e3, sys.argv[4]
os.makedirs(out + "/fd", exist_ok=True)
for f in ("rsf_ab.in", "rsf_ic.in", "stations.idx"): shutil.copy(src + "/" + f, out)
g = np.loadtxt(src + "/geom.in"); np.savetxt(out + "/x.txt", g[:, 0]); x, y = g[:, 0] - 5120.0, g[:, 1].copy(); c, s = math.cos(dip), math.sin(dip)
g[:, 0], g[:, 1] = c*x + s*y, -dep - s*x + c*y         # turned clockwise by the dip: goes down to the right
g[:, 3] = g[:, 3] + math.degrees(dip)                   # strike of the tangent, from +y clockwise
np.savetxt(out + "/geom.in", g, fmt="%.10e %.10e %.0f %.10f %.0f %.10e %.0f %.0f")
