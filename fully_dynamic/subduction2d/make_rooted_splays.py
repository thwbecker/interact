#!/usr/bin/env python3
"""A Cascadia section with simple splay faults that root just above the megathrust: the megathrust of a digitized section, unchanged,
and splays given by their root and dips, in place of the digitized ones (those of PD13 end 2 to 3 km above the megathrust, most of
those of PD06 and PD07 come within 0.25 km in the picks and are cut back to 0.5 km by make_faults_cascadia.py). A test case, not a model of the margin.
Each splay starts gap km from the megathrust, at right angles to it above x_root, and rises to 0.3 km depth; its dip changes linearly with
depth. The curves go to outdir/faults_<section>.d and through faults2geom_cascadia.py and rsf_input_gen_cascadia.py (test_twod/cascadia), so that
outdir/<section>_nosigma is an input directory like the others; the friction of the splays is set afterwards by make_active_splays.py.
Usage, from the repository root: make_rooted_splays.py section outdir gap_km x_root,dip_root,dip_top ...
  dips in degrees: positive landward (as PD13), negative seaward (as PD06, PD07)
Example: make_rooted_splays.py PD13 dir 0.25 17,20,35 30,22,38 37,-36,-42"""
import os
import subprocess
import sys
import numpy as np

TOP, STEP = 0.3, 0.01                        # depth of the tops, step along the splay [km]

here = os.path.dirname(os.path.abspath(__file__))
casc = os.path.join(here, "..", "..", "test_twod", "cascadia")
sec, out, gap = sys.argv[1], sys.argv[2], float(sys.argv[3])
pts, name = [], None
for line in open(os.path.join(casc, f"faults_{sec}.d")):
    w = line.split()
    if not w or w[0].startswith("#"):
        continue
    if w[0].startswith(">"):
        name = line.strip()[1:].strip()
    elif name == "megathrust":
        pts.append([float(w[0]), float(w[1])])
mt = np.array(pts)


def distance(q):
    """shortest distance of the point q to the megathrust"""
    a, d = mt[:-1], np.diff(mt, axis=0)
    t = np.clip(np.sum((q - a)*d, axis=1)/np.sum(d*d, axis=1), 0.0, 1.0)
    return np.hypot(*(a + t[:, None]*d - q).T).min()


os.makedirs(out, exist_ok=True)
with open(os.path.join(out, f"faults_{sec}.d"), "w") as f:
    f.write(f"# {sec} megathrust, splays by make_rooted_splays.py {' '.join(sys.argv[1:])}\n# distance_km depth_km\n> megathrust\n")
    f.write("".join("%.17g %.17g\n" % tuple(p) for p in mt))
    for n, s in enumerate(sys.argv[4:], 1):
        xr, d0, d1 = (float(v) for v in s.split(","))
        j = int(np.argmin(abs(mt[:, 0] - xr)))
        t = mt[j + 1] - mt[j - 1]
        t /= np.hypot(*t)
        p = [mt[j] + gap*np.array([t[1], -t[0]])]
        while p[-1][1] > TOP:
            dip = np.radians(d0 + (d1 - d0)*(p[0][1] - p[-1][1])/(p[0][1] - TOP))
            p.append(p[-1] - STEP*np.array([np.cos(dip)*np.sign(dip), abs(np.sin(dip))]))
        p = np.array(p)
        f.write(f"> splay{n}\n" + "".join("%.17g %.17g\n" % tuple(q) for q in p[::-1]))
        print(f"splay {n}: root ({p[0, 0]:.2f}, {p[0, 1]:.2f}) top ({p[-1, 0]:.2f}, {p[-1, 1]:.2f}) km, length {STEP*(len(p) - 1):.1f} km, smallest distance to the megathrust {min(distance(q) for q in p):.3f} km")
for n in ("profile_cascadia_TzT.dat", "stability_bands.dat"):
    with open(os.path.join(casc, n)) as s, open(os.path.join(out, n), "w") as d:
        d.write(s.read())
for n in ("faults2geom_cascadia.py", "rsf_input_gen_cascadia.py"):
    with open(os.path.join(out, n + ".log"), "w") as log:
        subprocess.run([sys.executable, os.path.abspath(os.path.join(casc, n)), sec], cwd=out, check=True, stdout=log)
for n in (f"geom_{sec}.in", f"geom_{sec}.in.idx"):
    os.replace(os.path.join(out, n), os.path.join(out, f"{sec}_nosigma", n))
