#!/usr/bin/env python3
"""Inputs of a 2-D Cascadia section whose splay faults can rupture: a test case, not a model of the margin. In the inputs of
test_twod/cascadia only the megathrust is loaded (rsf_vpl.in is 0 on the splays) and the splays are mostly velocity strengthening,
so they slip once, by releasing their initial stress, and hardly again. Here the splays get, all else unchanged,
  velocity weakening friction a, b, a slip distance dc and a long-term slip rate of their own, and their own element length;
their initial stress is steady sliding at 1e-9 m/s in their thrust sense, as in rsf_input_gen_cascadia.py. The megathrust keeps its full rate.
Usage: make_active_splays.py section_dir output_dir h h_splay a b dc rate
  h, h_splay: element length on the megathrust and on the splays [m]; a, b, dc [m]: friction of the splays;
  rate: slip rate of each splay as a fraction of the largest megathrust rate
Resampling by coarsen_2d.py. Prints the nucleation and cohesive lengths against the splay lengths and elements (mu 3e10, nu 0.25)."""
import glob
import os
import subprocess
import sys
import numpy as np

F0, V0, VIC = 0.6, 1.0e-6, 1.0e-9           # as rsf_input_gen_cascadia.py
GS = 3.0e10/0.75                            # mu/(1 - nu)

src, dst = sys.argv[1], sys.argv[2]
h, hs, a, b, dc, rate = (float(v) for v in sys.argv[3:9])
here = os.path.dirname(os.path.abspath(__file__))
geom = os.path.basename(sorted(glob.glob(os.path.join(src, "geom_*.in")))[0])
groups = np.unique(np.loadtxt(os.path.join(src, geom))[:, 7].astype(int))
parts = []
for name, size, keep in (("megathrust", h, groups[groups == 0]), ("splays", hs, groups[groups > 0])):
    d = os.path.join(dst, "part_" + name)
    subprocess.run([sys.executable, os.path.join(here, "coarsen_2d.py"), src, d, str(size), geom, ",".join(map(str, keep))], check=True)
    parts.append({f: np.loadtxt(os.path.join(d, f), ndmin=2) for f in (geom, "rsf_ab.in", "rsf_dc.in", "rsf_sigma.in", "rsf_vpl.in", "rsf_ic.in")})
mt, sp = parts
grp = sp[geom][:, 7].astype(int)
sense = np.zeros(len(grp))
for g in np.unique(grp):
    sense[grp == g] = np.sign(np.sum(sp["rsf_ic.in"][grp == g, 0]))
sig = sp["rsf_sigma.in"][:, 0]
sp["rsf_ab.in"][:] = a, b
sp["rsf_dc.in"][:] = dc
sp["rsf_vpl.in"][:, 0] = sense*rate*np.abs(mt["rsf_vpl.in"]).max()
sp["rsf_ic.in"][:, 0] = sense*sig*(F0 + (a - b)*np.log(VIC/V0))
sp["rsf_ic.in"][:, 1] = sense*VIC
open(os.path.join(dst, geom), "w").write("".join(open(os.path.join(dst, "part_" + p, geom)).read() for p in ("megathrust", "splays")))
for f in set(mt) - {geom}:
    np.savetxt(os.path.join(dst, f), np.vstack([mt[f], sp[f]]), fmt="%.10e")
print(f"splays: a {a:g} b {b:g} dc {dc:g} m, rate {rate:g} of the megathrust's")
for g in np.unique(grp):
    el = grp == g
    s = sig[el]
    lam = GS*dc/(b*s.max())
    line = f"  splay {g}: length {2e-3*sp[geom][el, 5].sum():.1f} km, normal stress {s.min()/1e6:.0f} to {s.max()/1e6:.0f} MPa, cohesive length {lam:.0f} m = {lam/hs:.1f} elements"
    if b > a:
        line += f", nucleation length (2/pi) mu' b dc/((b - a)^2 sigma) {2e-3/np.pi*GS*b*dc/((b - a)**2*s.max()):.1f} km"
    print(line)
