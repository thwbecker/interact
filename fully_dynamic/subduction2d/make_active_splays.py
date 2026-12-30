#!/usr/bin/env python3
"""Inputs of a 2-D Cascadia section whose splay faults are loaded and triggered by the megathrust alone: a test case, not a model of the margin.
In the inputs of test_twod/cascadia the splays are mostly velocity strengthening, and the loading of the megathrust (backslip, -K vpl) takes away
all the stress its long-term slip puts on them: they release their initial stress once and hardly slip again. Here, the megathrust being unchanged,
the splays get
  velocity weakening friction a, b, a slip distance dc and their own element length; initial stress: steady sliding at 1e-9 m/s in
  their thrust sense, as in rsf_input_gen_cascadia.py; slip rate of their own (rsf_vpl.in) zero as before;
  rsf_stress_rate.in, for -rsf_stress_rate_file: on the splays the stress rate of the whole megathrust and its straight deep continuation
  (5000 km) sliding at the plate rate, zero on the megathrust. With the backslip term this leaves on the splays the stress of the actual slip of the
  megathrust and of the steady slip below it: a thrust that is not a plane cannot slide without stressing its surroundings.
Usage: make_active_splays.py section_dir output_dir h h_splay a b dc
  h, h_splay: element length on the megathrust and on the splays [m]; a, b, dc [m]: friction of the splays
Resampling by coarsen_2d.py, stresses by proto/fs_static2d.py (half plane; TDD_LIB, see there). Prints the nucleation and cohesive lengths against
the splay lengths and elements, and the net stress rates (mu 3e10, nu 0.25)."""
import glob
import os
import subprocess
import sys
import numpy as np

F0, V0, VIC = 0.6, 1.0e-6, 1.0e-9           # as rsf_input_gen_cascadia.py
MU, NU = 3.0e10, 0.25
GS = MU/(1.0 - NU)
LDEEP = 5.0e6                                # length of the deep continuation [m]

src, dst = sys.argv[1], sys.argv[2]
h, hs, a, b, dc = (float(v) for v in sys.argv[3:8])
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "proto"))
import fs_static2d as fs                     # noqa: E402
fs.MU, fs.NU = MU, NU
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
sp["rsf_vpl.in"][:] = 0.0
sp["rsf_ic.in"][:, 0] = sense*sig*(F0 + (a - b)*np.log(VIC/V0))
sp["rsf_ic.in"][:, 1] = sense*VIC
open(os.path.join(dst, geom), "w").write("".join(open(os.path.join(dst, "part_" + p, geom)).read() for p in ("megathrust", "splays")))
for f in set(mt) - {geom}:
    np.savetxt(os.path.join(dst, f), np.vstack([mt[f], sp[f]]), fmt="%.10e")


def rates(g, v):
    """shear and normal stress rate (compression positive) on the splay elements from slip rates v on the elements g"""
    r = np.zeros((len(grp), 2))
    t = np.radians(g[:, 3])
    for i, e in enumerate(sp[geom]):
        tx, ty = np.sin(np.radians(e[3])), np.cos(np.radians(e[3]))
        nx, ny = -ty, tx
        for q, tj, vj in zip(g, t, v):
            sxx, sxy, syy = fs.tdd(e[0], e[1], q[0], q[1], q[5], np.sin(tj), np.cos(tj), 1)[0]
            px, py = sxx*nx + sxy*ny, sxy*nx + syy*ny
            r[i] -= vj*np.array([px*tx + py*ty, px*nx + py*ny])
    return r


g0, v0 = mt[geom], mt["rsf_vpl.in"][:, 0]
k = np.argmin(g0[:, 1])                      # deepest element; the continuation joins its lower end
tk = np.array([np.sin(np.radians(g0[k, 3])), np.cos(np.radians(g0[k, 3]))])
tk *= -np.sign(tk[1])
deep = g0[k:k + 1].copy()
deep[0, :2] += (g0[k, 5] + 0.5*LDEEP)*tk
deep[0, 5] = 0.5*LDEEP
net = rates(g0, v0) + rates(deep, v0[k:k + 1])
np.savetxt(os.path.join(dst, "rsf_stress_rate.in"), np.vstack([np.zeros((len(g0), 2)), net]), fmt="%.10e")
print(f"splays: a {a:g} b {b:g} dc {dc:g} m")
for g in np.unique(grp):
    el = grp == g
    s = sig[el]
    lam = GS*dc/(b*s.max())
    line = f"  splay {g}: length {2e-3*sp[geom][el, 5].sum():.1f} km, normal stress {s.min()/1e6:.0f} to {s.max()/1e6:.0f} MPa, cohesive length {lam:.0f} m = {lam/hs:.1f} elements"
    if b > a:
        line += f", nucleation length (2/pi) mu' b dc/((b - a)^2 sigma) {2e-3/np.pi*GS*b*dc/((b - a)**2*s.max()):.1f} km"
    r = net[el].mean(axis=0)/np.abs(v0).max()/1e6
    print(line + f"; net stress per m of plate motion: shear {sense[el][0]*r[0]:+.3f}, normal {r[1]:+.3f} MPa")
