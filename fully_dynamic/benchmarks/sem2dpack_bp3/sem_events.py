#!/usr/bin/env python3
"""Events of a sem2dpack cycle run (fault output Flt05_*): onset (max slip rate over the fault first
above 1e-3 m/s after a period below it), time since the previous onset, mean slip over the
frictional fault (x <= Wf), moment per unit length mu * sum(slip ds), and peak slip rate.
Slip and slip rate in the output are full fault values (checked: slip = Vp t at the locked end).
usage: sem_events.py rundir [Wf_m]"""
import sys
import numpy as np
d = sys.argv[1]
Wf = float(sys.argv[2]) if len(sys.argv) > 2 else 40e3
MU = 3.2038e10
hdr = open(f"{d}/Flt05_sem2d.hdr").read().split("\n")
nx, nd = map(int, hdr[1].split())
x = np.loadtxt(f"{d}/Flt05_sem2d.hdr", skiprows=4)
x = np.hypot(x[:, 0], x[:, 1])                # distance down dip
raw = np.fromfile(f"{d}/Flt05_sem2d.dat", dtype=np.float32)
rec = nx + 2
nrec = len(raw)//rec
raw = raw[:nrec*rec].reshape(nrec, rec)[:, 1:nx + 1]
nt = nrec//nd
f = raw[:nt*nd].reshape(nt, nd, nx)
ti = np.loadtxt(f"{d}/Flt05_time_sem2d.tab", usecols=(2,))[:nt]
t = ti/3.15576e7
slip, V = f[:, 0, :], f[:, 1, :]
w = np.gradient(x)                          # nodal weights (trapezoid-like on the GLL nodes)
inside = x <= Wf + 1e-6
vmax = np.abs(V[:, inside]).max(axis=1)
hi = vmax >= 1e-3
ev = []
k = 0
while k < nt:
    if hi[k]:
        k0 = k
        while k < nt and (hi[k] or (k + 1 < nt and hi[k + 1])):
            k += 1
        ev.append((max(k0 - 1, 0), min(k, nt - 1)))
    k += 1
# merge onsets within a year of the previous end
merged = []
for e in ev:
    if merged and t[e[0]] - t[merged[-1][1]] < 1.0:
        merged[-1] = (merged[-1][0], e[1])
    else:
        merged.append(e)
print(f"{d}: {nt} output records to {t[-1]:.2f} yr, {nx} fault nodes to {x.max()/1e3:.1f} km")
print("  onset [yr]  since previous [yr]  mean slip 0-Wf [m]  log10 M0' [N]  peak V [m/s]")
prev = None
for (k0, k1) in merged:
    on = t[k0 + 1] if k0 + 1 < nt else t[k0]
    dsl = slip[k1, inside] - slip[k0, inside]
    m0 = MU*float(np.sum(dsl*w[inside]))
    print(f"  {on:9.3f}   {on - prev if prev is not None else float('nan'):9.2f}   {np.sum(dsl*w[inside])/np.sum(w[inside]):8.4f}"
          f"   {np.log10(max(m0, 1.0)):7.3f}   {vmax[k0:k1 + 1].max():7.3f}")
    prev = on
