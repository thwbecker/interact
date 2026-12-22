#!/usr/bin/env python3
"""Compare `fd_dynamic fsrup ... -fd_fsrup_out PREFIX` (dip 90) with sem_fsrup.py runs.

Definitions, the same on both sides:
  slip      full slip (both sides) at the end time T of the run; sem2dpack's last fault record
            (its output interval is a multiple of its time step, the last record is within one
            interval of T), rsf_solve's step closest to T
  potency   integral of slip over the fault 0 <= x <= Lf (trapezoid on sem2dpack's nodes,
            midpoint on the boundary elements), m^2
  t_rup     first time the slip rate exceeds 0.1 m/s; sem2dpack interpolated linearly in time
            between records, rsf_solve at the end of the step
  stations  the element centres written by fsrup (0, 1/4, 1/2, 3/4 of Lf), sem2dpack
            interpolated linearly in x between nodes
Dipping faults (sem_fsrup_dip.py: two-sided fault, output Flt05_*): the along-dip distance of a
sem2dpack node is hypot(X, Z) (the fault passes through the origin) minus the down-dip distance of the
fault top, given with --eta0 (top depth / sin(dip); 0 for a fault from the surface).
--second d: the second fault of a two-fault run (Flt07_*, its trace at X = d); PREFIX then ends in _2.
usage: cmp_fsrup.py [--eta0 m] [--second m] semdir PREFIX [PREFIX ...]
"""
import sys
import numpy as np


def read_sem(d, eta0=0.0, x0=None):
    import os
    fl = "Flt01" if os.path.exists(f"{d}/Flt01_sem2d.hdr") else "Flt05"
    if x0 is not None:
        fl = "Flt07"
    hdr = open(f"{d}/{fl}_sem2d.hdr").read().split("\n")
    nx, nd, ns = map(int, hdr[1].split()[:3])
    dt = float(hdr[1].split()[3])
    xz = np.loadtxt(f"{d}/{fl}_sem2d.hdr", skiprows=4)
    x = xz[:, 0] if fl == "Flt01" else np.hypot(xz[:, 0] - (x0 or 0.0), xz[:, 1]) - eta0
    raw = np.fromfile(f"{d}/{fl}_sem2d.dat", dtype=np.float32)
    rec = nx + 2
    nrec = len(raw)//rec
    raw = raw[:nrec*rec].reshape(nrec, rec)[:, 1:nx + 1]
    nt = nrec//nd
    f = raw[:nt*nd].reshape(nt, nd, nx).astype(float)
    t = np.arange(nt)*dt
    o = np.argsort(x)                   # increasing along dip (two-sided output starts at the deep end)
    return x[o], t, f[:, :, o]            # f[:, 0] slip, 1 slip rate, 2 shear stress change?, 3 normal, 4 friction


def trup_sem(t, V, thr=0.1):
    out = np.full(V.shape[1], -1.0)
    for j in range(V.shape[1]):
        k = np.argmax(np.abs(V[:, j]) > thr)
        if abs(V[k, j]) > thr and k > 0:
            v0, v1 = abs(V[k - 1, j]), abs(V[k, j])
            out[j] = t[k - 1] + (thr - v0)/(v1 - v0)*(t[k] - t[k - 1])
    return out


args = sys.argv[1:]
eta0 = 0.0
if args[0] == "--eta0":
    eta0 = float(args[1])
    args = args[2:]
x0 = None
if args[0] == "--second":
    x0 = float(args[1])
    args = args[2:]
semdir = args[0]
xs, ts, fs = read_sem(semdir, eta0, x0)
slip_s = np.abs(fs[-1, 0])
V_s = fs[:, 1]
tr_s = trup_sem(ts, V_s)
for pre in args[1:]:
    a = np.loadtxt(f"{pre}_slip.dat")
    xe, slip_e, tr_e = a[:, 0], np.abs(a[:, 1]), a[:, 2]
    hf = xe[1] - xe[0]
    Lf = xe[-1] + hf/2
    inside = (xs >= -1e-6) & (xs <= Lf + 1e-6)
    xi, si = xs[inside], slip_s[inside]
    pot_s = np.trapezoid(si, xi)
    pot_e = np.sum(slip_e)*hf
    s_at = np.interp(xe, xi, si)
    t_at = np.interp(xe, xs, tr_s)
    st = np.loadtxt(f"{pre}_st.dat")
    print(f"== {pre} against {semdir} (sem2dpack T {ts[-1]:.3f} s, fd T {st[-1, 0]:.3f} s)")
    print(f"   potency  fd {pot_e:.1f} m^2   sem {pot_s:.1f} m^2   ratio {pot_e/pot_s:.4f}")
    r = slip_e/np.maximum(s_at, 1e-9)
    mid = (xe > 0.1*Lf) & (xe < 0.9*Lf)
    print(f"   slip ratio fd/sem on 0.1-0.9 Lf: mean {r[mid].mean():.4f} min {r[mid].min():.4f}"
          f" (x {xe[mid][np.argmin(r[mid])]/1e3:.2f} km) max {r[mid].max():.4f}"
          f" (x {xe[mid][np.argmax(r[mid])]/1e3:.2f} km)")
    ok = (tr_e > 0) & (t_at > 0)
    dtr = tr_e[ok] - t_at[ok]
    print(f"   t_rup fd - sem: median {np.median(dtr)*1e3:+.1f} ms, range {dtr.min()*1e3:+.1f}"
          f" to {dtr.max()*1e3:+.1f} ms")
    print("   x [km]   slip fd / sem [m]     t_rup fd / sem [s]   peak V fd / sem [m/s]")
    hd = open(f"{pre}_st.dat").readline().split()
    xst = [float(v) for v in hd[hd.index("distances") + 1:hd.index("distances") + 5]]
    for k, xk in enumerate(xst):
        j = int(np.argmin(np.abs(xe - xk)))
        vs = np.array([np.interp(xk, xs, V_s[i]) for i in range(len(ts))])
        print(f"   {xk/1e3:6.3f}   {slip_e[j]:7.3f} / {np.interp(xk, xi, si):7.3f}"
              f"     {tr_e[j]:7.3f} / {np.interp(xk, xs, tr_s):7.3f}"
              f"     {np.abs(st[:, 2 + 4*k]).max():7.2f} / {np.abs(vs).max():7.2f}")
    print("   profile (every Lf/15): x [km], slip fd, slip sem, ratio")
    for xk in np.linspace(hf/2, Lf - hf/2, 16):
        j = int(np.argmin(np.abs(xe - xk)))
        print(f"     {xe[j]/1e3:6.2f}  {slip_e[j]:7.3f}  {s_at[j]:7.3f}  {r[j]:.4f}")
