#!/usr/bin/env python3
"""Thomas et al. (2014) set-up: rsf_solve FD (run_thomas2014.sh) against sem2dpack (mk_sem_thomas.py), event by event, the same
definitions for all: an event is the time with max slip rate above 1 mm/s, gaps up to 1 yr included; slip and stress drop from the last record at least
1 h before onset to the first at least 1 yr after its end (or before the next event), averaged over 40 to 200 km; crossing as in
plot_thomas2014.py; start: position of the largest slip rate at onset (sem2dpack), of the largest one in the last record before (rsf_solve).
Peak slip rate: rsf_solve from the phases in run.log, sem2dpack from its records every 0.2 s (a lower bound).
usage: cmp_sem_thomas.py dir [dir ...]   rsf_solve run directories (with fd/ or qd/) end in /fd or /qd; sem2dpack directories hold Flt05_*"""
import sys, os
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(here, ".."), os.path.join(here, "..", "..", "subduction2d")]
from plot_cascadia_cycles import read_series          # noqa: E402
from plot_thomas2014 import phase_peaks, crossing     # noqa: E402
YR = 3.15576e7


def load_sem(d):
    h = open(f"{d}/Flt05_sem2d.hdr").read().split("\n")
    nx, nd = map(int, h[1].split())
    x = np.loadtxt(f"{d}/Flt05_sem2d.hdr", skiprows=4)[:, 0]/1e3
    raw = np.memmap(f"{d}/Flt05_sem2d.dat", dtype=np.float32, mode="r")
    nt = len(raw)//((nx + 2)*nd)
    f = raw[:nt*nd*(nx + 2)].reshape(nt, nd, nx + 2)
    t = np.loadtxt(f"{d}/Flt05_time_sem2d.tab", usecols=(2,))/YR
    nt = min(nt, len(t))
    u = np.r_[True, np.diff(x) > 1e-9] & (x > 0) & (x < 240)              # element boundary nodes once
    j = np.flatnonzero(u) + 1
    x = x[u]
    vm, i = np.empty(nt), np.empty(nt, int)
    for k in range(0, nt, 2000):
        v = np.abs(f[k:k + 2000, 1][:, j]); i[k:k + 2000] = v.argmax(1)[:nt - k]; vm[k:k + 2000] = v.max(1)[:nt - k]
    tau0 = np.where(x < 112.5, 28.5, np.where(x < 127.5, 28.2, 28.8))
    return dict(x=x, w=np.gradient(x), t=t[:nt], v=vm, i=i, slip=lambda k: f[k, 0, j].astype(float), tau=lambda k: tau0 + f[k, 2, j]/1e6, pk=None)


def load_rsf(d):
    g = np.loadtxt(os.path.join(d, "..", "geom.in"))
    x = (-g[:, 1] - 10e3)/1e3 if np.ptp(g[:, 1]) > 0 else g[:, 0]/1e3
    t, f = read_series(os.path.join(d, "rsf_series.bin"))
    vm = np.array([f[0][k].max() for k in range(len(t))]); i = np.array([f[0][k].argmax() for k in range(len(t))])
    return dict(x=x, w=np.ones(len(x)), t=np.asarray(t), v=10.0**vm, i=i, slip=lambda k: np.asarray(f[3][k], float), tau=lambda k: np.asarray(f[1][k], float), pk=phase_peaks(d))


def table(r):
    x, t, m = r["x"], r["t"], (r["x"] >= 40) & (r["x"] <= 200)
    w = r["w"][m]/r["w"][m].sum()
    on = np.flatnonzero(r["v"] >= 1e-3)
    ends = np.array([p[0] for p in r["pk"]]) if r["pk"] else np.array([])
    tt = np.sort(np.r_[t[on], ends])                 # an FD phase leaves no record above 1 mm/s inside it
    ev = []
    for a in tt:
        if ev and a - ev[-1][1] < 1.0: ev[-1][1] = a
        else: ev.append([a, a])
    out = []
    for n, (a, b) in enumerate(ev):
        k0 = max(np.searchsorted(t, a - 1.1e-4) - 1, 0)
        k1 = min(np.searchsorted(t, b + 1.0), len(t) - 1)
        if n + 1 < len(ev): k1 = min(k1, max(np.searchsorted(t, ev[n + 1][0] - 1.1e-4) - 1, k0))
        ds = r["slip"](k1) - r["slip"](k0); T0, T1 = r["tau"](k0), r["tau"](k1)
        if r["pk"]: pk = max([p[1] for p in r["pk"] if a - .01 <= p[0] <= b + .01] or [0])
        else: pk = r["v"][(t >= a) & (t <= b)].max()
        ko = min(np.searchsorted(t, a), len(t) - 1) if not r["pk"] else k0
        c = crossing(x, ds)
        out.append((a, x[r["i"][ko]], w@ds[m], w@T0[m], w@(T0 - T1)[m], pk, c[0], c[1], (b - a)*YR))
    return out


if __name__ == "__main__":
    for d in sys.argv[1:]:
        r = load_sem(d) if os.path.exists(d + "/Flt05_sem2d.dat") else load_rsf(d)
        e = table(r); big = [q for q in e if q[2] >= 0.5]
        print(f"{d}: {len(e)} events to {r['t'][-1]:.1f} yr, {len(big)} with mean slip of at least 0.5 m:")
        print("   onset [yr]  start [km]  slip [m]  stress before / drop [MPa]  peak V [m/s]  whole segments, crossed")
        for q in big: print(f"   {q[0]:9.3f}   {q[1]:6.1f}   {q[2]:7.3f}   {q[3]:6.3f} / {q[4]:.3f}   {q[5]:6.2f}   {q[6]} {'x' if q[7] else '-'}")
