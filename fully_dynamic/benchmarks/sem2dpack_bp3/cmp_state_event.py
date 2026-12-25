#!/usr/bin/env python3
"""Event started from a given state (mk_state_event.py): slip at the rsf_solve stations against sem2dpack, slip from max V = 1e-3 m/s on, times from the first max V >= 0.1 m/s of each run.
usage: cmp_state_event.py statedir [times_s "10,20,30,40"]   (all rsf_*/ and sem_*/ below statedir; rsf slip: fd_phase_1_st<i>.dat; sem2dpack after
its last record, the end of its dynamic phase at max V 2e-3 m/s: that record)"""
import sys, os, glob
import numpy as np
d = sys.argv[1]
T = [float(x) for x in (sys.argv[2] if len(sys.argv) > 2 else "10,20,30,40").split(",")]
g = np.loadtxt(d + "/geom.in"); x = np.hypot(g[:, 0], g[:, 1])
sd = np.abs(g[0, 1])/x[0]
st = [(l.split()[0], int(l.split()[1])) for l in open(d + "/stations.in")]
st = [s for s in st if x[s[1]] < 21e3]
def rsf(r):
    a = {i: np.loadtxt("%s/fd_phase_1_st%d.dat" % (r, i)) for _, i in st}
    b = a[st[0][1]]; t0 = np.interp(-1, np.log10(np.maximum.accumulate(b[:, 4])), b[:, 0])
    return np.array([[np.interp(t0 + t, a[i][:, 0], np.abs(a[i][:, 1])) if t0 + t <= a[i][-1, 0] else np.nan for _, i in st] for t in T]), [np.abs(a[i][:, 2]).max() for _, i in st]
def sem(r):
    h = open(r + "/Flt05_sem2d.hdr").read().split("\n"); nx, nd = map(int, h[1].split()); nm = [n.strip() for n in h[2].split(":")]
    c = np.loadtxt(r + "/Flt05_sem2d.hdr", skiprows=4); xs = np.abs(c[:, 1])/sd; o = np.argsort(xs)
    w = np.fromfile(r + "/Flt05_sem2d.dat", dtype=np.float32); n = len(w)//((nx + 2)*nd); f = w[:n*nd*(nx + 2)].reshape(n, nd, nx + 2)[:, :, 1:-1]
    t = np.array([float(l.split()[2]) for l in open(r + "/Flt05_time_sem2d.tab")])[:n]; f = f[:len(t)]
    v = np.abs(f[:, nm.index("Slip_Rate")]); s = np.abs(f[:, nm.index("Slip")]); fr = xs < 39.9e3
    m = v[:, fr].max(1); k = np.argmax(m >= .1); t0 = np.interp(.1, m[k - 1:k + 1], t[k - 1:k + 1])
    s = np.abs(f[:, nm.index("Slip")] - f[np.argmax(m >= 1e-3), nm.index("Slip")])     # from max V = 1e-3 m/s on, the start of the phase of rsf_solve
    q = np.array([[np.interp(x[i], xs[o], s[j][o]) for _, i in st] for j in range(len(t))])
    vq = [np.interp(x[i], xs[o], v.max(0)[o]) for _, i in st]
    return np.array([[np.interp(t0 + y, t, q[:, j]) for j in range(len(st))] for y in T]), vq
print("%-22s" % "station, km" + " ".join("%6.1f" % (x[i]/1e3) for _, i in st))
for r in sorted(glob.glob(d + "/rsf_*/")) + sorted(glob.glob(d + "/sem_*/")):
    try: s, v = (rsf if "/rsf_" in r else sem)(r)
    except (OSError, IndexError, ValueError) as e: print(r, "not readable:", e); continue
    n = os.path.basename(r[:-1])
    for t, y in zip(T, s): print("%-14s %4.0f s " % (n, t) + " ".join("%6.3f" % z for z in y))
    print("%-14s peak V " % n + " ".join("%6.2f" % z for z in v))
