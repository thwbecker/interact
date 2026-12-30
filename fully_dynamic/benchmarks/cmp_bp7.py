#!/usr/bin/env python3
"""Events of run_bp7.sh runs against the series uploaded to the SEAS platform (bp7-fd-a, Binhao Wang's spectral code, Dc 0.53 mm, copies 5120 m apart with 10 m cells and
2560 m apart with 5 m; fetched with papers/scec_get.py into papers/bp7_fd_a, not under git). For each event the onset (largest slip rate above 1e-3 m/s), its peak slip
rate and the slip at the centre and at (100 m, 100 m) between the middles of the times before and after it.
Usage: cmp_bp7.py run_directory ...      (from the repository root)"""
import glob
import os
import sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "subduction2d"))
from plot_cascadia_cycles import read_series   # noqa: E402
YR = 3.15576e7
REF = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "papers", "bp7_fd_a")


def table(fn):
    r = []
    for l in open(fn, errors="replace"):
        try:
            r.append([float(q) for q in l.split()])
        except ValueError:
            pass
    n = max(len(q) for q in r)
    return np.array([q for q in r if len(q) == n])


def onsets(t, lv, gap=0.02):
    """onset times (yr) and peak log10 V of the events; crossings within gap yr are one event"""
    ev = []
    up = np.where((lv[1:] > -3.0) & (lv[:-1] <= -3.0))[0] + 1
    if lv[0] > -3.0:
        up = np.r_[0, up]
    for k in up:
        if not ev or t[k] - ev[-1][0] > gap:
            ev.append([t[k], lv[(t >= t[k]) & (t < t[k] + gap)].max()])
    return np.array(ev)


def slips(te, t, s):
    """slip over each event: from the middle of the time before to the middle of the time after it"""
    m = np.r_[t[0], 0.5*(te[1:] + te[:-1]), t[-1]]
    return np.diff(np.interp(m, t, s))


def show(name, ev, sc, sq):
    dt = np.diff(ev[:, 0])
    print(f"{name}: {len(ev)} events, last onset {ev[-1, 0]:.3f} yr; interval, mean of the last 5: {dt[-5:].mean():.4f} yr")
    print("   onset [yr]     ", " ".join(f"{q:7.3f}" for q in ev[:, 0]))
    print("   peak V [m/s]   ", " ".join(f"{10**q:7.3f}" for q in ev[:, 1]))
    print("   slip, centre [mm]    ", " ".join(f"{1e3*q:6.2f}" for q in sc[:-1]))
    print("   slip, (100,100) [mm] ", " ".join(f"{1e3*q:6.2f}" for q in sq[:-1]))


for u, d in (("bwang.3", "reference, 10 m"), ("bwang.4", "reference, 5 m")):
    g = table(f"{REF}/bp7-fd-a_{u}_global.dat")
    ev = onsets(g[:, 0]/YR, g[:, 1])
    a, b = (table(f"{REF}/bp7-fd-a_{u}_fltststrk+{p}.dat") for p in ("000dp+000", "100dp+100"))
    show(d, ev, slips(ev[:, 0], a[:, 0]/YR, a[:, 1]), slips(ev[:, 0], b[:, 0]/YR, b[:, 1]))
for d in sys.argv[1:]:
    t, f = read_series(os.path.join(d, "rsf_series.bin"))
    n = int(round(np.sqrt(f[3].shape[1])))
    dx = 800.0/n
    on = []
    for l in open(os.path.join(d, "rsf_events.dat")):
        w = l.split()
        if l[0] != "#" and w[2] == "1" and (not on or float(w[1]) - on[-1] > 0.02):
            on.append(float(w[1]))
    if not on or on[0] > 0.02:
        on = [0.0] + on                                     # event 1 is under way at the start
    pk = {}
    for l in open(os.path.join(d, "run.log")):               # peak slip rates of the dynamic phases
        if "3-D phase" in l and "peak slip rate" in l:
            pk[float(l.split(": t ")[1].split()[0])] = float(l.split("peak slip rate ")[1].split()[0])
    lv = f[0].max(axis=1)
    ev = np.array([[o, max([np.log10(v) for q, v in pk.items() if abs(q - o) < 0.02] + [lv[abs(t - o) < 0.02].max() if (abs(t - o) < 0.02).any() else -9.0])] for o in on])
    k = int(round(100.0/dx))

    def at(k, d=dx):
        """slip at (k d, k d) from the centre: mean of the four cells around the point"""
        i = [n//2 + k - 1, n//2 + k]
        return np.mean([f[3][:, n*q + p] for p in i for q in i], axis=0)
    t0 = np.r_[-1e-9, t]                                      # no slip at the start; the first record can come after event 1
    show(d, ev, slips(ev[:, 0], t0, np.r_[0.0, at(0)]), slips(ev[:, 0], t0, np.r_[0.0, at(k)]))
