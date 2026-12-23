#!/usr/bin/env python3
"""run_romanet2021.sh against Figure 6 of Romanet and Ozawa (2021): slip at 10.1039 s at the 16 FD stations (or the last station record before, if
the phase ended earlier: slip then no longer changes) against their fdBIEM (fd) and qdBIEM (qd), traced (romanet2021_ref/).
usage: plot_romanet2021.py dir [dir ...]; one line per run; writes romanet2021.png into the last directory"""
import sys, os, glob, re
import numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, "..", "subduction2d"))
from plot_cascadia_cycles import read_series   # noqa: E402
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
T = 10.1039
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
for d in sys.argv[1:]:
    b = os.path.basename(d.rstrip("/")); A = abs(int(re.match(r"A(-?\d+)", b)[1])); g = np.loadtxt(d + "/geom.in"); x = (np.loadtxt(d + "/x.txt") if os.path.exists(d + "/x.txt") else g[:, 0])/1e3    # x.txt: before turning (romanet2021_deep.py)
    ref = {m: np.loadtxt(f"{here}/romanet2021_ref/fig6_A{A}_{m}.txt") for m in ("fd", "qd")}
    for m in ("fd", "qd"):
        if m == "fd":
            r = []
            for i in np.loadtxt(d + "/stations.idx", delimiter=",").astype(int):
                f = f"{d}/fd/fd_phase_1_st{i}.dat"
                if os.path.exists(f):
                    q = np.loadtxt(f, usecols=(0, 1)); r.append((x[i], np.interp(T, q[:, 0], q[:, 1])))
            if not r: continue
            r = np.array(sorted(r))
        else:
            if not os.path.exists(d + "/qd/rsf_series.bin"): continue
            t, f = read_series(d + "/qd/rsf_series.bin"); t = np.asarray(t)*3.15576e7; k = np.searchsorted(t, T); k = min(max(k, 1), len(t) - 1)
            w = (T - t[k - 1])/(t[k] - t[k - 1]); s = (1 - w)*np.asarray(f[3][k - 1], float) + w*np.asarray(f[3][k], float); r = np.c_[x, s - np.asarray(f[3][0], float)]
        p = np.interp(r[:, 0], *ref[m].T); e = r[:, 1] - p; c = (r[:, 0] > 0.5) & (r[:, 0] < 9.7)
        print(f"{b:22s} {m}: mean slip {np.trapezoid(r[:,1], r[:,0]) if hasattr(np,'trapezoid') else np.trapz(r[:,1], r[:,0]):.3f} m km, theirs {np.trapezoid(p, r[:,0]) if hasattr(np,'trapezoid') else np.trapz(p, r[:,0]):.3f}, ratio {(r[:,1].sum()/p.sum()):.4f}; 0.5-9.7 km: rms {100*np.sqrt(np.mean((e[c]/p[c])**2)):.2f} %, largest {100*(e[c]/p[c])[np.abs(e[c]/p[c]).argmax()]:+.2f} % at {r[c][np.abs(e[c]/p[c]).argmax(),0]:.1f} km")
        a = ax[int(m == "qd")]; a.plot(*ref[m].T, "k", lw=1); a.plot(*r.T, "o" if m == "fd" else "--", ms=3, label=b); a.set_title(m.upper() + " (black: Romanet and Ozawa)"); a.set_xlabel("x [km]"); a.set_ylabel("slip at 10.1 s [m]")
for a in ax: a.legend(fontsize=7)
fig.tight_layout(); fig.savefig(sys.argv[-1].rstrip("/") + "/romanet2021.png", dpi=120)
