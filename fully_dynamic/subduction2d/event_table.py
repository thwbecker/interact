#!/usr/bin/env python3
"""Table of the events of 2-D subduction runs (QD or FD), one line per event, from rsf_series.bin, rsf_events.dat and, for FD,
fd_phase_<n>_slip.dat:

  time                       yr; runs that start from the state of another one (start_state.py) have its time in casedir/t0.txt
  slip                       mean slip of each fault in the event [m], thrust positive (splays that dip the other way have the
                             opposite sign in the run); faults in the order of their group number, 0 is the megathrust
  start                      depth [km] of the fastest element when the slip rate first passes 1e-6 m/s
  tau/sigma                  mean shear over normal stress of each splay 10 yr before the event
  root rate (FD phases)      mean of the peak slip rate [m/s] on the megathrust within 3 km of the root of each splay

usage: event_table.py casedir/run [casedir/run ...]"""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_cascadia_cycles import read_series, read_geometry, events   # noqa: E402


def thrust_sign(cdir, grp):
    """+1 or -1 per element, so that slip and shear stress times it are positive for thrust"""
    tau = np.loadtxt(os.path.join(cdir, "geom", "rsf_ic.in"))[:, 0]
    sign = np.ones(len(grp))
    for g in np.unique(grp):
        sign[grp == g] = np.sign(tau[grp == g].sum())
    return sign


def start_depth(t, rate, depth, k):
    """depth of the fastest element when the event of record k first passed 1e-6 m/s"""
    while k > 0 and rate[k-1].max() > -6:
        k -= 1
    return depth[np.argmax(rate[k])]


def root_rates(run, n, x, depth, grp):
    """mean peak slip rate on the megathrust within 3 km of the deep end of each splay, in phase n; None without such a phase"""
    fn = os.path.join(run, "fd_phase_%d_slip.dat" % n)
    if not os.path.exists(fn):
        return None
    a = np.loadtxt(fn)
    peak = np.zeros(len(grp))
    peak[a[:, 1].astype(int)] = a[:, 5]
    out = []
    for g in np.unique(grp[grp > 0]):
        el = np.where(grp == g)[0]
        r = el[np.argmax(depth[el])]
        near = (grp == 0) & (np.hypot(x - x[r], depth - depth[r]) < 3.0)
        out.append(peak[near].mean())
    return out


def main():
    for run in sys.argv[1:]:
        run = run.rstrip("/")
        cdir = os.path.dirname(run)
        if not os.path.exists(run + "/rsf_series.bin"):
            print(run, "no output yet")
            continue
        x, y, grp, _ = read_geometry(cdir + "/geom")
        x, depth = np.asarray(x)/1e3, abs(np.asarray(y))/1e3
        sign = thrust_sign(cdir, grp)
        t, f = read_series(run + "/rsf_series.bin")
        offset = float(open(cdir + "/t0.txt").read()) if os.path.exists(cdir + "/t0.txt") else 0.0
        groups = np.unique(grp)
        phases = [float(w[w.index("t") + 1]) for w in (q.split() for q in open(run + "/run.log") if "rsf_fd: phase" in q and "steps over" in q)]
        print("%s to %.1f yr" % (run, t[-1] + offset))
        for i, j, te in events(run, t):
            slip = (f[3][j] - f[3][i])*sign
            line = "  %9.2f  slip" % (te + offset) + "".join(" %8.4f" % slip[grp == g].mean() for g in groups)
            line += "  start %4.1f" % start_depth(t, f[0], depth, i)
            if len(groups) > 1:
                k = max(int(np.searchsorted(t, te - 10.0)) - 1, 0)
                line += "  tau/sigma" + "".join(" %.2f" % (f[1][k]*sign/f[4][k])[grp == g].mean() for g in groups[1:])
                n = [q for q, tp in enumerate(phases) if abs(tp - te) < 1e-3]
                rates = root_rates(run, n[0] + 1, x, depth, grp) if n else None
                if rates:
                    line += "  root rate" + "".join(" %.1f" % r for r in rates)
            print(line)


if __name__ == "__main__":
    main()
