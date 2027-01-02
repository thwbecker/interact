#!/usr/bin/env python3
"""Input files for a run that starts from the state of a finished 2-D run at some time: to compare QD and FD, element sizes or
geometries for one event from one state. (To continue the same run, use the checkpoint instead, which is exact: run_case.sh.)

usage: start_state.py casedir/run t0_yr newcase=geomdir [newcase=geomdir ...] [--splays casedir/run t_yr]
  state     shear and normal stress and slip rate of the last record of rsf_series.bin at or before t0; the state variable follows
            from them in rsf_solve. Single precision, so the new run is close to the old one, not identical
  newcase   new directory; newcase/geom is a copy of geomdir with the state in rsf_ic.in and rsf_sigma.in, newcase/t0.txt the time.
            The faults of geomdir may have other elements: averages over the elements along each fault, by relative length
  --splays  take the state of all faults but the megathrust (group 0) from another run or time"""
import argparse
import glob
import os
import shutil
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_cascadia_cycles import read_series   # noqa: E402


def read_geom(d):
    return np.loadtxt(sorted(glob.glob(os.path.join(d, "geom_*.in")))[0])


def read_state(run, t0):
    """geometry, time and the fields tau [Pa], sigma [Pa], log10 |V| of the last record at or before t0"""
    t, f = read_series(run + "/rsf_series.bin")
    i = max(int(np.searchsorted(t, t0, side="right")) - 1, 0)
    print("%s: record at %.4f yr, largest slip rate 10^%.2f m/s" % (run, t[i], f[0][i].max()))
    return read_geom(os.path.join(os.path.dirname(run), "geom")), t[i], [f[1][i].astype(float)*1e6, f[4][i].astype(float)*1e6, f[0][i].astype(float)]


def to_elements(old, new, field):
    """average of a field over each new element, fault by fault along their length"""
    out = np.zeros(len(new))
    for g in np.unique(new[:, 7]):
        a, b = old[:, 7] == g, new[:, 7] == g
        if not a.any():
            sys.exit("start_state.py: no fault %d in the old run" % g)
        sa = np.r_[0, np.cumsum(2*old[a, 5])]
        sb = np.r_[0, np.cumsum(2*new[b, 5])]
        sb *= sa[-1]/sb[-1]
        out[b] = np.diff(np.interp(sb, sa, np.r_[0, np.cumsum(field[a]*2*old[a, 5])]))/np.diff(sb)
    return out


p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("run")
p.add_argument("t0", type=float)
p.add_argument("new", nargs="+")
p.add_argument("--splays", nargs=2, metavar=("RUN", "T"))
o = p.parse_args()
old, t, state = read_state(o.run.rstrip("/"), o.t0)
t0file = os.path.join(os.path.dirname(o.run.rstrip("/")), "t0.txt")
offset = float(open(t0file).read()) if os.path.exists(t0file) else 0.0
if o.splays:
    old2, _, state2 = read_state(o.splays[0].rstrip("/"), float(o.splays[1]))
for q in o.new:
    dst, gdir = q.split("=")
    if os.path.exists(dst):
        sys.exit("start_state.py: %s exists" % dst)
    shutil.copytree(gdir, dst + "/geom")
    new = read_geom(dst + "/geom")
    tau, sigma, rate = (to_elements(old, new, v) for v in state)
    if o.splays:
        el = new[:, 7] > 0
        for v, w in zip((tau, sigma, rate), state2):
            v[el] = to_elements(old2, new, w)[el]
    np.savetxt(dst + "/geom/rsf_ic.in", np.c_[tau, np.sign(tau)*10**rate], fmt="%.12e")
    np.savetxt(dst + "/geom/rsf_sigma.in", sigma, fmt="%.12e")
    open(dst + "/t0.txt", "w").write("%.6f\n" % (t + offset))
    print("%s: %d elements, tau %.1f to %.1f, sigma %.1f to %.1f MPa" % (dst, len(new), tau.min()/1e6, tau.max()/1e6, sigma.min()/1e6, sigma.max()/1e6))
