#!/usr/bin/env python3
"""QD against FD for the runs of run_orient2d.sh (and any run directory with geom.in, qd/ and fd/
with rsf_series.bin): number of events, mean time between events and mean moment per unit length
after the first --skip events (spin-up), peak slip rate, and the FD/QD ratios.

Usage: orient2d_summary.py dir [dir ...] [--skip 2] [--merge_yr 1]
Events: max slip rate above 1e-3 m/s (rsf_events.dat), onsets within merge_yr of the previous
arrest merged; slip from the series records before onset and after arrest; peak slip rate: QD the
largest series record, FD the largest phase peak (run.log) within the event. Moment
M0' = mu sum(slip ds) over all elements (mu = 3.2038e10).
"""
import argparse
import os
import re
import sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "subduction2d"))
from plot_cascadia_cycles import read_series, events   # noqa: E402

MU = 3.2038e10


def phase_peaks(rundir):
    out = []
    fn = os.path.join(rundir, "run.log")
    if os.path.exists(fn):
        for line in open(fn):
            m = re.search(r"rsf_fd: phase \d+: t ([0-9.]+) yr.*peak slip rate ([0-9.]+) m/s", line)
            if m:
                out.append((float(m.group(1)), float(m.group(2))))
    return out


def run_stats(d, ds, skip, merge_yr):
    if not os.path.exists(os.path.join(d, "rsf_series.bin")):
        return None
    t, f = read_series(os.path.join(d, "rsf_series.bin"))
    ev = events(d, t, merge_s=merge_yr*3.15576e7)
    pk = phase_peaks(d)
    on, m0, vp = [], [], []
    for (k0, k1, te) in ev:
        on.append(te)
        m0.append(MU*abs(float(np.sum((f[3][k1] - f[3][k0])*ds))))
        if pk:
            inside = [q[1] for q in pk if te - 1e-6 <= q[0] <= t[k1] + 1e-6]
            vp.append(max(inside) if inside else float("nan"))
        else:
            vp.append(float(10**f[0][k0:k1 + 1].max()))
    on = np.array(on)
    dt = np.diff(on)[skip - 1:] if len(on) > skip else np.array([])
    return dict(n=len(on), dt=float(np.mean(dt)) if len(dt) else float("nan"),
                dtsd=float(np.std(dt)) if len(dt) else float("nan"),
                m0=float(np.log10(np.mean(m0[skip:]))) if len(m0) > skip else float("nan"),
                vp=float(np.nanmax(vp[skip:])) if len(vp) > skip else float("nan"), t_end=float(t[-1]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dirs", nargs="+")
    ap.add_argument("--skip", type=int, default=2)
    ap.add_argument("--merge_yr", type=float, default=1.0)
    a = ap.parse_args()
    print(f"events after the first {a.skip} (spin-up); dt: mean (std) time between events; M0': log10 of the mean")
    print(f"{'case':28s} {'QD n':>5s} {'QD dt':>13s} {'QD M0':>6s} {'QD Vpk':>7s} | {'FD n':>5s} {'FD dt':>13s} "
          f"{'FD M0':>6s} {'FD Vpk':>7s} | {'dt FD/QD':>8s} {'M0 FD/QD':>8s}")
    for d in a.dirs:
        g = np.loadtxt(os.path.join(d, "geom.in"))
        ds = 2.0*g[:, 5]
        q = run_stats(os.path.join(d, "qd"), ds, a.skip, a.merge_yr)
        fd = run_stats(os.path.join(d, "fd"), ds, a.skip, a.merge_yr)
        if q is None or fd is None:
            print(f"{d:28s} series missing")
            continue
        print(f"{os.path.basename(d.rstrip('/')):28s} {q['n']:5d} {q['dt']:7.1f} ({q['dtsd']:4.1f}) {q['m0']:6.2f} {q['vp']:7.2f} | "
              f"{fd['n']:5d} {fd['dt']:7.1f} ({fd['dtsd']:4.1f}) {fd['m0']:6.2f} {fd['vp']:7.2f} | "
              f"{fd['dt']/q['dt']:8.3f} {10**(fd['m0'] - q['m0']):8.3f}")


if __name__ == "__main__":
    main()
