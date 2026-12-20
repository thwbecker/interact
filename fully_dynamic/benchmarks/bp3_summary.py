#!/usr/bin/env python3
"""Events of a run_bp3.sh run (QD and FD) against the BP3-QD results of Erickson et al. (2023, BSSA
113, 499-523), with the paper's long-term metrics: time between events and event moment.

Usage: bp3_summary.py fd_checks/bp3/bp3_<sense>_<dip>_dz<dz>[_<tag>] [--runs qd fd]
For each run: event onsets (max slip rate above 1e-3 m/s, from rsf_events.dat, onsets within
--merge_yr (default 1 yr) of the previous arrest merged, so that sub-events and the short FD phases
of one earthquake count once), the time between events, the moment per unit length along strike
M0' = integral over 0..Wf of mu (slip after - slip before) d xd (from the series records before the
onset and after the arrest; the paper's definition), the peak slip rate (QD: largest series record;
FD: the largest peak of the phases within the event, from run.log), and the repeating pattern of the last events. The paper's values
(its Figure 8 and text; codes at 12.5 to 200 m): 90 degrees one characteristic event about every
90 yr; 60 degrees thrust four characteristic events with times between them of about 60, 87, 90,
95 yr; 30 degrees thrust two, about 65 and 80 yr; event moments log10(M0') about 15. The normal
faulting cases are in its supplement (60 degrees normal: one characteristic event, from its
Figure 15 discussion). BP3-FD was not compared there.
"""
import argparse
import os
import re
import sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "subduction2d"))
from plot_cascadia_cycles import read_series, events   # noqa: E402

MU = 3.2038e10
PAPER = {(90, "thrust"): "one characteristic event, about 90 yr",
         (60, "thrust"): "four characteristic events, about 60, 87, 90, 95 yr",
         (30, "thrust"): "two characteristic events, about 65 and 80 yr",
         (60, "normal"): "one characteristic event (interval in the paper's supplement)",
         (90, "normal"): "the mirror image of 90 degrees thrust"}


def phase_peaks(rundir):
    out = []
    fn = os.path.join(rundir, "run.log")
    if os.path.exists(fn):
        for line in open(fn):
            m = re.search(r"rsf_fd: phase \d+: t ([0-9.]+) yr.*peak slip rate ([0-9.]+) m/s", line)
            if m:
                out.append((float(m.group(1)), float(m.group(2))))
    return out


def pattern(dt, maxp=6, tol=0.02):
    """the shortest period p (in events) with which the last intervals repeat within tol (relative)"""
    dt = np.asarray(dt)
    for p in range(1, maxp + 1):
        if len(dt) < 3*p:
            break
        last = dt[-2*p:]
        if np.all(np.abs(last[:p] - last[p:]) <= tol*last[p:]):
            return p, dt[-p:]
    return None, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--runs", nargs="*", default=["qd", "fd"])
    ap.add_argument("--merge_yr", type=float, default=1.0,
                    help="an onset within this time of the previous arrest belongs to the same event (default 1 yr)")
    a = ap.parse_args()
    m = re.search(r"bp3_(thrust|normal)_(\d+)_dz", os.path.basename(os.path.abspath(a.outdir)))
    case = (int(m.group(2)), m.group(1)) if m else None
    g = np.loadtxt(os.path.join(a.outdir, "geom.in"))
    ds = 2.0*g[:, 5]                                # element lengths down dip
    print(f"{a.outdir}: {len(ds)} elements of {ds[0]:.0f} m")
    if case in PAPER:
        print(f"Erickson et al. (2023), BP3-QD {case[0]} degrees {case[1]}: {PAPER[case]}")
    for r in a.runs:
        d = os.path.join(a.outdir, r)
        if not os.path.exists(os.path.join(d, "rsf_events.dat")):
            continue
        have_series = os.path.exists(os.path.join(d, "rsf_series.bin"))
        if have_series:
            t, f = read_series(os.path.join(d, "rsf_series.bin"))
            ev = events(d, t, merge_s=a.merge_yr*3.15576e7)
            on = [e[2] for e in ev]
        else:
            ev = None
            on = []
            last = None
            for line in open(os.path.join(d, "rsf_events.dat")):
                w = line.split()
                if w and not w[0].startswith("#") and int(float(w[2])) == 1:
                    if last is None or float(w[1]) - last > a.merge_yr:
                        on.append(float(w[1]))
                    last = float(w[1])
        pk = phase_peaks(d)
        print(f"\n{r.upper()}: {len(on)} events")
        print("  onset [yr]  time since previous [yr]  log10 M0' [N]  peak V [m/s]")
        dts = []
        for i, te in enumerate(on):
            dt = te - on[i - 1] if i > 0 else float("nan")
            if i > 0:
                dts.append(dt)
            lm = float("nan")
            vmax = float("nan")
            if ev is not None:
                k0, k1, _ = ev[i]
                dsl = f[3][k1] - f[3][k0]
                lm = np.log10(max(abs(MU*float(np.sum(dsl*ds))), 1.0))
                vmax = float(10**f[0][k0:k1 + 1].max())
            if r == "fd" and pk:
                t1 = t[ev[i][1]] if ev is not None else te + a.merge_yr
                inside = [q[1] for q in pk if te - 1e-6 <= q[0] <= t1 + 1e-6]
                vmax = max(inside) if inside else float("nan")
            print(f"  {te:9.3f}   {dt:9.2f}   {lm:7.3f}   {vmax:8.3f}")
        p, cyc = pattern(dts)
        if p:
            print(f"  repeating pattern of {p} event(s): times between events {', '.join(f'{x:.1f}' for x in cyc)} yr "
                  f"(mean {np.mean(cyc):.1f} yr)")
        else:
            print("  no repeating pattern of up to 6 events within 2 percent in the last intervals")


if __name__ == "__main__":
    main()
