#!/usr/bin/env python3
"""
bench_seas.py: the runs of runs/bench_seas.sh (bench_seas/) against Erickson et al. (2020, Seismol. Res. Lett. 91, 874-890): number
of events and time between large ones for SEAS BP1-QD and BP2-QD. Events as there: slip rate above 0.01 m/s, separated by at least
15 s; large: maximum slip above 2 m. Writes bench_seas.txt
"""
import glob

import numpy as np

yr = 365.25 * 86400
paper = {"bp1": "interevent times 78.3 to 78.8 yr over 3000 yr in all codes; 13 events in 1200 yr (BICyclE, 50 m)",
         "bp2": "events in 1200 yr (BICyclE/FDRA of Cattania): 25 m 21/21, 50 m 21/21, 100 m 21/23, 200 m 119/82"}


def events(fn):
    w = np.loadtxt(fn, ndmin=2)
    keep = [0]
    for i in range(1, len(w)):
        if (w[i, 1] - w[keep[-1], 2]) * yr >= 15:
            keep.append(i)
    return w[keep]


out = open("bench_seas.txt", "w")
for p in ("bp1", "bp2"):
    out.write("# %s, Erickson et al. (2020): %s\n" % (p, paper[p]))
    out.write("# cells_m  rtol  end_yr  events  in_1200_yr  large  median_yr  min_yr  max_yr (between large ones, first two left out)\n")
    for d in sorted(glob.glob("bench_seas/%s_*" % p)):
        ds, rtol = d.split("_ds")[1].split("_rtol")
        end = float(open(d + "/rsf_monitor.dat").read().split("\n")[-2].split()[2])
        if end < (3000 if p == "bp1" else 1200) - 1:
            print(d, "not finished: %.0f yr" % end)
            continue
        e = events(d + "/rsf_catalog.dat")
        big = e[e[:, 7] > 2.0]          # max slip above 2 m: the ones that reach the surface
        t = np.diff(big[2:, 1]) if len(big) > 3 else np.array([np.nan])
        out.write("%6g %8s %8.1f %6d %6d %6d %10.2f %8.2f %8.2f\n" % (1e3 * float(ds), rtol, end, len(e), (e[:, 1] <= 1200).sum(), len(big),
                                                                        np.median(t), t.min(), t.max()))
out.close()
print(open("bench_seas.txt").read())
