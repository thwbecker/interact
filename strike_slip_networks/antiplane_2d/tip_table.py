#!/usr/bin/env python3
"""
tip_table.py [--run N]: parts of the stress intensity at the rupture tip (tip_budget.py) summarised over the runs with
an all-cell series in slip_profiles, for several lengths of the zone at the tip (--cut) and several definitions of the
end of the previous rupture (--ref), each part separately, for full ruptures and those that stop.

--run N first runs tip_budget.py for all of them, N at a time (some series have tens of GB); output in slip_profiles/tip.

Only the first event after a full rupture, depths of 0.2 to 0.5 W, and for ruptures that stop only depths that the tip has
passed by the length of the zone. Median over depths and events per run, then median and quartiles over runs. Of several runs
at the same point the one with the finest cells is used. Everything is over the need (g + gd)^(1/2). Writes tip_table.txt.
"""
import glob
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

VAR = (("3", "-2"), ("1.5", "-2"), ("6", "-2"), ("3", "-1.5"), ("3", "-3"), ("3", "-4"))
OUT = "slip_profiles/tip"


def read(fn, cut):
    """lines of one tip_budget.py output -> {full: [(load, slide, damp, sum, need, g^1/2)]}, number of first events"""
    v, n, cur, wl = {1: [], 0: []}, {1: 0, 0: 0}, None, None
    for line in open(fn):
        m = re.search(r"W/L_b ([\d.]+)", line)
        if m:
            wl = float(m[1])
            continue
        m = re.search(r"length ([\d.]+) W, full (\d), after full (\d)", line)
        if m:
            cur = (float(m[1]), int(m[2])) if m[3] == "1" else None
            if cur:
                n[cur[1]] += 1
            continue
        w = line.split()
        if cur and len(w) == 8 and w[0] != "h/W" and 0.19 < float(w[0]) < 0.51:
            x = [float(q) for q in w[1:7]]
            if np.isfinite(x[4]) and x[4] > 0 and (cur[1] or float(w[0]) - cut / wl > 1 - cur[0]):
                v[cur[1]].append(x)
    return v, n


def main():
    if "--run" in sys.argv:
        os.makedirs(OUT, exist_ok=True)
        dirs = [os.path.dirname(f) for f in sorted(glob.glob("slip_profiles/*_si_*/series.bin"), key=os.path.getsize, reverse=True)]

        def job(z):
            d, (c, r) = z
            with open("%s/%s.c%s.r%s.txt" % (OUT, os.path.basename(d), c, r), "w") as f:
                subprocess.run([sys.executable, "-W", "ignore", "./tip_budget.py", "--cut", c, "--ref", r, d], stdout=f, stderr=subprocess.DEVNULL)
        with ThreadPoolExecutor(int(sys.argv[sys.argv.index("--run") + 1])) as P:
            list(P.map(job, [(d, VAR[0]) for d in dirs]))       # keeps vmax.npz for the others
            list(P.map(job, [(d, v) for d in dirs for v in VAR[1:]]))
    best = {}
    for d in glob.glob("slip_profiles/*_si_*"):
        m = re.search(r"si_(\w+?)_b([\d.]+)_ab([\d.]+)_X([\d.]+)$", d)
        p = open(os.path.join(d, "params.txt")).read().split()
        k = (m[1], float(m[2]), float(m[3]), float(m[4]))
        ds = float(p[p.index("ds") + 1])
        if k not in best or ds < best[k][0]:
            best[k] = (ds, d)
    o = ["# %i series, %i different points" % (len(glob.glob("slip_profiles/*_si_*")), len(best))]
    for c, r in VAR:
        o.append("# zone %s L_b, end of the previous rupture at 1e%s m/s; median (quartiles) over runs, relative to the need" % (c, r))
        o.append("# law   class  runs  load | friction | damping | friction + damping | sum | need/g^(1/2) (median)")
        for law in ("aging", "slip", "two"):
            for full in (1, 0):
                A, none = [], 0
                for k in sorted(best):
                    if k[0] != law:
                        continue
                    fn = "%s/%s.c%s.r%s.txt" % (OUT, os.path.basename(best[k][1]), c, r)
                    if not os.path.exists(fn) or os.path.getsize(fn) == 0:
                        o.append("     missing: " + fn)
                        continue
                    v, n = read(fn, float(c))
                    if v[full]:
                        q = np.array(v[full])
                        q = np.c_[q[:, 0], q[:, 1], q[:, 2], q[:, 1] + q[:, 2], q[:, 3]] / q[:, 4:5], q[:, 4] / q[:, 5]
                        A.append(np.r_[np.median(q[0], 0), np.median(q[1])])
                        if (c, r) == VAR[0]:
                            o.append("     %-5s b %.2f a/b %.3f W/L_inf %5g %s %5.2f %6.2f %6.2f %6.2f %6.2f %6.2f" % (k + ("full" if full else "stop",) + tuple(A[-1])))
                    elif n[full]:
                        none += 1
                if A:
                    q = np.percentile(np.array(A), (50, 25, 75), axis=0)
                    o.append("%-5s %s %3i  " % (law, "full" if full else "stop", len(A)) + " | ".join("%5.2f (%5.2f to %5.2f)" % tuple(q[:, j]) for j in range(5)) +
                             " | %.2f" % q[0, 5] + ("   %i more with such events, but not past the zone at these depths" % none if none else ""))
    open("tip_table.txt", "w").write("\n".join(o) + "\n")
    print("\n".join(o))


if __name__ == "__main__":
    main()
