#!/usr/bin/env python3
"""
tip_table.py [--run N]: parts of the stress intensity at the rupture tip (tip_budget.py) summarised over the runs with an all-cell series
in slip_profiles, for several lengths of the zone at the tip (--cut) and several definitions of the end of the previous rupture (--ref),
for full ruptures and those that stop. --run N first runs tip_budget.py for all of them, N at a time (some series have tens of GB);
output in slip_profiles/tip.

Only the first event after a full rupture, depths of 0.2 to 0.5 W, and for ruptures that stop only depths that the tip has passed by the
length of the zone. Median over depths and events per run, then median and quartiles over runs. Of several runs at the same point the
one with the finest cells is used. Everything is over the need (g + gd)^(1/2). Writes tip_table.txt.
"""
import argparse
import glob
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import antiplane as pa              # noqa: E402

# partial ruptures at this point are numerical: 13.5 cells here, full ruptures only with 27 (two_fine_h)
LEFT_OUT = (("two", 0.02, 0.75, 90.0),)
# (--cut, --ref); the first one is listed run by run
VARIANTS = (("3", "-2"), ("1.5", "-2"), ("6", "-2"), ("3", "-1.5"), ("3", "-3"), ("3", "-4"))
OUT = "slip_profiles/tip"
RUNS = "slip_profiles/*_si_*"


def output_file(d, cut, ref):
    """output of tip_budget.py for a run"""
    return "%s/%s.c%s.r%s.txt" % (OUT, os.path.basename(d), cut, ref)


def run_all(n):
    """tip_budget.py for all runs and variants"""
    os.makedirs(OUT, exist_ok=True)
    dirs = [os.path.dirname(f) for f in sorted(glob.glob(RUNS + "/series.bin"), key=os.path.getsize, reverse=True)]

    def job(d, cut, ref):
        with open(output_file(d, cut, ref), "w") as f:
            subprocess.run([sys.executable, "-W", "ignore", "./tip_budget.py", "--cut", cut, "--ref", ref, d], stdout=f, stderr=subprocess.DEVNULL)
    with ThreadPoolExecutor(n) as pool:
        # one variant first: it keeps the times and max slip rates of the series for the others (antiplane.per_record)
        list(pool.map(lambda d: job(d, *VARIANTS[0]), dirs))
        list(pool.map(lambda v: job(*v), [(d,) + v for d in dirs for v in VARIANTS[1:]]))


def read(fn, cut):
    """from one output of tip_budget.py: {full: [(load, slide, damp, sum, need, g^(1/2))]}, {full: number of first events}"""
    values, events = {True: [], False: []}, {True: 0, False: 0}
    length, full, first, w_lb = 0.0, False, False, 0.0
    for line in open(fn):
        head = re.search(r"W/L_b ([\d.]+)", line)
        event = re.search(r"length ([\d.]+) W, full (\d), after full (\d)", line)
        w = line.split()
        if head:
            w_lb = float(head[1])
        elif event:
            length, full, first = float(event[1]), event[2] == "1", event[3] == "1"
            events[full] += first
        elif first and len(w) == 8 and w[0] != "h/W" and 0.19 < float(w[0]) < 0.51:
            x = [float(q) for q in w[1:7]]
            passed = full or float(w[0]) - cut / w_lb > 1 - length
            if np.isfinite(x[4]) and x[4] > 0 and passed:
                values[full].append(x)
    return values, events


def finest_runs():
    """{(law, b, a/b, W/L_inf): directory with the finest cells}"""
    best = {}
    for d in glob.glob(RUNS):
        key, ds = pa.run_key(d[d.index("si_"):]), pa.params(d)["ds"]
        if key not in LEFT_OUT and (key not in best or ds < best[key][0]):
            best[key] = ds, d
    return {key: d for key, (_, d) in sorted(best.items())}


def run_medians(rows):
    """medians over depths and events: load, friction, damping, the last two, sum, all over the need; need/g^(1/2)"""
    load, slide, damp, total, need, friction = np.array(rows).T
    return np.append(np.median(np.c_[load, slide, damp, slide + damp, total] / need[:, None], 0), np.median(need / friction))


def class_lines(runs, law, full, cut, ref):
    """lines for one law and kind of rupture; with the first variant also one per run"""
    name = "full" if full else "stop"
    out, medians, none = [], [], 0
    for key, d in runs.items():
        fn = output_file(d, cut, ref)
        if key[0] != law:
            continue
        if not os.path.exists(fn) or os.path.getsize(fn) == 0:
            out.append("     missing: " + fn)
            continue
        values, events = read(fn, float(cut))
        if values[full]:
            medians.append(run_medians(values[full]))
            if (cut, ref) == VARIANTS[0]:
                out.append("     %-5s b %.2f a/b %.3f W/L_inf %5g %s %5.2f %6.2f %6.2f %6.2f %6.2f %6.2f" % (key + (name,) + tuple(medians[-1])))
        elif events[full]:
            none += 1
    if medians:
        q = np.percentile(np.array(medians), (50, 25, 75), axis=0)
        out.append("%-5s %s %3i  " % (law, name, len(medians)) + " | ".join("%5.2f (%5.2f to %5.2f)" % tuple(q[:, j]) for j in range(5)) +
                   " | %.2f" % q[0, 5] + ("   %i more with such events, but not past the zone at these depths" % none if none else ""))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", type=int, default=0, metavar="N")
    n = ap.parse_args().run
    if n:
        run_all(n)
    runs = finest_runs()
    out = ["# %i series, %i different points" % (len(glob.glob(RUNS)), len(runs))]
    for cut, ref in VARIANTS:
        out.append("# zone %s L_b, end of the previous rupture at 1e%s m/s; median (quartiles) over runs, relative to the need" % (cut, ref))
        out.append("# law   class  runs  load | friction | damping | friction + damping | sum | need/g^(1/2) (median)")
        for law in pa.LAWS:
            for full in (True, False):
                out += class_lines(runs, law, full, cut, ref)
    open("tip_table.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
