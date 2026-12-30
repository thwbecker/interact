#!/usr/bin/env python3
"""
onset_quality.py: how well is each onset of the maps supported? One line for the largest size with full ruptures only and one for
the smallest with partial ones, for every series (quasi-dynamic: run_sets.py; fully dynamic: fd_runs.txt), with

  full, partial    ruptures after the first quarter of the run
  N by quarter     events per full rupture in the second, third and fourth quarter: does the kind of sequence change late in the run?
  last partial     time of the last partial rupture, fraction of the run (the first quarter included)
  cells, checked   cells per min(L_inf, L_b) of the run listed, and the largest number with which the size is of the same kind
and the flags
  few      fewer than 10 full ruptures after the first quarter
  single   fewer than 3 partial ruptures after the first quarter (partial side)
  early    no partial rupture in the last quarter (partial side)
  coarse   not checked with 30.8 cells (fully dynamic: 15.4)
A flag means that the point needs a longer or finer run, not that it is wrong. The run with the finest cells decides the kind (N above
or below 1.05), as in the maps; if there is one of three times the length and of the same kind (run_sets.LONG), that is listed.
Writes onset_quality.txt.
"""
import os
import sys
import warnings
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "fd_check")]
warnings.simplefilter("ignore")
import antiplane as pa              # noqa: E402
import check_runs as cr             # noqa: E402
import fdev                         # noqa: E402
import run_sets                     # noqa: E402

CELLS = {"QD": 30.0, "FD": 15.0}
LONG = [rd for dirs in run_sets.LONG.values() for rd in dirs]


def is_partial(d):
    """(run directory, partial ruptures by N after the first quarter, None without a full rupture), from the events kept by analyze()"""
    p, r = pa.analyze(d)
    full = pa.full_ruptures(p, r)
    return d, bool(pa.has_partial(full)) if full.any() else None


def quasi_dynamic(d):
    """onset times as fractions of the run, full ruptures and cells"""
    r = pa.whole_sequence(d)
    return dict(d=d, cells=cr.resolution(d)[0], t=r["on"] / pa.end_time(d), full=r["full"])


def fully_dynamic(d):
    """as quasi_dynamic() for a run in fd_check"""
    r = fdev.sequence("fd_check/" + d)
    return dict(d=d, cells=cr.resolution("fd_check/" + d)[0], t=r["on"] / r["stop"], full=r["full"])


def window(r, a, b=np.inf):
    """full (True) or partial ruptures between the fractions a and b of the run"""
    return r["full"][(r["t"] >= a) & (r["t"] < b)]


def select(dirs, kind):
    """of the runs at one point: kind of the one with the finest cells, the run to be listed, the finest cells"""
    cells = {d: cr.resolution(d)[0] for d in dirs}
    finest = max(dirs, key=cells.get)
    same = [d for d in dirs if kind[d] == kind[finest]]
    return kind[finest], max(same, key=lambda d: (os.path.dirname(d) in LONG, cells[d])), cells[finest]


def near_onset(points):
    """[(side, W/L_inf, run directory, finest cells)] for the two sizes next to the onset; points: {W/L_inf: select()}"""
    partial = [x for x in sorted(points) if points[x][0]]
    full = [x for x in sorted(points) if points[x][0] is False and (not partial or x < partial[0])]
    return [(side, x[i]) + points[x[i]][1:] for side, x, i in (("full", full, -1), ("partial", partial, 0)) if x]


def line(series, side, x, r, checked):
    """one line of the table"""
    late = window(r, pa.SKIP)
    full, partial = int(late.sum()), int((~late).sum())
    below = side == "full"
    flags = [name for name, bad in (("few", full < 10), ("single", not below and partial < 3), ("early", not below and window(r, 0.75).all()),
                                    ("coarse", checked < CELLS[series[0]])) if bad]
    quarters = " ".join("%5.2f" % pa.events_per_full(window(r, q, q + 0.25 if q < 0.75 else np.inf)) for q in (0.25, 0.5, 0.75))
    stopped = r["t"][~r["full"]]
    return "%s %-6s %-5s %.2f %5.3f %5g %-7s | %4i %4i | %s | %4s | %4.1f %4.1f | %-20s | %s" % (series + (
        x, side, full, partial, quarters, "%.2f" % stopped.max() if len(stopped) else "none", r["cells"], checked, " ".join(flags) or "-", r["d"]))


def main():
    qd = [("QD", creep, d) for creep, dirs in run_sets.by_creep() for rd in dirs + run_sets.LONG[creep] for d in cr.runs(rd)
          if pa.run_key(d)[0] in pa.LAWS and pa.run_finished(d) and not cr.resolution(d)[2]]
    fd = {(float(w[0]), float(w[1])): (float(w[6]) > pa.N_PARTIAL, w[-1], float(w[2])) for w in pa.read_table("fd_runs.txt")}
    with Pool(24) as pool:
        kind = dict(pool.map(is_partial, [d for _, _, d in qd], chunksize=8))
        points = {}
        for model, creep, d in qd:
            *law, x = pa.run_key(d)
            points.setdefault((model, creep) + tuple(law), {}).setdefault(x, []).append(d)
        points = {series: {x: select(dirs, kind) for x, dirs in sizes.items()} for series, sizes in points.items()}
        for (ab, x), v in fd.items():
            points.setdefault(("FD", "0.005", "aging", 0.02, ab), {})[x] = v
        table = [(series,) + v for series in sorted(points) for v in near_onset(points[series])]
        runs = [pool.apply_async(fully_dynamic if series[0] == "FD" else quasi_dynamic, (d,)) for series, _, _, d, _ in table]
        lines = [line(series, side, x, r.get(), checked) for (series, side, x, _, checked), r in zip(table, runs)]
    out = ["# kind a-b(creep) law b a/b W/L_inf side | full, partial | N by quarter 2, 3, 4 | last partial | cells, checked | flags | run"] + lines
    open("onset_quality.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
