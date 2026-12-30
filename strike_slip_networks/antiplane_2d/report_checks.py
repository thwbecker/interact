#!/usr/bin/env python3
"""
report_checks.py: three numbers used in the report that no other script writes; writes report_checks.txt
  1 error of the stress intensity of tip_budget.py against closed-form solutions
  2 earthquakes per full rupture of the benchmark runs (bench_len40) with other times within which events are merged
  3 time between the two definitions of the end of a full rupture in tip_table.txt (max slip rate 1e-2 m/s, and 1e-3 or 1e-4 m/s)
"""
import glob
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import antiplane as pa              # noqa: E402
import crack_tip as ct              # noqa: E402
import tip_budget as tb             # noqa: E402

MERGE = (0.0, 60.0, 3600.0, 86400.0)    # merging times [s]
USED = MERGE.index(pa.MERGE_S)
DAY = 86400.0


def counts(d):
    """events and full ruptures after the first quarter for each merging time; None if not finished or without events"""
    if not pa.run_finished(d) or pa.read_catalog(d).size == 0:
        return None
    start = pa.SKIP * pa.end_time(d)
    out = []
    for gap in MERGE:
        r = pa.whole_sequence(d, gap)
        late = r["on"] >= start
        out.append((int(late.sum()), int((r["us"][late] > pa.SURF_DC).sum())))
    return out


def afterslip(d):
    """days from a max slip rate of 1e-2 m/s to the first record below 1e-3 and 1e-4 m/s, after each full rupture of the series"""
    p = pa.params(d)
    t, f = pa.open_series(d)
    vm = pa.max_slip_rate(d)
    out = []
    for i, j in pa.fast_intervals(t, vm):
        slow = [np.flatnonzero(vm[j:] <= limit) for limit in (-2, -3, -4)]
        if not all(len(v) for v in slow):
            continue
        k = [j + v[0] for v in slow]
        if ct.breaks_surface(f[max(0, i - 1), pa.SLIP], f[k[0], pa.SLIP], p):
            out.append(((t[k[1]] - t[k[0]]) / DAY, (t[k[2]] - t[k[0]]) / DAY))
    return out


def stress_intensity_lines():
    """part 1"""
    out = ["# 1 stress intensity of tip_budget.py (%i cells) over the closed-form solution" % tb.CELLS]
    c, w = ct.tip_functional(1000.0, 1001.0, tb.CELLS, tb.K_CELL)
    out.append("deep crack, uniform traction                        %.4f" % (abs(w @ np.ones(len(c))) / np.sqrt(np.pi / 2)))
    for e in (0.2, 0.35, 0.5, 0.65, 0.8, 0.9):
        c, w = ct.tip_functional(e, 1.0, tb.CELLS, tb.K_CELL)
        out.append("crack from %.2f L to L, uniform slip below L         %.4f" % (e, abs(w @ ct.traction(c, 1.0)) / ct.k_uniform_slip(e)))
    return out


def merging_lines(dirs, result):
    """part 2"""
    done = [(d, m) for d, m in zip(dirs, result) if m]
    out = ["\n# 2 bench_len40: %i finished runs with events; cases that differ from merging within 1 h "
           "(events, full ruptures after the first quarter)" % len(done)]
    for k, gap in enumerate(MERGE):
        other = [(d, m) for d, m in done if m[k] != m[USED]]
        out.append("merged within %6.0f s: %i differ" % (gap, len(other)))
        out += ["    %-45s %s against %s" % (os.path.basename(d), m[k], m[USED]) for d, m in other]
    return out


def afterslip_lines(result):
    """part 3"""
    a = np.array([v for run in result for v in run])
    out = ["\n# 3 days from max slip rate 1e-2 m/s to the first record below 1e-3 and 1e-4 m/s, %i full ruptures in %i series: "
           "min, quartiles, max" % (len(a), sum(bool(run) for run in result))]
    for k, name in enumerate(("1e-3", "1e-4")):
        out.append("%s m/s  " % name + " ".join("%8.3f" % q for q in np.percentile(a[:, k], (0, 25, 50, 75, 100))))
    return out


def main():
    bench = sorted(d for d in glob.glob("bench_len40/*") if os.path.isdir(d))
    series = sorted(os.path.dirname(fn) for fn in glob.glob("slip_profiles/*_si_*/series.bin"))
    with ProcessPoolExecutor(12) as pool:
        merging = pool.map(counts, bench)
        ends = pool.map(afterslip, series)
        out = stress_intensity_lines() + merging_lines(bench, merging) + afterslip_lines(list(ends))
    open("report_checks.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
