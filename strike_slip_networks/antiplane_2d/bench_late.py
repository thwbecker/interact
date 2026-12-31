#!/usr/bin/env python3
"""
bench_late.py [set]: do the benchmark sequences (default bench_len40, inferred width) change late in the run? N (events per full rupture)
in the second to fourth quarter and the last half, against the value used in the report (after the first quarter), for the finished
runs; the flag needs at least 4 full ruptures in the last half. Writes bench_late.txt.
"""
import os
import sys
import warnings
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.simplefilter("ignore")
import antiplane as pa              # noqa: E402
import check_runs as cr             # noqa: E402

# parts of the run in which N is given: used in the report, quarters 2 to 4, last half
PARTS = ((0.25, 2), (0.25, 0.5), (0.5, 0.75), (0.75, 2), (0.5, 2))
FEW = 4                                 # full ruptures needed in the last half
DIFFERENT = 0.25                        # relative change of N


def late(d):
    """a/b, b, W/L_inf, full ruptures after the first quarter and in the last half, N in PARTS; None if not finished or no events"""
    if not pa.run_finished(d):
        return None
    p, r = pa.analyze(d)
    if len(r["on"]) == 0:
        return None
    full, t = pa.full_ruptures(p, r), r["on"] / pa.end_time(d)

    def number(start, end):
        part = (t >= start) & (t < end)
        return part.sum() / max(full[part].sum(), 1)
    return (round(p["a"] / p["b"], 3), p["b"], p["X"], int(full[t >= 0.25].sum()), int(full[t >= 0.5].sum())) + tuple(number(*q) for q in PARTS)


def flag(row):
    """what differs in the last half"""
    used, last = row[5], row[9]
    if row[4] < FEW:
        return "few"
    if (used > pa.N_PARTIAL) != (last > pa.N_PARTIAL):
        return "class"
    return "N" if abs(last / used - 1) > DIFFERENT else "-"


def main():
    rd = sys.argv[1] if len(sys.argv) > 1 else "bench_len40"
    with Pool(12) as pool:
        rows = sorted(r for r in pool.map(late, cr.runs(rd)) if r)
    flags = [flag(r) for r in rows]
    out = ["# a/b b W/L_inf | full after 1/4, after 1/2 | N used | quarters 2, 3, 4 | last half | "
           "flag: class or N (25 percent) differs in the last half"]
    out += ["%5.3f %.2f %7.2f | %3i %3i | %5.2f | %5.2f %5.2f %5.2f | %5.2f | %s" % (r + (f,)) for r, f in zip(rows, flags)]
    out.append("# %i runs, %i with another class or N in the last half, %i with fewer than 4 full ruptures there" %
               (len(rows), sum(f in ("class", "N") for f in flags), flags.count("few")))
    open("bench_late.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(line for line in out if not line.endswith("| -")))


if __name__ == "__main__":
    main()
