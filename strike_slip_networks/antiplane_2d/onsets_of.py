#!/usr/bin/env python3
"""
onsets_of.py [-s] dir ...: events per full rupture (N) of the finished runs of each directory, by law, b, a/b and W/L_inf, in brackets
events and full ruptures after the first quarter, and the onset by N > 1.05 and by any partial rupture. For sets that are not in the maps
(mixed_law.sh, long_aging.sh, start_states.sh). A directory of a single run is accepted as well.
-s: instead the whole sequence of each run, finished or not (F: full, p: partial rupture), and the part of the run that is done.
"""
import os
import sys
import warnings
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.simplefilter("ignore")
import antiplane as pa              # noqa: E402


def run_dirs(rd):
    """rd itself if it is a run, otherwise the runs in it"""
    if os.path.exists(os.path.join(rd, "params.txt")):
        return [rd]
    return sorted(e.path for e in os.scandir(rd) if e.is_dir() and os.path.exists(e.path + "/params.txt"))


def count(d):
    """(law, b, a/b), (W/L_inf, events, full ruptures) of a finished run; None if it is not finished"""
    if not pa.run_finished(d):
        return None
    p, r = pa.analyze(d)
    full = pa.full_ruptures(p, r)
    return (p["law"], p["b"], round(p["a"] / p["b"], 3)), (p["X"], len(full), int(full.sum()))


def sequence(d):
    """one line with the whole sequence of a run"""
    try:
        full = pa.whole_sequence(d)["full"]
        done = pa.end_time(d) / pa.log_value(d, "stop ")
    except (OSError, IndexError, TypeError) as e:       # just started
        return "%s: not read (%s)" % (d, e)
    return "%s: %.0f percent, %i events, %i partial\n    %s" % (d, 100 * done, len(full), (~full).sum(), pa.letters(full))


def onset(sizes, is_partial):
    """text: largest size below the smallest one with partial ruptures, and that one"""
    partial = [x for x, n, full in sizes if is_partial(n, full)]
    below = [x for x, n, full in sizes if full and not is_partial(n, full) and (not partial or x < partial[0])]
    return "%s to %s" % ("%g" % below[-1] if below else "-", "%g" % partial[0] if partial else "none")


def main():
    args = [v for v in sys.argv[1:] if v != "-s"]
    if not args or args[0] in ("-h", "--help"):
        sys.exit(__doc__)
    with Pool(12) as pool:
        for rd in args:
            dirs = run_dirs(rd)
            if "-s" in sys.argv:
                print("\n".join(pool.map(sequence, dirs)))
                continue
            counts = pool.map(count, dirs)
            print("== %s: %i runs, %i not finished" % (rd, len(dirs), counts.count(None)))
            series = {}
            for key, size in (c for c in counts if c):
                series.setdefault(key, []).append(size)
            for key in sorted(series):
                sizes = sorted(series[key])
                print("%-5s %.2f %.3f: " % key +
                      "  ".join("%g:%s(%i,%i)" % (x, "%.2f" % (n / full) if full else "-", n, full) for x, n, full in sizes))
                print("      onset N>1.05 %s, any %s" % (onset(sizes, lambda n, full: full and n / full > pa.N_PARTIAL),
                                                         onset(sizes, lambda n, full: full and n > full)))


if __name__ == "__main__":
    main()
