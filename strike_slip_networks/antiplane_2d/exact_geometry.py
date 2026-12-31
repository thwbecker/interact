#!/usr/bin/env python3
"""
exact_geometry.py [directory]: runs of runs/exact_geometry.sh (cells given to all digits) against the original ones with 9 digits: events
and full ruptures after the first quarter up to the time both have reached, whether the kind of sequence (N > 1.05) is the same, and
the first event of another kind. Writes exact_geometry.txt, or <directory>.txt for another directory (exact_h: H-matrix tolerance 1e-9 too).
"""
import glob
import os
import sys

import antiplane as pa


def main():
    top = sys.argv[1] if len(sys.argv) > 1 else "exact"
    out = ["# run | percent done | events, full, events per full: 9 digits, all digits | kind of sequence | first event of another kind | "
           "last partial (part of the common time), 9 digits, all digits"]
    for new in sorted(glob.glob(os.path.join(top, "*", "si_*"))):
        old = os.path.relpath(new, top)
        try:
            runs = [pa.whole_sequence(d) for d in (old, new)]
            ends = [pa.end_time(d) for d in (old, new)]
        except (OSError, IndexError, ValueError, StopIteration):        # no event yet
            continue
        end = min(ends)
        kinds, text, last = [], [], []
        for r in runs:
            full = r["full"][(r["on"] > pa.SKIP * end) & (r["on"] <= end)]
            stops = r["on"][(r["on"] <= end) & ~r["full"]]
            kinds.append(pa.has_partial(full))
            text.append("%3i %3i %5.2f" % (len(full), full.sum(), pa.events_per_full(full)))
            last.append("%.2f" % (stops[-1] / end) if len(stops) else "none")
        differ = [i + 1 for i, (x, y) in enumerate(zip(runs[0]["full"], runs[1]["full"])) if x != y]
        out.append("%-48s %4.0f | %s | %s | %s | %s | %s %s" % (old, 100 * end / ends[0], text[0], text[1], "same" if kinds[0] == kinds[1] else
                                                               "OTHER", differ[0] if differ else "-", last[0], last[1]))
    open("exact_geometry.txt" if top == "exact" else top + ".txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
