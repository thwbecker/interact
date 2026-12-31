#!/usr/bin/env python3
"""
fd_table.py [out.txt]: fully dynamic aging-law runs near the onset, one line per a/b and W/L_inf, for plot_phase_diagram.py --fd (default
output ../fd_runs.txt). Events of the first quarter of a run are left out, as for the quasi-dynamic runs; the column part2 counts
partial ruptures after the second event instead. For each case the run with the finest cells is used, with equal cells the finished longer
one (*long), then the one with the corrected slip-rate record of 2026-12-24 (new_*).

Also writes ../fd_versions.txt: all runs that exist with the version before that correction and with the corrected one (new_*), and the
unfinished runs without such a partner.
"""
import glob
import os
import re
import sys
import warnings

import fdev
import antiplane as pa              # found through fdev

HERE = os.path.dirname(os.path.abspath(__file__))
NAME = r"(new_)?a([\d.]+)_([\d.]+)_c(8|15)v1(long)?$"
CELLS = {"8": 7.7, "15": 15.4}          # cells per min(L_inf, L_b) by the number in the directory name
FEWEST = 6                              # events needed


def summary(d):
    """(a/b, W/L_inf), rank among the runs of the same case, and the columns of the table; None if the run is not used"""
    m = re.match(NAME, os.path.basename(d))
    if not m:
        return None
    corrected, ab, x, cells, longer = m.groups()
    done = pa.run_finished(d)
    r = read_sequence(d)
    if r is None or len(r["on"]) < FEWEST or (longer and not done):
        return None
    p = pa.params(d)
    full = r["full"][r["on"] > pa.SKIP * (r["stop"] if done else r["on"][-1])]
    rank = (CELLS[cells], bool(longer), bool(corrected))
    return (float(ab), float(x)), rank, (CELLS[cells], p["W"] / p["Lb"], len(full), full.sum(), pa.events_per_full(full),
                                         (~r["full"][2:]).sum(), done, os.path.basename(d))


def read_sequence(d):
    """events of run d, None if there is no such run or no event yet"""
    try:
        return fdev.sequence(d)
    except (OSError, IndexError, ValueError):
        return None


def sequence_line(d, r, differ="-"):
    """one line of fd_versions.txt for run d with the events r"""
    t = r["on"] / r["stop"]
    late = r["full"][t > pa.SKIP]
    percent = 100 if pa.run_finished(d) else 100 * t[-1]
    return "%-24s %5.1f %4.0f %3i %3i %3i %3s  %s" % (os.path.basename(d), r["stop"], percent, len(late), late.sum(),
                                                      (~r["full"][t > 0.75]).sum(), differ, pa.letters(r["full"]))


def version_lines():
    """runs with both versions of the code in pairs, then the unfinished runs that have no partner"""
    out = ["# a run with the version of rsf_solve before 2026-12-24 and with the corrected one (new_*), same input: length in years, percent",
           "# done (time of the last event), events and full ruptures after the first quarter of the run, partial ones in its last quarter,",
           "# first event of another kind (-: none so far), sequence"]
    single = ["# unfinished runs with one version only"]
    for d in sorted(glob.glob(os.path.join(HERE, "*a*v1*"))):
        name = os.path.basename(d)
        r = read_sequence(d) if re.match(NAME, name) else None
        if r is None:
            continue
        old = read_sequence(os.path.join(HERE, name[len("new_"):])) if name.startswith("new_") else None
        if old is not None:
            differ = [i + 1 for i, (a, b) in enumerate(zip(old["full"], r["full"])) if a != b]
            first = differ[0] if differ else "-"
            out += [sequence_line(os.path.join(HERE, name[len("new_"):]), old, first), sequence_line(d, r, first)]
        elif not pa.run_finished(d) and not os.path.isdir(os.path.join(HERE, "new_" + name)):
            single.append(sequence_line(d, r))
    return out + single


def main():
    warnings.simplefilter("ignore")
    best = {}
    for d in sorted(glob.glob(os.path.join(HERE, "*a*v1*"))):
        s = summary(d)
        if s and (s[0] not in best or s[1] > best[s[0]][0]):
            best[s[0]] = s[1:]
    out = ["#%5s %7s %6s %8s %7s %5s %7s %6s %5s  %s" % ("a/b", "W/Linf", "cells", "W/Lb", "events", "full", "alpha", "part2", "done", "run")]
    out += ["%6.3f %7g %6.1f %8.1f %7d %5d %7.3f %6d %5d  %s" % (case + row) for case, (_, row) in sorted(best.items())]
    open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "fd_runs.txt"), "w").write("\n".join(out) + "\n")
    print("\n".join(out))
    open(os.path.join(HERE, "..", "fd_versions.txt"), "w").write("\n".join(version_lines()) + "\n")


if __name__ == "__main__":
    main()
