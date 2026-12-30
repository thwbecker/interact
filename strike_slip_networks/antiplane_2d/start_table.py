#!/usr/bin/env python3
"""
start_table.py: runs with the aging law in the locked part from other starting states than the standard one (runs/start_states.sh,
runs/mixed_check.sh start, onsets, next, fine_all), next to the onset from the standard start. Start "full": state of a fault with full
ruptures only; "partial": state of an alternating run. A run counts as partial if there is a partial rupture in its second half,
otherwise as full. Unfinished runs are listed only. Last part: summary next to the onset from the standard start (onset_quality.txt,
mixed_as_*); at each size and start the run with the finest cells counts, star: 30.8 cells. Writes start_table.txt.
"""
import glob
import os
import re
from multiprocessing import Pool

import antiplane as pa
import check_runs as cr


def runs():
    """(law of the creeping part, a - b there, a/b, W/L_inf, start, cells, directory)"""
    for d in glob.glob("start_states/aging_*") + glob.glob("mixed_start/0*"):
        if not os.path.isdir(d):
            continue
        name, p = os.path.basename(d), pa.params(d)
        two_laws = d.startswith("mixed")
        full = not re.search(r"_to_[\d.]+p", name) if two_laws else "_above" in name
        yield ("slip" if two_laws else "aging", float(p.get("vs_ab", 0.005)), round(p["a"] / p["b"], 3), p["X"], "full" if full else "partial",
               round(cr.resolution(d)[0], 1), d)


def kinds_of(d):
    """full (True) or partial for each event of a finished run, None if it is not finished"""
    return pa.whole_sequence(d)["full"] if pa.run_finished(d) else None


def onset_one_law(creep, ab):
    """largest size with full ruptures only and smallest with partial ones from the standard start"""
    side = {w[6]: w[5] for w in pa.read_table("onset_quality.txt") if w[:4] == ["QD", "%g" % creep, "aging", "0.02"] and float(w[4]) == ab}
    return side["full"], side.get("partial", "-")


def onset_two_laws(creep, ab):
    """the same with the slip law in the creeping part"""
    sequences = {pa.run_key(d)[3]: pa.analyze(d) for d in glob.glob("mixed_as_%g/si_aging_b0.02_ab%g_X*" % (creep, ab)) if pa.run_finished(d)}
    partial = min(x for x, (p, r) in sequences.items() if pa.has_partial(pa.full_ruptures(p, r)))
    return "%g" % max(x for x in sequences if x < partial), "%g" % partial


def main():
    out = ["# law of the creeping part | a - b | a/b | W/L_inf | cells | start | earthquakes, partial, partial in the second half | run"]
    kinds, unfinished = {}, []
    table = sorted(runs())
    with Pool(16) as pool:
        sequences = pool.map(kinds_of, [v[-1] for v in table], chunksize=1)
    for (law, creep, ab, x, start, cells, d), full in zip(table, sequences):
        if full is None:
            unfinished.append(d)
            continue
        late = int((~full[len(full) // 2:]).sum())
        out.append("%-5s %6g %5g %5g %5.1f %-7s %4i %3i %3i  %s" % (law, creep, ab, x, cells, start, len(full), (~full).sum(), late, d))
        point = kinds.setdefault((law, creep, ab), {})
        point[(start, x)] = max(point.get((start, x), (0, "")), (cells, "p" if late else "f"))
    out += ["# not finished: " + d for d in unfinished]
    out += ["\n# sizes with full ruptures only (f) or partial ones (p) in the second half, by start; star: with 30.8 cells",
            "# law, a - b, a/b | onset from the standard start | from full ruptures | from an alternating state"]
    for law, creep, ab in sorted(kinds):
        point = kinds[(law, creep, ab)]
        text = [" ".join("%g%s%s" % (x, "*" if cells > 30 else "", kind) for (s, x), (cells, kind) in sorted(point.items()) if s == start) or "-"
                for start in ("full", "partial")]
        onset = onset_two_laws(creep, ab) if law == "slip" else onset_one_law(creep, ab)
        out.append("%-5s %6g %5g | %s to %s | %s | %s" % ((law, creep, ab) + onset + tuple(text)))
    open("start_table.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
