#!/usr/bin/env python3
"""
load_slip.py: does one threshold separate the events that break the fault from those that stop, among the first events after a full
rupture? For the plate motion since the full rupture (S) and for the slip of the first creeping cell in the same time, afterslip included
(S_top), both over S_c. Medians per run and class of event, as most runs have one outcome only; first_events.py has the single events.
Per law, b and a - b of the creeping part. Reads first_events.npz (first_events.py). Writes load_slip.txt.
"""
import numpy as np

import antiplane as pa
from first_events import B, CREEP, FULL, LAW, S, S_C, S_TOP, W_LB, W_MIN, class_medians, cuts_of_medians, points


def main():
    table = np.load("first_events.npz")["E"]
    table = table[(table[:, W_LB] >= W_MIN) & np.isfinite(table[:, S_C]) & np.isfinite(table[:, S_TOP])]
    out = ["# law, b, a - b of the creeping part, measure | medians of full ruptures and of ruptures that stop | "
           "best threshold, right | smallest full, largest that stops | wrong"]
    for law, b, creep in sorted(set(map(tuple, table[:, [LAW, B, CREEP]]))):
        q = table[(table[:, LAW] == law) & (table[:, B] == b) & (table[:, CREEP] == creep)]
        runs = points(q)
        for name, column in (("S/S_c", S), ("S_top/S_c", S_TOP)):
            full = q[:, FULL] > 0
            x, is_full = class_medians(q[:, column] / q[:, S_C], full, [g for _, _, g in runs])
            head = "%-5s %.2f %6.4f %-9s | %3i %3i | " % (pa.LAWS[int(law)], b, creep, name, is_full.sum(), (~is_full).sum())
            if is_full.all() or not is_full.any():
                out.append(head + "one class only")
                continue
            best, right = cuts_of_medians(x, is_full)
            where = [(ab, size) for ab, size, g in runs for c in (full, ~full) if (g & c).any()]
            wrong = ["%g, %g: %.2f %s" % (where[i] + (x[i], "full" if is_full[i] else "stops"))
                     for i in np.flatnonzero((x >= best[0]) != is_full)]
            out.append(head + "%.2f to %.2f, %i of %i | %.2f %.2f | %s" % (min(best), max(best), right, len(x),
                                                                         x[is_full].min(), x[~is_full].max(), "; ".join(wrong) or "-"))
    open("load_slip.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
