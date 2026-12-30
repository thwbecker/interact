#!/usr/bin/env python3
"""
creep_work.py: breakdown work g at the surface, measured in the runs themselves, for the three values of a - b of the creeping part:
does the creeping part move the onset of partial ruptures through the work? One line per a/b and W/L_inf that was run with all three,
and the spread of g over a - b for the sizes with full ruptures only and for the others (S_c goes with g^(1/2)). b 0.02.
Writes creep_work.txt.
"""
import os
import sys
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.simplefilter("ignore")
import antiplane as pa              # noqa: E402
import energy_balance as eb         # noqa: E402

DIRS = {"0.0015": ("creep_aging_0.0015", "creep_slip_0.0015", "creep_fine_0.0015"),
        "0.005": ("creep_aging_0.005", "creep_slip_0.005", "slip_conv_h", "slip_half"),
        "0.015": ("creep_aging_0.015", "creep_slip_0.015", "creep_fine_0.015")}


def measured():
    """{(law, a/b, W/L_inf): {a - b: (g, N)}}"""
    out = {}
    for creep, dirs in DIRS.items():
        for (law, b, ab, x), s in eb.collect(dirs, None).items():
            if b == 0.02:
                out.setdefault((law, ab, x), {})[creep] = eb.breakdown_cached(s["d"], s["p"], 1.0)[0], s["alpha"]
    return out


def main():
    lines = ["# law a/b W/L_inf | g for a - b 0.0015, 0.005, 0.015 | N | spread of g (max/min - 1, percent) ; "
             "only sizes with full ruptures only in all, then all"]
    spread = {}
    for (law, ab, x), v in sorted(measured().items()):
        if len(v) < len(DIRS):
            continue
        g, n = np.array([v[creep] for creep in DIRS]).T
        s = 100 * (g.max() / g.min() - 1)
        spread.setdefault((law, bool((n <= pa.N_PARTIAL).all())), []).append(s)
        lines.append("%-5s %5.3f %5g | %6.1f %6.1f %6.1f | %4.2f %4.2f %4.2f | %4.1f" % ((law, ab, x) + tuple(g) + tuple(n) + (s,)))
    for (law, full), v in sorted(spread.items()):
        lines.append("# %s, %s: %i points, spread of g median %.1f, largest %.1f percent (S_c: half of that)" %
                     (law, "full ruptures only in all three" if full else "partial ruptures in at least one", len(v), np.nanmedian(v), np.nanmax(v)))
    open("creep_work.txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines[-10:]))


if __name__ == "__main__":
    main()
