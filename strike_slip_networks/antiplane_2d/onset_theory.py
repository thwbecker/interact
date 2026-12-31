#!/usr/bin/env python3
"""
onset_theory.py: size at which partial ruptures should begin if S_n = S_full (Cattania 2019, eqs. 2 and 3), for each law with its
measured fracture energy, against the onsets of the runs.

  S_n    = pi dtau L_n/mu,  dtau = (b - a) sigma ln(Vco/Vpl), Vco = 1 m/s: S_n/dc = pi (1 - a/b) ln(Vco/Vpl) L_n/L_b
  S_full = beta S_c,  S_c/dc = 0.876 (2 pi g W/L_b)^(1/2),  g = Gc/(b sigma dc)
  S_n = S_full:  W/L_b = (S_n/dc / (0.876 beta))^2/(2 pi g)

L_n: width of the part above W that creeps when an event starts (nucleation_length.txt), for two limits of the slip rate, in the largest
run with an all-cell series that is not above the largest size with full ruptures only. g: measured in the largest run with full
ruptures only below the onset (energy_balance.txt). beta: 1, and for the slip law also 1.5, the measured threshold of plate motion
over S_c (load_slip.py). Onsets from phase_diagram_onsets.txt. Writes onset_theory.txt.
"""
import os
import sys

import numpy as np
from scipy.special import ellipk

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import antiplane as pa              # noqa: E402
import energy_balance as eb         # noqa: E402
import nucleation_length as nl      # noqa: E402

LN_V = np.log(1.0 / 1e-9)               # ln(Vco/Vpl)
B = 0.02
BETA_SLIP = 1.5


def free_surface_lines():
    """smallest K for slip S at and below W, relative to that without a free surface, mu S/(2 pi W)^(1/2) for a crack from W up to e W:
    with the modulus as it should be and with k in place of k^2 in the elliptic integral"""
    e = np.linspace(0.02, 0.98, 4801)
    k2 = 1 - e ** 2
    out = []
    for name, integral in (("modulus k (parameter m = k^2)", ellipk(k2)), ("k in place of k^2 (parameter m = k)", ellipk(k2 ** 0.5))):
        r = np.pi * 2 ** 0.5 / (2 * (k2 * e) ** 0.5) / integral
        i = r.argmin()
        out.append("K/K(W) smallest %.3f (phi %.3f) at crack length %.2f W; at 0.2 W %.2f; %s" %
                   (r[i], 1 / r[i], 1 - e[i], np.interp(0.8, e, r), name))
    return out


def measured_onsets():
    """{(law, a/b): (largest W/L_inf with full ruptures only, smallest with partial ones)}"""
    return {(w[0], float(w[2])): (float(w[3]), float(w[5].rstrip("*"))) for w in pa.read_table("phase_diagram_onsets.txt", 6)
            if w[0] in pa.LAWS and "none" not in w and float(w[1]) == B}


def main():
    work = {k: v for k, v in pa.read_s_c(10).items() if k[1] == B}
    onsets = measured_onsets()
    out = free_surface_lines()
    out.append("# L_n for cells faster than v_pl/10 and v_pl/100, in the run at W/L_inf X; predictions for both")
    out.append("law    a/b |     X   L_n/L_b     |   g | S_n/dc    | W/L_inf predicted beta 1 | beta 1.5 | "
               "beta that gives the centre of the onset | runs")
    for (law, ab), (x_n, *l_n) in sorted(nl.read().items()):
        if law == "two":
            continue
        onset = onsets.get((law, ab))
        x = onset[0] if onset else max(k[3] for k in work if k[0] == law and k[2] == ab)
        g = work.get((law, B, ab, x), np.nan)
        s_n = np.pi * (1 - ab) * LN_V * np.array(l_n)
        size = (s_n / eb.CF) ** 2 / (2 * np.pi * g) * np.pi * (1 - ab) ** 2
        beta = "%.2f to %.2f" % tuple((size / (onset[0] * onset[1]) ** 0.5) ** 0.5) if onset else "-"
        out.append("%-5s %.3f | %5g %5.1f %5.1f | %3.0f | %3.0f %3.0f | %6.1f to %6.1f | %6.1f to %6.1f | %s | %s" %
                   ((law, ab, x_n) + tuple(l_n) + (g,) + tuple(s_n) + tuple(size) + tuple(size / BETA_SLIP ** 2) +
                    (beta, "%g to %g" % onset if onset else "none up to %g" % x)))
    open("onset_theory.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
