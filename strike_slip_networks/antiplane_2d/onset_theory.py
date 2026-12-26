#!/usr/bin/env python3
"""
onset_theory.py: size at which partial ruptures should begin if S_n = S_full (Cattania 2019, eqs. 2 and 3), for
each law with its measured fracture energy, against the onsets of the runs.

  S_n    = pi dtau L_n/mu,  dtau = (b - a) sigma ln(Vco/Vpl), Vco = 1 m/s: S_n/dc = pi (1 - a/b) ln(Vco/Vpl) L_n/L_b
  S_full = beta S_c,  S_c/dc = 0.876 (2 pi g W/L_b)^(1/2),  g = Gc/(b sigma dc)
  S_n = S_full:  W/L_b = (S_n/dc / (0.876 beta))^2/(2 pi g)

L_n: width of the part above W that creeps when an event starts, measured in the smallest runs with an all-cell series
(README.md, Nucleation). g: measured in the largest run with full ruptures only below the onset (energy_balance.txt).
beta: 1, and for the slip law also 1.5, the measured threshold of plate motion over S_c (load_slip.py).
Onsets from phase_diagram_onsets.txt. Writes onset_theory.txt.
"""
import numpy as np
from scipy.special import ellipk

LAM = np.log(1.0 / 1e-9)
LN = {"aging": {0.2: 2.1, 0.3: 2.9, 0.5: 4.2, 0.625: 7.2, 0.75: 16.0, 0.875: 53.0},
      "slip": {0.2: 1.9, 0.3: 2.5, 0.5: 5.7, 0.625: 8.1, 0.75: 16.0, 0.875: 48.0}}
# free-surface factor of the loading term, K/(mu S/(2 pi W)^(1/2)) for a crack from W up to depth E W
E = np.linspace(0.02, 0.98, 4801)
k2 = 1 - E ** 2
kn = np.pi * 2 ** 0.5 / (2 * (k2 * E) ** 0.5)
out = []
for lab, F in (("modulus k (parameter m = k^2)", ellipk(k2)), ("k in place of k^2 (parameter m = k)", ellipk(k2 ** 0.5))):
    r = kn / F
    i = r.argmin()
    out.append("K/K(W) smallest %.3f (phi %.3f) at crack length %.2f W; at 0.2 W %.2f; %s" %
               (r[i], 1 / r[i], 1 - E[i], np.interp(0.8, E, r), lab))
g, S1 = {}, {}
for line in open("energy_balance.txt"):
    w = line.split()
    if line[0] != "#" and len(w) > 12:
        g[(w[0], float(w[1]), float(w[2]), float(w[3]))] = float(w[10])
on = {}
for line in open("phase_diagram_onsets.txt").readlines()[1:]:
    w = line.split()
    if "none" not in line and len(w) > 6 and w[3] != "none":
        on[(w[0], float(w[1]), float(w[2]))] = (float(w[3]), float(w[5].rstrip("*")))
out.append("law    a/b  L_n/L_b   g    S_n/dc  W/L_inf predicted beta 1, beta 1.5 | runs")
for law in ("aging", "slip"):
    for ab, ln in LN[law].items():
        q = on.get((law, 0.02, ab))
        x = q[0] if q else max(k[3] for k in g if k[:3] == (law, 0.02, ab))
        gg = g.get((law, 0.02, ab, x), np.nan)
        sn = np.pi * (1 - ab) * LAM * ln
        wl = [(sn / (0.876 * b)) ** 2 / (2 * np.pi * gg) * np.pi * (1 - ab) ** 2 for b in (1.0, 1.5)]
        out.append("%-5s %.3f %6.1f %6.0f %7.0f %10.0f %6s | %s" %
                   (law, ab, ln, gg, sn, wl[0], "%.0f" % wl[1] if law == "slip" else "-", "%g to %g" % q if q else "none up to %g" % x))
open("onset_theory.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
