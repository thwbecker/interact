#!/usr/bin/env python3
"""
bench_mu.py: the runs of bench_mu.sh (mu40: shear modulus 40 GPa; len40: 30 GPa, her W/L_inf times 4/3) and bench_mirror
(30 GPa, her W/L_inf) against Cattania (2019) Fig. 2a, on the cases finished in all three sets: class of sequence, earthquakes
per cycle, and for a/b 0.75, b 0.02 the median time between full ruptures against her Fig. S4 (centres of the symbols,
digitised; lowest and highest). Writes bench_mu.txt
"""
import os
import sys
import warnings

import numpy as np

warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot_antiplane as pa             # noqa: E402
import plot_phase_diagram as ppd        # noqa: E402

SETS = (("bench_mirror", 1.0), ("bench_mu40", 1.0), ("bench_len40", 4.0 / 3.0),
        ("bench_len40_cs3000", 4.0 / 3.0), ("bench_len40_cs1732", 4.0 / 3.0))
S4 = {3.21: (0.75, 0.75), 6.33: (0.75, 1.81), 12.9: (2.29, 2.29), 25.5: (2.55, 3.84), 52.4: (4.66, 5.78), 103: (5.20, 5.20),
      213: (11.27, 13.10)}


def cycle(d):
    """median time between full ruptures (yr), first quarter left out"""
    q = pa.params(d)
    on, ln, en = [], [], []
    for r in np.loadtxt(d + "/rsf_catalog.dat", ndmin=2):
        if on and (r[1] - en[-1]) * pa.YR < 3600:
            ln[-1] = max(ln[-1], r[4] * q["ds"])
            en[-1] = max(en[-1], r[2])
            continue
        on.append(r[1])
        ln.append(r[4] * q["ds"])
        en.append(r[2])
    on = np.array(on)
    f = pa.full_ruptures(q, dict(ln=np.array(ln), us=pa.surface_slip(d, q, on)))
    return np.median(np.diff(on[f & (on > on[-1] / 4)]))


her = {}
for line in open("cattania_fig2a.txt"):
    if line[0] != "#":
        w = [float(q) for q in line.split()]
        her[(w[0], w[1], w[2])] = w[3]
num = {}
SETS = tuple(q for q in SETS if os.path.isdir(q[0]))
for s, fac in SETS:
    r = {k[1:]: v for k, v in ppd.read(s).items()}
    num[s] = {}
    for ab, b, x in her:
        v = r.get((b, ab, float("%.4g" % (x * fac)) if fac != 1.0 else x))
        if v is not None:
            num[s][(ab, b, x)] = v["n"] / v["nfull"] if v["nfull"] else np.nan
com = sorted(k for k in her if all(k in num[s] for s, _ in SETS))
with open("bench_mu.txt", "w") as f:
    f.write("# earthquakes per cycle; nan: no events, -: not finished\n#  a/b    b  W/L_inf  Cattania" +
            "".join("%20s" % s for s, _ in SETS) + "\n")
    for k in sorted(her):
        if any(k in num[s] for s, _ in SETS):
            f.write("%5.3f %5.2f %7g %8.2f " % (k + (her[k],)) + "".join(
                "%20s" % ("%.2f" % num[s][k] if k in num[s] else "-") for s, _ in SETS) + "\n")
    f.write("\n# %d cases finished in all sets\n" % len(com))
    for s, _ in SETS:
        a, c = np.array([her[k] for k in com]), np.array([num[s][k] for k in com])
        ok = np.isfinite(c)
        cl = ok & ((a > 1.05) == (c > 1.05))
        p = ok & (a > 1.05) & (c > 1.05)
        d = c[p] / a[p]
        f.write("%-19s no events %d; same class %d; partial in both %d, N within 25 percent %d, within 10 percent %d, median ratio %.2f, "
                "rms of ln ratio %.3f\n" % (s, (~ok).sum(), cl.sum(), p.sum(), (abs(d - 1) <= 0.25).sum(), (abs(d - 1) <= 0.1).sum(),
                                            np.median(d), np.sqrt(np.mean(np.log(d) ** 2))))
        for k, x, y in zip(com, a, c):
            if np.isfinite(y) and (x > 1.05) != (y > 1.05):
                f.write("   other class: a/b %g b %g W/L_inf %g: %.2f, here %.2f\n" % (k + (x, y)))
    f.write("\n# a/b 0.75, b 0.02: years between full ruptures\n# W/L_inf  Cattania Fig. S4" +
            "".join("%20s" % s for s, _ in SETS) + "\n")
    for x in sorted(S4):
        f.write("%9g   %6.2f to %6.2f" % ((x,) + S4[x]))
        for s, fac in SETS:
            d = "%s/si_aging_b0.02_ab0.75_X%s" % (s, "%.4g" % (x * fac))
            f.write("%20s" % ("%.2f" % cycle(d) if (0.75, 0.02, x) in num[s] else "-"))
        f.write("\n")
print(open("bench_mu.txt").read())
