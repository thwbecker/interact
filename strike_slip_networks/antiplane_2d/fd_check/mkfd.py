#!/usr/bin/env python3
"""mkfd.py X law b a_over_b cmin out [further gen_antiplane.py options]: input of gen_antiplane.py with
the geometry in 13 digits (with the 9 of the generator the dynamic code finds many segments instead of one)"""
import os
import subprocess
import sys
here = os.path.dirname(os.path.abspath(__file__))
X, law, b, ab, cmin, out = sys.argv[1:7]
subprocess.check_call([sys.executable, os.path.join(here, "..", "gen_antiplane.py"), "cattania", X, "--law", law, "--b", b,
                       "--a_over_b", ab, "--cmin", cmin, "--out", out] + sys.argv[7:], stdout=subprocess.DEVNULL)
fn = os.path.join(out, "geom.in")
rows = [w.split() for w in open(fn)]
n = len(rows)
bottom = -float(rows[-1][1]) + float(rows[-1][5])
ds = bottom / n
with open(fn, "w") as f:
    for i, w in enumerate(rows):
        z = -(i + 0.5) * ds
        if abs(z - float(w[1])) > 1e-5 * ds + 1e-7 * bottom:
            sys.exit("cells are not equally spaced")
        f.write("0 %.13e 0 0 -90 %.13e 0 0\n" % (z, ds / 2))
print("%s: %d cells of %.5f m" % (out, n, ds))
