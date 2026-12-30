#!/usr/bin/env python3
"""
fdfrom.py source W/L_inf cells vs_W out recurrences [frac]: input for a dynamic run, or the quasi-dynamic one with the same input, that
starts from the interseismic state of another run, as ../map_state.py, but with the geometry of mkfd.py and a creeping part of vs_W W.
The state is that at the fraction frac (0.25) of the interval after the last full rupture but one.
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import antiplane as pa              # noqa: E402
import map_state as ms              # noqa: E402


def main():
    if len(sys.argv) not in (7, 8):
        sys.exit(__doc__)
    src, x, cells, vs_w, out, recurrences = sys.argv[1:7]
    frac = float(sys.argv[7]) if len(sys.argv) > 7 else 0.25
    p = pa.params(src)
    subprocess.check_call([sys.executable, os.path.join(HERE, "mkfd.py"), x, ms.law_of(src), str(p["b"]), "%.6g" % (p["a"] / p["b"]), cells, out,
                           "--vs_W", vs_w])
    tau, log_v, interval, length = ms.interseismic_state(src, frac)
    ms.write_state(out, p, tau, log_v)
    open(os.path.join(out, "stop_yr"), "w").write("%.6f\n" % (float(recurrences) * interval / pa.YR))
    source = "%s frac %g, interval %.6f yr, last events [W] %s" % (src, frac, interval / pa.YR, " ".join("%.2f" % v for v in length[-6:]))
    open(os.path.join(out, "source.txt"), "w").write(source + "\n")
    print(source, "law", ms.law_of(src), "max v 1e%.2f" % log_v.max())


if __name__ == "__main__":
    main()
