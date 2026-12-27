#!/usr/bin/env python3
"""Independent check of the slow part between two events of a BP3 FD run: HBI (Ozawa et al., QD boundary elements, half plane) takes over from the state of an rsf_solve run some years after
its first event and runs to the next one (max V 1e-3 m/s). Same tau, V and sigma of every cell, same elements, own matrices, own time stepping.
Needs HBI (github.com/sozawa94/hbi) built with hbi_bounds.patch: without it HBI writes past two arrays and aborts at random at the start. Use ONE thread and one process, as here:
with 2 or 4 OpenMP threads its H-matrix products are wrong and the event time is random (HBI 2026.2.0, gfortran 11.4).
usage: hbi_handover.py hbi_binary bp3_run_dir dip_deg thrust|normal years_after_event_1 ...      (bp3_run_dir from run_bp3.sh, with fd/rsf_series.bin)"""
import sys, os, subprocess, tempfile
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "subduction2d"))
from plot_cascadia_cycles import read_series
YR = 3.15576e7                                           # HBI's own year has 365 days: times from its monitor file, in s

def hbi(binary, ds, a, tau, sig, vel, dip, sense, tmax=200., eps="1d-7"):
    """years to max V = 1e-3 m/s (nan: none within tmax); tau, sig in Pa, tau, vel with the sign of the sense"""
    n = len(tau)
    with tempfile.TemporaryDirectory() as o:
        np.savetxt(o + "/p.dat", np.c_[a, tau/1e6, sig/1e6, vel], fmt="%.15e", header="a tau sigma vel", comments="")
        with open(o + "/run.in", "w") as f:
            f.write(f"problem 2dph\nncellg {n}\nds {ds/1e3:.12g}\ndipangle {dip:g}\nfilenumber 1\ninterval 1000000\nnstep 3000000\n"
                    f"tmax {tmax*365.25/365:.6f}\ndtout 1000\nbackslip T\nvpl {sense*1e-9:.12e}\nrigid 32.038\nvs 3.464\npois 0.25\n"
                    f"b 0.015\ndc 0.008\nf0 0.6\nvref 1d-6\nvelinit 1d-9\ntauinit 26.5\nsigmainit 50.0\neps_r {eps}\neps_h 1d-8\n"
                    'velmax 1d-3\nvelth 1d-2\nparameterfromfile T\nparameter_file "p.dat"\nparameter_file_ncol 4\n')
        subprocess.run([os.path.abspath(binary), "run.in"], cwd=o, env=dict(os.environ, OMP_NUM_THREADS="1"), stdout=subprocess.DEVNULL, check=True)
        m = np.loadtxt(o + "/output/monitor1.dat")
    return m[-1, 1]/YR if m[-1, 2] > -3.001 else np.nan

if __name__ == "__main__":
    if len(sys.argv) < 6: sys.exit(__doc__)
    binary, rd, dip, sense = sys.argv[1], sys.argv[2], float(sys.argv[3]), {"thrust": 1, "normal": -1}[sys.argv[4]]
    t, f = read_series(rd + "/fd/rsf_series.bin"); t = np.array(t)              # log10 |V|, tau (MPa), log10 theta, slip, sigma (MPa)
    g = np.loadtxt(rd + "/geom.in"); ds = 2*g[0, 5]; a = np.loadtxt(rd + "/rsf_ab.in")[:, 0]
    on = [float(l.split()[1]) for l in open(rd + "/fd/rsf_events.dat") if l[0] != "#" and l.split()[2] == "1"]
    on = [q for k, q in enumerate(on) if k == 0 or q - on[k - 1] > .1]
    if len(on) < 2: sys.exit("fewer than two events in " + rd)
    print("%s: event 2 of the run %.3f yr after event 1; HBI from its state" % (rd, on[1] - on[0]))
    for y in sys.argv[5:]:
        j = int(np.argmin(abs(t - on[0] - float(y)))); q = lambda k: np.array(f[k][j], float)
        print("  %7.3f yr after event 1: event 2 at %.3f yr" % (t[j] - on[0], t[j] - on[0] + hbi(binary, ds, a, q(1)*1e6, abs(q(4))*1e6, sense*10**q(0), dip, sense)))
