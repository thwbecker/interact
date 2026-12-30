#!/usr/bin/env python3
"""rsf_solve -fd_mode 1 on one 3-D plane with H-matrix statics (-use_hmatrix 4, hmmvp) against the dense matrices: whole space, vertical
strike-slip fault from the surface (images), buried 30 degree thrust with evolving normal stress (virtual surface). 16 x 8 squares of 1 km,
rate and state with a seeded patch; one dynamic phase and the time after it. Compared: static gate, peak slip rate and mean slip of the phase,
tau, slip and sigma 0.045 yr later. Two planes with -use_hmatrix must be refused.
Usage, repository root: test_fd3d_hmatrix.py [binary] [mpirun command]"""
import os
import re
import subprocess
import sys
import numpy as np
R = os.getcwd()
sys.path.insert(0, R + "/fully_dynamic/subduction2d")
from plot_cascadia_cycles import read_series   # noqa: E402
binary = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else R + "/bin/rsf_solve"
mpi = sys.argv[2].split() if len(sys.argv) > 2 else []
D = R + "/fd_checks/tests/fd3d_hmatrix"
NX, NZ, DX, TOL, T1 = 16, 8, 1000.0, 2e-3, 0.045
CASES = {"whole": (90.0, 5000.0, "-full_space 1"), "vertical": (90.0, 0.0, ""), "thrust": (30.0, 500.0, "-rsf_slip_mode 1 -calc_sigma_dot 1 -fd_surface_ext 2")}


def plane(dip, top, off=0.0, grp=0):
    d = np.radians(dip)
    return ["%.9e %.9e %.9e 0 %g %g %g %d\n" % ((j+0.5)*DX*np.cos(d) + off, (i+0.5-NX/2)*DX, -top - (j+0.5)*DX*np.sin(d), dip, DX/2, DX/2, grp) for i in range(NX) for j in range(NZ)]


def write(d, geom):
    os.makedirs(d, exist_ok=True)
    open(d + "/geom.in", "w").writelines(geom)
    with open(d + "/rsf.dat", "w") as r, open(d + "/ic.in", "w") as ic:
        for k in range(len(geom)):
            i, j = k//NZ % NX, k % NZ
            a, b = (0.025 if i in (0, NX-1) or j == NZ-1 else 0.010), 0.015
            v = 0.03 if i in (6, 7) and j in (3, 4) else 1e-9
            r.write("%g %g\n" % (a, b))
            ic.write("%.10e %.6e\n" % (50e6*a*np.arcsinh(v/2e-6*np.exp((0.6 + b*np.log(1e-6/1e-9))/a)), v))


def run(d, sub, opt):
    os.makedirs(d + "/" + sub, exist_ok=True)
    cmd = mpi + [binary] + ("-geom_file ../geom.in -rsf_file ../rsf.dat -rsf_ic_file ../ic.in -sigma_init 50e6 -dc 0.02 -stop_time_yr 0.05 -track_events 1 "
                            "-vel_event 1e-3 -fd_mode 1 -fd_back_eps 0.05 -rsf_series_file series.bin -rsf_series_dt_yr 0.0002 -rtol 1e-6 " + opt).split()
    p = subprocess.run(cmd, cwd=d + "/" + sub, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    open(d + "/" + sub + "/run.log", "w").write(p.stdout)
    return p.returncode, p.stdout


def result(d, sub, log):
    q = re.search(r"3-D phase 1.*peak slip rate (\S+) m/s, mean slip (\S+) m", log)
    gate = re.search(r"rsf_fd_setup: 3-D .*?(?:from Is|deviates?) ([0-9.]+e[-+][0-9]+)", log)
    t, f = read_series(d + "/" + sub + "/series.bin")
    k = min(np.searchsorted(t, T1), len(t) - 1)
    w = (T1 - t[k-1])/(t[k] - t[k-1])                    # straight between the two records about T1
    return float(gate.group(1)), float(q.group(1)), float(q.group(2)), t[-1], [(1-w)*np.array(f[j][k-1], float) + w*np.array(f[j][k], float) for j in (1, 3, 4)]


bad = 0
for c, (dip, top, opt) in CASES.items():
    d = D + "/" + c
    write(d, plane(dip, top))
    out = {}
    for sub, o in (("dense", ""), ("hm", " -use_hmatrix 4")):
        rc, log = run(d, sub, opt + o)
        if rc:
            sys.exit("test_fd3d_hmatrix: FAIL (%s, %s: exit code %d)" % (c, sub, rc))
        out[sub] = result(d, sub, log)
    a, b = out["dense"], out["hm"]
    dev = [abs(b[k]/a[k] - 1.0) for k in (1, 2)] + [np.linalg.norm(q - p)/(np.linalg.norm(p) + 1e-300) for p, q in zip(a[4], b[4])]
    ok = np.all(np.isfinite(dev)) and max(dev) < TOL and a[1] > 0.1 and "columns compared" in log and min(a[3], b[3]) > T1
    bad += not ok
    print("%-8s: gate %.2e dense %.2e hm; peak %.4g m/s, mean slip %.4g m; relative differences peak %.1e slip %.1e, final tau %.1e slip %.1e sigma %.1e  %s"
          % (c, a[0], b[0], a[1], a[2], *dev, "ok" if ok else "BAD"))
write(D + "/two", plane(90.0, 5000.0) + plane(90.0, 5000.0, 6000.0, 1))
rc, log = run(D + "/two", "hm", "-full_space 1 -use_hmatrix 4")
ok = rc != 0 and "several 3-D planes" in log
bad += not ok
print("two planes with -use_hmatrix: %s" % ("refused, ok" if ok else "NOT refused, BAD"))
print("test_fd3d_hmatrix: " + ("FAIL" if bad else "PASS"))
sys.exit(1 if bad else 0)
