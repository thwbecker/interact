#!/usr/bin/env python3
"""rsf_solve's FD marcher with rate-and-state friction against the exact linear response of steady sliding (stab.c, stab_exact.py): error of the slip-rate history against element size, both sides of the
critical wavelength, the step ratio -fd_cfl and the step multiple. Compiles stab with the FD sources in src/rsf_solve (objects/tdd_coeff.o needed: make bin/rsf_solve). usage (repository root): run_stab.py [quick|cfl|steps] [threads]"""
import os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
from stab_exact import response
exe = os.path.join(os.environ.get("TMPDIR", "/tmp"), "stab_%d" % os.getpid())
def build():
    c = ["src/rsf_solve/%s.c" % n for n in "fd_opts fd_fft fd_kernels fd_hpdwn fd_hpcdh fd_series_coeffs fd_tables fd_segments fd_march fd_band".split()]   # the sources: objects/ may be older than the headers
    subprocess.check_call(["gcc", "-O3", "-march=x86-64-v3", "-fcx-limited-range", "-fopenmp", "-w", "-DUSE_DOUBLE_PRECISION", "-Isrc/includes", here + "/stab.c"] + c + ["objects/tdd_coeff.o", "-o", exe, "-llapack", "-lblas", "-lgfortran", "-lm"])
def run(mode, V0, r, dx, cfl, k, nl, T, law=1):
    e = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    o = subprocess.check_output([exe] + [str(x) for x in (mode, V0, r, dx, cfl, k, nl, T, law)], text=True, env=e).split("\n")
    d = np.array([[float(x) for x in l.split()] for l in o[1:] if l]); y = response(d[:, 0], mode, V0, float(o[0].split()[2]))
    return np.sqrt(np.mean((d[:, 1] - y)**2)/np.mean(y**2)), d[:, 3].max()/abs(y).max()
what = sys.argv[1] if len(sys.argv) > 1 else "quick"; nt = int(sys.argv[2]) if len(sys.argv) > 2 else 4; J = []
for m in (2, 3):
    if what == "quick":
        J += [(m, V, 1.5, dx, .5, 1, 1, T) for V, T in ((.01, 8.), (.1, 3.), (1., 1.5)) for dx in (200., 100., 50.)] + [(m, .01, r, 50., .5, 1, 1, 12.) for r in (.8, .95, 1.05, 1.2, 4.)] + [(m, .1, 1.5, dx, .5, 1, 1, 3., 2) for dx in (100., 50.)]
    elif what == "cfl":
        J += [(m, V, 1.5, dx, c, 1, 1, T) for V, T in ((.01, 8.), (.1, 3.), (1., 1.5)) for dx in (100., 50.) for c in (.42, .46, .48, .5, .52, .54, .58)]
    else:
        J += [(m, V, 1.5, 100., .5, k, 1, T) for V, T, K in ((.003, 20., (1, 8, 17, 43)), (.01, 8., (1, 2, 5, 13)), (.1, 3., (1, 2, 4))) for k in K]
build(); worst = 0.
print("mode V0 lambda/lambda_cr dx cfl k (law 2: slip law): rms error of the amplitude, relative; other shapes")
with ThreadPoolExecutor(nt) as p:
    for j, r in zip(J, p.map(lambda j: run(*j), J)):
        print("%d %-5g %.2f %3.0f %.2f %2d%s: %.4f %.1e" % (j[0], j[1], j[2], j[3], j[4], j[5], " law 2" if len(j) > 8 else "", *r), flush=True)
        if j[3] == 50. and j[1] <= .1: worst = max(worst, r[0])
os.remove(exe)
if what == "quick": print("PASS" if worst < .01 else "FAIL", "(largest error at 50 m, V0 <= 0.1 m/s: %.4f, limit 0.01)" % worst)
