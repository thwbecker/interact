#!/usr/bin/env python3
"""Static consistency of the final state of a single rupture (fd_dynamic fsrup or sem2dpack).
At the end of a run the fault is at rest and the waves have left, so the stress changes must equal the
exact static half-plane solution (Crouch and Starfield, interact's tdd_coeff) of that code's own final
slip. Prints computed / static changes of shear stress and normal stress (compression positive).
Slip is taken constant on elements of h m (centre values); shear stress change is negative where
stress dropped. Needs TDD_LIB (HANDOFF.md, section 5).
usage: static_check.py dip thrust|normal eta0_m fd PREFIX | sem DIR  [h_m for sem, default 50]"""
import ctypes
import os
import sys
import numpy as np
AL, BE, RHO = 6000.0, 3464.0, 2670.0
MU = RHO*BE*BE
NU = (AL**2 - 2*BE**2)/(2*(AL**2 - BE**2))
lib = ctypes.CDLL(os.environ.get("TDD_LIB", "/tmp/tdd/libtdd.so"))
D = ctypes.c_double


def tdd(x, y, cx, cy, a, c, s):
    args = [D(x), D(y), D(cx), D(cy), D(a), D(c), D(s), ctypes.c_int(1), D(NU), D(1 - 2*NU), D(2*(1 - NU)),
            D(1/(4*np.pi*(1 - NU))), D(2*MU), D(3 - 4*NU)]
    o = [D() for _ in range(10)]
    ir = ctypes.c_int()
    lib.tdd_coeff_(*[ctypes.byref(v) for v in args], *[ctypes.byref(v) for v in o], ctypes.byref(ir))
    return o[0].value, o[4].value, o[2].value          # sxx, sxy, syy for shear slip


dip, sense, eta0, kind, path = np.radians(float(sys.argv[1])), sys.argv[2], float(sys.argv[3]), sys.argv[4], sys.argv[5]
if kind == "fd":
    a = np.loadtxt(path + "_slip.dat")
    xe, sl = a[:, 0], np.abs(a[:, 1])
    st = np.loadtxt(path + "_st.dat")[-1]
    hd = open(path + "_st.dat").readline().split()
    k = hd.index("distances")
    xo = np.array([float(v) for v in hd[k + 1:k + 5]])
    dt_o, ds_o = st[3::4] - 70e6, st[4::4] - 120e6
    dt_o = np.where(xo > xe[-1] - 1.2e3, dt_o - 11.6e6, dt_o)
else:
    h = float(sys.argv[6]) if len(sys.argv) > 6 else 50.0
    n = open(path + "/Flt05_sem2d.hdr").read().split("\n")[1].split()
    nx, nd = int(n[0]), int(n[1])
    xz = np.loadtxt(path + "/Flt05_sem2d.hdr", skiprows=4)
    x = np.hypot(xz[:, 0], xz[:, 1]) - eta0
    r = np.fromfile(path + "/Flt05_sem2d.dat", dtype=np.float32)
    m = len(r)//(nx + 2)
    f = r[:m*(nx + 2)].reshape(m, nx + 2)[:, 1:nx + 1]
    nt = m//nd
    f = f[:nt*nd].reshape(nt, nd, nx)[-1].astype(float)
    o = np.argsort(x)
    x, f = x[o], f[:, o]
    xe = (np.arange(int(round(15e3/h))) + 0.5)*h
    sl = np.abs(np.interp(xe, x, f[0]))
    sg = np.sign(f[0][np.argmax(np.abs(f[0]))])
    xo = xe[[int(q*len(xe)) for q in (0.05, 0.1, 0.25, 0.4, 0.5, 0.6, 0.75, 0.85)]]
    dt_o, ds_o = sg*np.interp(xo, x, f[2]), -np.interp(xo, x, f[3])      # sem2dpack: tension positive
h = xe[1] - xe[0]
c, s = np.cos(dip), -np.sin(dip)                       # down dip towards +x
nrm = np.array([-s, c])                                # upward normal, into the hanging wall
P = lambda e: ((e + eta0)*c, (e + eta0)*s)
io = [int(np.argmin(abs(xe - v))) for v in xo]
tau, sig = np.zeros(len(io)), np.zeros(len(io))
for q, i in enumerate(io):
    X = P(xe[i])
    self_t = None
    for j in range(len(xe)):
        C = P(xe[j])
        sxx, sxy, syy = tdd(X[0], X[1], C[0], C[1], h/2, c, s)
        tx, ty = sxx*nrm[0] + sxy*nrm[1], sxy*nrm[0] + syy*nrm[1]
        t, sn = tx*c + ty*s, tx*nrm[0] + ty*nrm[1]
        if j == i:
            self_t = t
        tau[q] += t*sl[j]
        sig[q] += -sn*sl[j]
    k = -np.sign(self_t)                               # unit slip must lower its own shear stress
    tau[q] *= k
    sig[q] *= k                                        # for slip along the driving stress ...
    # ... of which the kernel's positive sense is normal faulting if k*(t along down dip) is; the
    # shear traction t is measured along down dip, so the driving stress of normal faulting is t > 0
    if sense == "thrust":
        sig[q] *= -1
print(f"{path}: x [km]: dtau code / static [MPa] ratio | dsigma code / static [MPa] ratio")
for q in range(len(io)):
    print(f"  {xo[q]/1e3:6.2f}: {dt_o[q]/1e6:8.3f} / {tau[q]/1e6:8.3f}  {dt_o[q]/tau[q]:.4f} | {ds_o[q]/1e6:8.3f} / {sig[q]/1e6:8.3f}  {ds_o[q]/sig[q]:.4f}")
