#!/usr/bin/env python3
"""
compare_ve3d_uniform.py: interact (ve_uniform_3d) against PSGRN/PSCMP
for one case of the 3-D uniform-Maxwell benchmark.

Reads case_<case>.txt, times.in, int_<case>_disp.dat,
int_<case>_stress.dat (interact; km and Pa, displacements converted to
m here) and out_<case>/{U,S}_*.dat (PSCMP; m and Pa, rows = PSGRN time
samples, columns = stations in the order of sta.in).

Frames: interact x east, y north, z up; PSCMP x north, y east, z down.
  ux = U_east, uy = U_north, uz = -U_down
  sxx = S_ee, syy = S_nn, sxy = S_ne, (sxz, syz, szz vanish at the
  free surface and are not compared)

Metrics, per output time that PSCMP sampled (PSGRN samples at
k twin/(nt - 1)):
  coseismic:   max |u_int - u_ps| / max |u_ps(0)|, same for stress,
               all stations
  postseismic: the change since t = 0, max |du_int - du_ps| /
               max |du_ps(t_last)|, same for stress, for all stations
               and for the stations at least near_km from the surface
               projection of the fault
PSCMP prints four significant digits, so the comparison floor is
about 1e-3 of each field's local value.  Stations closer than near_km
to the fault outline (surface projection) are reported separately and
excluded from the pass criterion (default 5 km: next to the fault
ends PSGRN's viscoelastic Green's functions converge slowly).

Pass criterion (exit 0): coseismic misfits below tol_co, postseismic
misfits at the stations beyond near_km below tol, for displacement
and stress.

The interact run must use the same postseismic smoothing as PSGRN
(ve_uniform_3d t_rise, from psgrn_rise_time.py); without it the
early postseismic misfit is of order 0.1.

usage: compare_ve3d_uniform.py case [tol] [plot] [near_km] [tol_co]
       defaults                -    0.01  1      5         1e-3
"""
import sys
import numpy as np

case = sys.argv[1] if len(sys.argv) > 1 else "ss"
tol = float(sys.argv[2]) if len(sys.argv) > 2 else 0.01
plot = int(sys.argv[3]) if len(sys.argv) > 3 else 1
near_km = float(sys.argv[4]) if len(sys.argv) > 4 else 5.0
tol_co = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-3

par = dict(l.split() for l in open(f"case_{case}.txt"))
nt, twin = int(par["nt"]), float(par["twin"])
sta = np.loadtxt("sta.in")
nsta = len(sta)
tout = np.atleast_1d(np.loadtxt("times.in"))


def ps(name):
    d = np.loadtxt(f"out_{case}/{name}", skiprows=1, ndmin=2)
    return d[:, 0]/365.25, d[:, 1:]


tps, ue = ps("U_east.dat"); _, un = ps("U_north.dat"); _, ud = ps("U_down.dat")
# PSCMP prints the sample times to four digits; PSGRN samples at
# exactly k twin/(nt - 1), so the times are reconstructed from the index
if nt > 1:
    assert len(tps) == nt, "PSCMP time-sample count differs from nt"
    assert np.allclose(tps, np.arange(nt)*twin/(nt - 1), atol=2e-3*twin)
    tps = np.arange(nt)*twin/(nt - 1)
_, see = ps("S_ee.dat"); _, snn = ps("S_nn.dat"); _, sne = ps("S_ne.dat")
assert ue.shape[1] == nsta, "station count mismatch"
U_ps = np.stack([ue, un, -ud], axis=2)          # (nt, nsta, 3)
S_ps = np.stack([see, sne, snn], axis=2)        # sxx, sxy, syy

di = np.loadtxt(f"int_{case}_disp.dat")
si = np.loadtxt(f"int_{case}_stress.dat")
U_in = {t: 1e3*di[np.isclose(di[:, 0], t)][:, 4:7] for t in tout}
S_in = {t: si[np.isclose(si[:, 0], t)][:, [4, 5, 7]] for t in tout}
for t in tout:
    assert len(U_in[t]) == nsta and np.allclose(di[np.isclose(di[:, 0], t)][:, 1:3], sta[:, :2])

common = [t for t in tout if np.min(np.abs(tps - t)) < 1e-6]
if len(common) == 0:
    sys.exit("no PSCMP sample coincides with an output time")
ip = {t: int(np.argmin(np.abs(tps - t))) for t in common}

# distance of each station to the surface projection of the fault,
# from points sampled over every patch of the interact geometry
g = np.loadtxt(f"geom_{case}.in", ndmin=2)
ab = np.linspace(-1.0, 1.0, 5)
A, B = [a.ravel() for a in np.meshgrid(ab, ab)]
pts = []
for x, y, z, strike, dip, hl, hw in g[:, :7]:
    ph, de = np.deg2rad(strike), np.deg2rad(dip)
    sv = np.array([np.sin(ph), np.cos(ph)])
    dv = np.array([np.cos(ph)*np.cos(de), -np.sin(ph)*np.cos(de)])
    pts.append(np.array([x, y]) + np.outer(A*hl, sv) + np.outer(B*hw, dv))
pts = np.vstack(pts)
dist = np.min(np.hypot(sta[:, 0, None] - pts[None, :, 0], sta[:, 1, None] - pts[None, :, 1]), axis=1)
far = dist >= near_km

su0 = np.max(np.abs(U_ps[ip[common[0]]]))
ss0 = np.max(np.abs(S_ps[ip[common[0]]]))
res = []
print(f"case {case}: {nsta} stations, max |u(0)| {su0:.4f} m, max |s(0)| {ss0/1e6:.4f} MPa")
print("   t/tM   disp misfit   stress misfit   (of the coseismic maxima)")
for t in common:
    eu = np.max(np.abs(U_in[t] - U_ps[ip[t]]))/su0
    es = np.max(np.abs(S_in[t] - S_ps[ip[t]]))/ss0
    res.append((t, eu, es))
    print(f"  {t:6.2f}   {eu:10.2e}    {es:10.2e}")
cos_u, cos_s = res[0][1], res[0][2]
post = [t for t in common if t > 0]
if post:
    tl = post[-1]
    dps_u = U_ps[ip[tl]] - U_ps[ip[common[0]]]
    dps_s = S_ps[ip[tl]] - S_ps[ip[common[0]]]
    sdu, sds = np.max(np.abs(dps_u)), np.max(np.abs(dps_s))
    print(f"postseismic change by t = {tl:g} tM: max |du| {sdu:.4f} m "
          f"({sdu/su0:.1%} of coseismic), max |ds| {sds/1e6:.4f} MPa ({sds/ss0:.1%})")
    print(f"   t/tM   du misfit             ds misfit             (of the change at the last time)")
    print(f"          all     >= {near_km:g} km      all     >= {near_km:g} km   ({np.sum(~far)} of {nsta} stations closer)")
    worst_pu = worst_ps = 0.0
    for t in post:
        du_i = U_in[t] - U_in[common[0]]
        du_p = U_ps[ip[t]] - U_ps[ip[common[0]]]
        ds_i = S_in[t] - S_in[common[0]]
        ds_p = S_ps[ip[t]] - S_ps[ip[common[0]]]
        eu_all = np.max(np.abs(du_i - du_p))/sdu
        es_all = np.max(np.abs(ds_i - ds_p))/sds
        eu = np.max(np.abs(du_i - du_p)[far])/sdu
        es = np.max(np.abs(ds_i - ds_p)[far])/sds
        worst_pu, worst_ps = max(worst_pu, eu), max(worst_ps, es)
        print(f"  {t:6.2f}   {eu_all:8.2e}  {eu:8.2e}    {es_all:8.2e}  {es:8.2e}")
else:
    worst_pu = worst_ps = 0.0
    print("coseismic only (PSGRN nt = 1)")
ok = (max(cos_u, cos_s) < tol_co) and (max(worst_pu, worst_ps) < tol)
print(f"compare_ve3d_uniform {case}: coseismic {cos_u:.2e} / {cos_s:.2e} (tol {tol_co}), "
      f"postseismic beyond {near_km:g} km {worst_pu:.2e} / {worst_ps:.2e} (tol {tol}) "
      f"(disp / stress): " + ("PASS" if ok else "FAIL"))

if plot and post:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    # profile across the strike at y = 10 km (off the fault centre, so
    # that no component vanishes by symmetry): postseismic displacement
    # change and total surface stress
    yp = 10.0
    row = np.where(np.isclose(sta[:, 1], yp))[0]
    fig, axs = plt.subplots(2, 3, figsize=(14, 7.5))
    cm = plt.get_cmap("viridis")
    t0 = common[0]
    for k, lab in enumerate(["u_x", "u_y", "u_z"]):
        ax = axs[0, k]
        for i, t in enumerate(post):
            col = cm(i/max(len(post) - 1, 1))
            ax.plot(sta[row, 0], (U_ps[ip[t]] - U_ps[ip[t0]])[row, k], "o", color=col, ms=4, mfc="none")
            ax.plot(sta[row, 0], (U_in[t] - U_in[t0])[row, k], "-", color=col, lw=1, label=f"{t:g} tM")
        ax.set_xlabel(f"x (east) [km], y = {yp:g} km"); ax.set_ylabel(f"{lab}(t) - {lab}(0) [m]")
        if k == 0:
            ax.legend(fontsize=7)
    for k, lab in enumerate(["s_xx", "s_xy", "s_yy"]):
        ax = axs[1, k]
        for i, t in enumerate(common):
            col = cm(i/max(len(common) - 1, 1))
            ax.plot(sta[row, 0], S_ps[ip[t]][row, k]/1e6, "o", color=col, ms=4, mfc="none")
            ax.plot(sta[row, 0], S_in[t][row, k]/1e6, "-", color=col, lw=1)
        ax.set_xlabel(f"x (east) [km], y = {yp:g} km"); ax.set_ylabel(f"{lab}(t) [MPa], t = 0 to {common[-1]:g} tM")
    fig.suptitle(f"uniform Maxwell half-space, {case}: interact ve_uniform_3d (lines) vs PSGRN/PSCMP (symbols)")
    fig.tight_layout()
    fig.savefig(f"ve3d_uniform_{case}.png", dpi=130)
    print(f"wrote ve3d_uniform_{case}.png")
sys.exit(0 if ok else 1)
