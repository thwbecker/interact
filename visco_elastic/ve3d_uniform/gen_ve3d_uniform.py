#!/usr/bin/env python3
"""
gen_ve3d_uniform.py: inputs for the 3-D uniform-Maxwell benchmark,
interact (ve_uniform_3d) against PSGRN/PSCMP (Wang et al. 2006,
2020 version).

Medium: homogeneous half-space, vp 5.2223, vs 3.0151 km/s, rho 3300
kg/m3 (mu = lambda = 30 GPa, nu = 0.25), Maxwell in shear and elastic
in bulk everywhere, Maxwell time t_M = eta/mu = 1 yr, no gravity.

Cases (uniform slip of 1 m, step at t = 0):
  ss      vertical right-lateral strike-slip fault, strike N, 40 km
          long, surface to 16 km depth, 20 x 16 patches of 2 x 1 km
  thrust  30 deg thrust dipping E, strike N, 40 km long, 20 km down
          dip from 2 km depth (bottom 12 km), 20 x 20 patches of
          2 x 1 km

Stations: 20 x 21 surface grid, x = +-2.5 ... +-47.5 km (east),
y = -50 ... 50 km (north), so that no station sits on a fault trace.

Writes, for the case given:
  geom_<case>.in   interact patch geometry (km, full precision)
  sta.in           x y z [km] of the stations
  times.in         output times [yr]
  psgrn_<case>.inp PSGRN input (Green's functions in grn_<case>/)
  pscmp_<case>.inp PSCMP input (output in out_<case>/)
  case_<case>.txt  parameters read by compare_ve3d_uniform.py

usage: gen_ve3d_uniform.py case [nt] [twin_yr] [nr] [rmax_km] [acc] [nsub]
       defaults            -    32    15.5     121   150      0.05  1

  nt, twin  PSGRN time samples and window (nt = 1: coseismic only);
            PSGRN samples at k twin/(nt - 1), k = 0..nt-1, so the
            default puts samples every 0.5 t_M, on the output times
  nr, rmax  PSGRN distances 0..rmax km, sampling ratio 4, so the
            along-strike point-source spacing of PSCMP is
            dr_min = 2 rmax/(5 (nr - 1))
  acc       PSGRN wavenumber-integration accuracy
  nsub      PSGRN source depths per patch row (along-dip point-source
            spacing of PSCMP = patch width / nsub)
"""
import sys
import numpy as np

case = sys.argv[1] if len(sys.argv) > 1 else "ss"
nt = int(sys.argv[2]) if len(sys.argv) > 2 else 32
twin = float(sys.argv[3]) if len(sys.argv) > 3 else 15.5
nr = int(sys.argv[4]) if len(sys.argv) > 4 else 121
rmax = float(sys.argv[5]) if len(sys.argv) > 5 else 150.0
acc = float(sys.argv[6]) if len(sys.argv) > 6 else 0.05
nsub = int(sys.argv[7]) if len(sys.argv) > 7 else 1

KM = 111.19492664455873        # km per degree on the PSCMP sphere (R = 6371 km)
YR = 365.25*86400.0
vp, vs, rho = 5.2223, 3.0151, 3300.0
mu = rho*(vs*1e3)**2
lam = rho*(vp*1e3)**2 - 2.0*mu
nu = lam/(2.0*(lam + mu))
tm = 1.0                       # Maxwell time [yr]
eta = mu*tm*YR
slip = 1.0                     # m

if case == "ss":
    L, W, top, dip = 40.0, 16.0, 0.0, 90.0
    nl, nw = 20, 16
    mode = 0                   # interact strike slip
    s_int = -1.0               # right-lateral in interact's sign (checked
                               # against PSCMP at t = 0 by the compare script)
    pscmp_slip = (-slip, 0.0)  # PSCMP: slip_stk > 0 is left-lateral
elif case == "thrust":
    L, W, top, dip = 40.0, 20.0, 2.0, 30.0
    nl, nw = 20, 20
    mode = 1                   # interact dip slip
    s_int = 1.0                # thrust in interact's sign (checked as above)
    pscmp_slip = (0.0, -slip)  # PSCMP: slip_ddip > 0 is normal faulting
else:
    sys.exit("case must be ss or thrust")

dl, dw = L/nl, W/nw
sd, cd = np.sin(np.deg2rad(dip)), np.cos(np.deg2rad(dip))
if abs(cd) < 1e-15:
    cd = 0.0
# interact geometry: x east, y north, z up; strike N, dip towards E;
# x y z strike dip half-length half-width group
with open(f"geom_{case}.in", "w") as f:
    for i in range(nl):
        for j in range(nw):
            s = -L/2 + (i + 0.5)*dl
            d = (j + 0.5)*dw
            f.write(f"{d*cd:.16e} {s:.16e} {-(top + d*sd):.16e} 0 {dip:.16e} "
                    f"{dl/2:.16e} {dw/2:.16e} 0\n")
# stations
xs = np.concatenate([-(2.5 + 5*np.arange(10))[::-1], 2.5 + 5*np.arange(10)])
ys = -50.0 + 5.0*np.arange(21)
sta = np.array([(x, y) for y in ys for x in xs])
np.savetxt("sta.in", np.column_stack([sta, np.zeros(len(sta))]), fmt="%.10f")
times = np.array([0, 0.5, 1, 2, 3, 5, 8, 12])
np.savetxt("times.in", times, fmt="%g")

# PSGRN: nsub source depths per patch row at the midpoints of the
# sub-rows.  PSGRN 2020 reads "nzs zs1 zs2" as the EDGES of the depth
# range and places the sources at zs1 + (k + 1/2)(zs2 - zs1)/nzs
# (psggetinp.f), so the fault's top and bottom depths are given here
nzs = nw*nsub
zs1, zs2 = top, top + W*sd
dz = (zs2 - zs1)/nzs
tdays = twin*365.25
with open(f"psgrn_{case}.inp", "w") as f:
    f.write(f"""        0.0       1
  {nr}   0.0    {rmax:.1f}   4.0
  {nzs}   {zs1:.6f}   {zs2:.6f}
 {nt}   {tdays:.4f}
 {acc}
 0.00
 './grn_{case}/'
 'uz'  'ur'  'ut'
 'szz' 'srr' 'stt' 'szr' 'srt' 'stz'
 'tr'  'tt'  'rot' 'gd'  'gr'
  2
1       0.0       {vp:.4f}    {vs:.4f}    {rho:.1f}     0.0E+00    {eta:.6E}    1.000
2     100.0       {vp:.4f}    {vs:.4f}    {rho:.1f}     0.0E+00    {eta:.6E}    1.000
""")
# PSCMP: irregular stations (lat = y/KM, lon = x/KM), all time series
lines = []
for k in range(0, len(sta), 5):
    lines.append(" ".join(f"({y/KM:.8f}, {x/KM:.8f})" for x, y in sta[k:k+5]))
with open(f"pscmp_{case}.inp", "w") as f:
    f.write(f"""  0
 {len(sta)}
""" + "\n".join(lines) + f"""
 0   0.0  0.0  -1.0
 0   0.700  0.500  90.000  30.000   90.000    0.1E+07   -0.5E+07   -1.0E+07
'./out_{case}/'
  1                1               1
  'U_north.dat'    'U_east.dat'    'U_down.dat'
  1            1            1            1             1            1
  'S_nn.dat'   'S_ee.dat'   'S_dd.dat'   'S_ne.dat'    'S_ed.dat'   'S_dn.dat'
  0               0               0                0              0
  'Tilt_n.dat'    'Tilt_e.dat'    'Rotation.dat'   'geoid.dat'    'Gravity.dat'
  0
  1
 './grn_{case}/'
 'uz'  'ur'  'ut'
 'szz' 'srr' 'stt' 'szr' 'srt' 'stz'
 'tr'  'tt'  'rot' 'gd'  'gr'
  1   0.0  0.0
 1   {-L/2/KM:.8f}  0.00000000  {top:.4f}  {L:.2f}  {W:.2f}  0.00  {dip:.2f}  {nl}  {nw}  0.00
""")
    for i in range(nl):
        for j in range(nw):
            f.write(f"   {(i+0.5)*dl:8.3f} {(j+0.5)*dw:8.3f}   {pscmp_slip[0]:.4f}  {pscmp_slip[1]:.4f}   0.0000\n")
with open(f"case_{case}.txt", "w") as f:
    f.write(f"case {case}\nmode {mode}\nslip_int {s_int*slip*1e-3:.16e}\n"
            f"mu {mu:.10e}\nnu {nu:.16f}\ntm {tm}\nnt {nt}\ntwin {twin}\n")
print(f"gen_ve3d_uniform: {case}: {nl*nw} patches, {len(sta)} stations, "
      f"PSGRN {nr} distances to {rmax} km, {nzs} depths {zs1+dz/2:.3f}-{zs2-dz/2:.3f} km, "
      f"nt {nt} over {twin} yr; mu {mu:.6e} nu {nu:.6f} eta {eta:.6e}")
