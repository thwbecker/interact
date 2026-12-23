#!/bin/sh
# Curved in-plane fault with rate-and-state friction and normal stress changes, whole plane: the seamount of Romanet and Ozawa (2021, BSSA 112,
# 78-97, Figures 4 to 6), one rupture on y = A exp(-(x - 7 km)^2 / km^2), x 0 to 10.24 km. Their Table 1: a 0.012, b 0.015, Dc 10 mm, sigma 100 MPa,
# mu 40 GPa, cs 3464, cp 6000 m/s, f0 0.6 at 1e-9 m/s, 10 m elements. The start is not in the paper but in the code it names (github.com/sozawa94/fd2d, rsf.f90):
# elastic shear stress 58 MPa + 15 MPa exp(-(r / km)^2) about (2 km, y = 0), state variable psi = f0 + b ln(V0 theta / Dc) = 0.5 everywhere, no loading.
# The bump is put at -A: slip here has the opposite sense, so their normal stress increase on the near flank needs the mirrored profile (QD at 40 m: 0.7 percent
# rms against theirs; 9.6 with the bump on the wrong side).
# usage: run_romanet2021.sh [dx_m 20] [A_m 300, negative: bump to the other side] [parts "f q"] [mpi "mpirun -np 8"] [extra] [tag]
# output fd_checks/romanet2021/A<A>_dx<dx><tag>/fd, /qd; then plot_romanet2021.py <that directory>
dx=${1-20}; A=${2-300}; parts=${3-f q}; mpi=${4-mpirun -np 8}; extra=${5-}; tag=${6-}
bin=`pwd`/bin/rsf_solve
[ -x $bin ] || { echo "run from the repository root (bin/rsf_solve not found)"; exit 1; }
out=fd_checks/romanet2021/A${A}_dx$dx$tag; mkdir -p $out; cd $out
python3 - $dx $A << 'PY'
import sys, math
dx, A = float(sys.argv[1]), float(sys.argv[2]); n = int(round(10240/dx))
a, b, f0, V0, Dc, sig, eta, psi = 0.012, 0.015, 0.6, 1e-9, 0.01, 100e6, 0.5*40e9/3464, 0.5
y = lambda x: -A*math.exp(-((x - 7000)/1000)**2)
with open("geom.in", "w") as g, open("rsf_ab.in", "w") as r, open("rsf_ic.in", "w") as ic:
    for i in range(n):
        x0, x1 = i*dx, (i + 1)*dx; ex, ey = x1 - x0, y(x1) - y(x0); xc, yc = (x0 + x1)/2, (y(x0) + y(x1))/2
        S = 58e6 + 15e6*math.exp(-((xc - 2000)**2 + yc**2)/1e6)
        lv = math.log(V0) + (S/sig - psi)/a                                  # psi + a ln(V / V0) = (S - eta V) / sigma
        for _ in range(60):
            V = math.exp(lv); lv -= (sig*(psi + a*(lv - math.log(V0))) + eta*V - S)/(sig*a + eta*V)
        V = math.exp(lv)
        g.write(f"{xc:.10e} {yc:.10e} 0 {math.degrees(math.atan2(ex, ey)):.10f} 90 {math.hypot(ex, ey)/2:.10e} 0 0\n")
        r.write(f"{a} {b}\n"); ic.write(f"{S - eta*V:.10e} {V:.10e}\n")
m = [int(round((k + 0.5)*10240/16/dx - 0.5)) for k in range(16)]
open("stations.idx", "w").write(",".join(map(str, m)) + "\n"); open("stations.in", "w").write("".join(f"s{k:02d} {i}\n" for k, i in enumerate(m)))
PY
common="-geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -full_space 1 -calc_sigma_dot 1 -dc 0.01 -sigma_init 100e6 -v0 1e-9 -f0 0.6 \
  -vpl 0 -shear_modulus 4.0e10 -s_wave_speed 3464 -rtol 1e-6 -stop_time_yr 3.9e-7 -track_events 1 -vel_event 1e-3 $extra"
for p in $parts; do case $p in
  f) mkdir -p fd; ( cd fd && $mpi $bin $common -fd_mode 1 -fd_stations `cat ../stations.idx` > run.log 2>&1 ); echo "fd: rc $?"; grep 'rsf_fd: phase' fd/run.log | cut -c1-170 ;;
  q) mkdir -p qd; ( cd qd && $mpi $bin $common -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1e-9 > run.log 2>&1 ); echo "qd: rc $?" ;;
esac; done
