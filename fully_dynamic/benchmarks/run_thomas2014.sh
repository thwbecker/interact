#!/bin/sh
# The standard rate-and-state case of Thomas, Lapusta, Noda and Avouac (2014, JGR 119, 1986-2004;
# after Kaneko et al., 2010): a 240 km antiplane (mode III) fault in a whole space, two velocity
# weakening segments of 72.5 km (a - b = -0.005) between velocity-strengthening ends of 40 km
# (a - b = 0.020) and a 15 km velocity-strengthening patch in the middle, sigma 50 MPa, L 8 mm,
# loading at 50 mm/yr from beyond the ends, run QD and with dynamic phases (FD) to compare event
# slip, stress drop, rupture speed and peak slip rate (their Figures 2 to 4).
#
# Domain: they replicate the fault periodically; Kaneko et al. (2010, Nat. Geosci. 3, 363-369, supplement S2.1), whose
# set-up they follow, give a period of 480 km, friction on the central 240 km and the slip rate Vpl on the rest. Here the
# fault is finite in a whole space with back-slip loading (steady slip Vpl beyond the ends); copies 3 adds the neighbours
# at +-480 km (changes the mean stress before the first event by less than 0.01 MPa). Their Table 1 gives the ends as
# 40 km of velocity strengthening each, the text 80 km; their Figure 2 shows 40. Middle patch a - b = 0.004 as in their
# Figures 2 and 5 (0.002 in Figure 1c and Table 1); fourth argument. Initial shear stress as theirs (26.1 MPa at the ends,
# 28.2 MPa in the middle patch, 28.5 and 28.8 MPa in the left and right weakening segments). Initial slip rate and state are
# not stated; a uniform slip rate makes the first event start on the left, theirs starts on the right.
# mode: antiplane, as stated and as the rupture speed in their Figure 2 shows. mu: 30 GPa stated, their curves behave like about 36 GPa
# (history/fd_2d_validation.md); extra "-shear_modulus 3.6e10" sets it.
#
# usage: fully_dynamic/benchmarks/run_thomas2014.sh [dx_m] [tend_yr] [parts] [ab_mid] [mpi] [extra] [tag] [copies] [mode] [theta0]
#   dx 50 (they used 29 m; the quasi-static cohesive zone is about 280 m), tend 1500, parts "q f",
#   ab_mid 0.004, mpi "" (e.g. "mpirun -np 16", for both runs), extra rsf_solve options, tag ""
#   (appended to the output directory), copies 1 (odd; n > 1: the fault repeated every 480 km, the middle one is analysed),
#   mode anti (or inplane), theta0 initial state in s, uniform, the slip rate follows from it and the stress (default
#   L/Vpl, 5.05e6; 0: uniform slip rate Vpl instead, as in the runs before 2026-12-22).
#   QD: MPI ranks with OMP_NUM_THREADS=1; FD: one rank, OMP_NUM_THREADS=8.
# Output: fd_checks/thomas2014/thomas2014_dx<dx><tag>/qd, /fd (rsf_series.bin, events, phases); then
#   python3 fully_dynamic/benchmarks/plot_thomas2014.py fd_checks/thomas2014/thomas2014_dx<dx><tag>
dx=${1-50}
tend=${2-1500}
parts=${3-q f}
abmid=${4-0.004}
mpi=${5-}
extra=${6-}
tag=${7-}
copies=${8-1}
mode=${9-anti}
theta0=${10-5.0505e6}
bin=`pwd`/bin/rsf_solve
[ -x $bin ] || { echo "run from the repository root (bin/rsf_solve not found)"; exit 1; }
out=fd_checks/thomas2014/thomas2014_dx$dx$tag
mkdir -p $out
cd $out
python3 - $dx $abmid $copies $mode $theta0 << 'PY'
import sys, math
dx, abmid, nc, mode, th0 = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), sys.argv[4], float(sys.argv[5])
W, P = 240e3, 480e3           # friction, period
n = int(round(W/dx))
a = 0.010
vpl = 0.05/3.15576e7
with open("geom.in", "w") as g, open("rsf_ab.in", "w") as r, open("rsf_ic.in", "w") as ic:
    for i in range(n*nc):
        x = (i%n + 0.5)*dx                       # along strike, 0 .. 240 km
        xg = x + (i//n - (nc - 1)//2)*P
        if x < 40e3 or x > 200e3:
            b, tau = a - 0.020, 26.1e6           # velocity-strengthening ends
        elif 112.5e3 <= x <= 127.5e3:
            b, tau = a - abmid, 28.2e6           # middle patch
        elif x < 112.5e3:
            b, tau = 0.015, 28.5e6               # left weakening segment
        else:
            b, tau = 0.015, 28.8e6               # right weakening segment
        if mode == "inplane":                    # a segment along x
            g.write(f"{xg:.6e} 0 0 90 90 {dx/2:.6e} 0 0\n")
        else:                                    # a vertical antiplane segment (dip -90 as the BP1 set-up), at depth x + 10 km
            g.write(f"0.000000e+00 {-(xg + 10e3):.6e} 0 0 -90 {dx/2:.6e} 0 0\n")
        v = 2e-6*math.sinh(tau/(a*50e6))*math.exp(-(0.6 + b*math.log(1e-6*th0/0.008))/a) if th0 > 0 else vpl
        r.write(f"{a:.6f} {b:.6f}\n")
        ic.write(f"{tau:.8e} {v:.8e}\n")
names = ["x060", "x090", "x120", "x150", "x180"]
idx = [int(round(xx*1e3/dx - 0.5)) + (nc - 1)//2*n for xx in (60, 90, 120, 150, 180)]
open("stations.in", "w").write("".join(f"{nm} {i}\n" for nm, i in zip(names, idx)))
open("stations.idx", "w").write(",".join(str(i) for i in idx) + "\n")
print(f"Thomas et al. (2014) standard rate and state: {nc} x {n} elements of {dx:g} m, middle a - b {abmid:g}, {mode}, initial state {th0:g} s")
PY
st=`cat stations.idx`
common="-geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -rsf_stations ../stations.in \
  -full_space 1 -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 -vpl 1.584e-9 -shear_modulus 3.0e10 \
  -s_wave_speed 3300 -rtol 1e-6 -stop_time_yr $tend -track_events 1 -vel_event 1e-3 -dt_monitor_yr 10 \
  -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 $extra"
for p in $parts; do
  case $p in
    q) mkdir -p qd; ( cd qd && $mpi $bin $common > run.log 2>&1 ); echo "qd: rc $?" ;;
    f) mkdir -p fd; ( cd fd && $mpi $bin $common -fd_mode 1 -fd_stations $st > run.log 2>&1 ); echo "fd: rc $?" ;;
  esac
done
for p in qd fd; do
  [ -f $p/rsf_events.dat ] || continue
  echo "$p events (onset yr, merged within 0.1 yr):"
  awk '$3==1 { if(n == 0 || $2 - last > 0.1) {printf "%.2f ", $2; n++} last = $2 } END {print ""}' $p/rsf_events.dat
  grep 'rsf_fd: phase' $p/run.log 2>/dev/null | sed 's/^/  /' | cut -c1-170
done
