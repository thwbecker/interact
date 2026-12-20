#!/bin/sh
# QD against FD for single 2-D faults of different orientation, all with the BP3 friction (a 0.010
# to 0.025, b 0.015, L 8 mm, sigma 50 MPa, f0 0.6, V0 1e-6, rho 2670, cs 3464, nu 0.25).
#
# cs (cross sections, half plane, back-slip at Vp = 1e-9 m/s, 40 km of rate and state from the surface):
#   ss90   vertical strike-slip fault, antiplane (BP1 geometry)
#   th90, th60, th45, th30   thrust faults dipping 90, 60, 45, 30 degrees from horizontal (0, 30, 45,
#          60 degrees from vertical), in-plane, normal stress coupled (BP3, via run_bp3.sh)
# mv (map view, full plane, in-plane): a strike-slip fault of 80 km (velocity weakening between 20 and
#   60 km, a = 0.010, rising to 0.025 over 3 km and velocity strengthening beyond), no back-slip,
#   loaded by a constant far-field deviatoric stress rate s whose maximum compression makes an angle
#   theta with the fault: shear rate s sin(2 theta), normal rate -s cos(2 theta) (compression
#   positive; -rsf_stress_rate_file, -calc_sigma_dot 1):
#   mv45   theta 45: maximum shear, normal stress constant
#   mv30   theta 30: fault rotated towards the compression axis, normal stress decreasing (unclamping)
#   mv60   theta 60: fault rotated away from it, normal stress increasing (clamping)
#   In a full plane a straight fault's own slip changes no normal stress, so theta enters only
#   through the two loading rates. s default 1.6e-3 Pa/s (about 0.05 MPa/yr, similar to the back-slip
#   stressing of the cross sections); over 1000 yr the normal stress changes by -/+ 25 MPa at
#   theta 30/60.
#
# usage: fully_dynamic/benchmarks/run_orient2d.sh [cases] [dz_m] [tend_yr] [s_Pa_per_s] [mpi]
#   cases "ss90 th90 th60 th45 th30 mv45 mv30 mv60" (default all), dz 100, tend 1500 (cs) and
#   min(tend, 1000) (mv), s 1.6e-3, mpi "" (e.g. "mpirun -np 4" for the FD runs of the mv cases).
# Output: fd_checks/orient2d/orient2d_<case>_dz<dz>/qd, /fd (th cases: fd_checks/bp3/bp3_thrust_<dip>_dz<dz>), then
#   python3 fully_dynamic/benchmarks/orient2d_summary.py [those directories]
cases=${1-ss90 th90 th60 th45 th30 mv45 mv30 mv60}
dz=${2-100}
tend=${3-1500}
s=${4-1.6e-3}
mpi=${5-}
bin=`pwd`/bin/rsf_solve
[ -x $bin ] || { echo "run from the repository root (bin/rsf_solve not found)"; exit 1; }
here=`pwd`
for c in $cases; do
  case $c in
    th*)
      dip=${c#th}
      fully_dynamic/benchmarks/run_bp3.sh $dip thrust $dz $tend "q f" > /dev/null
      echo "$c: fd_checks/bp3/bp3_thrust_${dip}_dz$dz"
      ;;
    ss90)
      out=fd_checks/orient2d/orient2d_ss90_dz$dz
      mkdir -p $out/qd $out/fd
      python3 - $dz $out << 'PY'
import sys
dz, out = float(sys.argv[1]), sys.argv[2]
Wf, H, h, a0, amax, b = 40e3, 15e3, 3e3, 0.010, 0.025, 0.015
n = int(round(Wf/dz))
with open(f"{out}/geom.in", "w") as g, open(f"{out}/rsf_ab.in", "w") as r, open(f"{out}/rsf_ic.in", "w") as ic:
    for i in range(n):
        z = (i + 0.5)*dz
        a = a0 if z < H else (a0 + (amax - a0)*(z - H)/h if z < H + h else amax)
        g.write(f"0.0 {-z!r} 0 0 -90 {dz/2!r} 0 0\n")      # dip -90 selects antiplane
        r.write(f"{a:.6f} {b:.6f}\n")
        ic.write("2.6546122e+07 1.0e-09\n")
PY
      lmax=`python3 -c "print(int(6000*50/$dz))"`
      common="-geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -dc 0.008 -sigma_init 50e6 \
        -v0 1e-6 -f0 0.6 -vpl 1e-9 -shear_modulus 3.2038e10 -s_wave_speed 3464 -rtol 1e-6 -stop_time_yr $tend \
        -track_events 1 -vel_event 1e-3 -dt_monitor_yr 50 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1"
      ( cd $out/qd && $bin $common > run.log 2>&1 )
      ( cd $out/fd && $bin $common -fd_mode 1 -fd_lmax $lmax > run.log 2>&1 )
      echo "$c: $out"
      ;;
    mv*)
      th=${c#mv}
      te=`python3 -c "print(min($tend, 1000))"`
      out=fd_checks/orient2d/orient2d_mv${th}_dz$dz
      mkdir -p $out/qd $out/fd
      python3 - $dz $th $s $out << 'PY'
import sys, numpy as np
dz, th, s, out = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
L, a0, amax, b = 80e3, 0.010, 0.025, 0.015
n = int(round(L/dz))
t2 = np.radians(2.0*th)
tdot, sdot = s*np.sin(t2), -s*np.cos(t2)
with open(f"{out}/geom.in", "w") as g, open(f"{out}/rsf_ab.in", "w") as r, open(f"{out}/rsf_ic.in", "w") as ic, \
     open(f"{out}/stress_rate.in", "w") as sr:
    for i in range(n):
        x = (i + 0.5)*dz
        d = min(abs(x - 20e3), abs(x - 60e3)) if (x < 20e3 or x > 60e3) else 0.0
        a = a0 if d == 0.0 else (a0 + (amax - a0)*d/3e3 if d < 3e3 else amax)
        g.write(f"{x!r} 0.0 0 90 90 {dz/2!r} 0 0\n")        # in-plane segment along x
        r.write(f"{a:.6f} {b:.6f}\n")
        ic.write("2.6546122e+07 1.0e-09\n")
        sr.write(f"{tdot:.9e} {sdot:.9e}\n")
print(f"mv theta {th:g}: {n} elements, shear rate {tdot:.4e} Pa/s, normal rate {sdot:.4e} Pa/s")
PY
      common="-geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -rsf_stress_rate_file ../stress_rate.in \
        -full_space 1 -calc_sigma_dot 1 -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 -vpl 0 -shear_modulus 3.2038e10 \
        -s_wave_speed 3464 -rtol 1e-6 -stop_time_yr $te -track_events 1 -vel_event 1e-3 -dt_monitor_yr 50 \
        -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1"
      ( cd $out/qd && $bin $common > run.log 2>&1 )
      ( cd $out/fd && $mpi $bin $common -fd_mode 1 > run.log 2>&1 )
      echo "$c: $out"
      ;;
    *) echo "unknown case $c" ;;
  esac
done
