#!/bin/bash
# the step multiple factor -fd_xi (default 0.25) in cycles: BP3 30 degrees 200 m to 400 yr; whole-plane in-plane and antiplane set-up (100 m) to 40 yr / 31 yr. usage: run.sh threads "case xi [cfl]" ...
cd /home/twb/progs/src/interact/fd_checks/xi_test; export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1; shift; b=$PWD/../build_floor/bin/rsf_solve
for c in "$@"; do read s x f <<< "$c"; f=${f:-0.5}; o=${s}_xi${x}_cfl$f; mkdir -p $o/fd; case $s in
bp3) r=../dwn_vs_cdh/cyc_ref; cp $r/{geom.in,rsf_ab.in,rsf_ic.in,rsf_vpl.in,stations.in,stations.idx} $o/; A="-rsf_vpl_file ../rsf_vpl.in -shear_modulus 3.2038e10 -s_wave_speed 3464 -stop_time_yr 400 -calc_sigma_dot 1";;
inpl|anti) r=../cfl_test/${s}_0.5; cp $r/{geom.in,rsf_ab.in,rsf_ic.in,stations.in,stations.idx} $o/; T=39.95; [ $s = anti ] && T=31; A="-full_space 1 -vpl 1.584e-9 -shear_modulus 3.0e10 -s_wave_speed 3300 -stop_time_yr $T";; esac
( cd $o/fd; nice -n 6 $b -geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -rsf_stations ../stations.in -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 -rtol 1e-6 -track_events 1 -vel_event 1e-3 -dt_monitor_yr 50 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 $A \
 -fd_mode 1 -fd_cfl $f -fd_xi $x -fd_stations $(cat ../stations.idx) > run.log 2>&1 )
echo "$c: $(grep 'phase [0-9]*: t' $o/fd/run.log | sed -E 's/.*: t ([0-9.]+) yr, ([0-9]+) steps.*rate ([0-9.]+) .*mean slip ([0-9.]+).*wall ([0-9.]+).*/\1 n\2 \3 \4 w\5;/' | tr '\n' ' ')"; done
