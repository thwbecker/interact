#!/bin/bash
# the fine step -fd_cfl around its default 0.5 against independent solutions. usage: run.sh threads "A30 0.48" "A30_m2 0.48" "inpl 0.48" "anti 0.48" ...
cd /home/twb/progs/src/interact/fd_checks/cfl_test; export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1; shift; b=$PWD/../build_floor/bin/rsf_solve
for c in "$@"; do read s f <<< "$c"; case $s in
A30*) o=../bp3_state/$s/rsf_cfl$f; mkdir -p $o; ( cd $o; nice -n 6 $b -geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -rsf_sigma_file ../rsf_sigma.in -rsf_vpl_file ../rsf_vpl.in -rsf_stations ../stations.in -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 \
 -shear_modulus 3.2038e10 -s_wave_speed 3464 -rtol 1e-6 -stop_time_yr 2.5e-4 -track_events 1 -vel_event 1e-3 -dt_monitor_yr 50 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 -calc_sigma_dot 1 -fd_mode 1 -fd_cfl $f -fd_stations $(cat ../stations.idx) > run.log 2>&1 );;
inpl|anti) r=../thomas2014/thomas2014_dx100_inpl; T=39.95; [ $s = anti ] && r=$(ls -d ../thomas2014/thomas2014_dx100_G36 ../thomas2014/thomas2014_dx100 2>/dev/null | head -1) && T=42; o=${s}_$f; mkdir -p $o/fd; cp $r/{geom.in,rsf_ab.in,rsf_ic.in,stations.in,stations.idx} $o/; ( cd $o/fd; nice -n 6 $b -geom_file ../geom.in -rsf_file ../rsf_ab.in \
 -rsf_ic_file ../rsf_ic.in -rsf_stations ../stations.in -full_space 1 -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 -vpl 1.584e-9 -shear_modulus 3.0e10 -s_wave_speed 3300 -rtol 1e-6 -stop_time_yr $T -track_events 1 -vel_event 1e-3 -dt_monitor_yr 10 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 \
 -fd_mode 1 -fd_cfl $f -fd_stations $(cat ../stations.idx) > run.log 2>&1 );; esac
echo "$c: $(grep 'phase [0-9]*: t' $o/run.log $o/fd/run.log 2>/dev/null | sed -E 's/.*: t ([0-9.]+) yr.*rate ([0-9.]+) .*mean slip ([0-9.]+).*/\1 \2 \3;/' | tr '\n' ' ')"; done
