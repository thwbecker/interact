#!/bin/bash
# BP3 30 degrees, event 1 only (same start in all runs), point samples (ref) against means over one lag (avg) of the reflected tables, against the time step. usage: cfl.sh threads "dz cfl ver" ...
cd /home/twb/progs/src/interact/fd_checks/dwn_vs_cdh; export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1; shift
for c in "$@"; do read dz cfl v <<< "$c"; b=$PWD/build/rsf_solve_avg; [ $v = ref ] && b=$PWD/../build_floor/bin/rsf_solve; o=cfl_${dz}_${cfl}_$v; mkdir -p $o/fd
s=$(ls -d ../bp3_v[34]/fd_checks/bp3/bp3_thrust_30_dz${dz}_{cdh,cdh_long,long} 2>/dev/null | head -1); cp $s/{geom.in,rsf_ab.in,rsf_ic.in,rsf_vpl.in,stations.in,stations.idx} $o/
( cd $o/fd; nice -n 6 $b -geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -rsf_vpl_file ../rsf_vpl.in -rsf_stations ../stations.in -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 -shear_modulus 3.2038e10 -s_wave_speed 3464 -rtol 1e-6 \
 -stop_time_yr 177.5 -track_events 1 -vel_event 1e-3 -dt_monitor_yr 50 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 -calc_sigma_dot 1 -fd_mode 1 -fd_cfl $cfl -fd_stations $(cat ../stations.idx) > run.log 2>&1 )
echo "$o $(grep 'phase 1: t' $o/fd/run.log | cut -c17-150)"; done
