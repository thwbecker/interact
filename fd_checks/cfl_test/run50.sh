#!/bin/bash
# whole-plane in-plane events 1, 2 at 50 m with steps around 0.5, after the 100 m series; usage: run50.sh threads cfl ...
cd /home/twb/progs/src/interact/fd_checks/cfl_test; while pgrep -f "^/bin/bash cfl_test/run.sh 4 inpl" >/dev/null; do sleep 30; done
export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1; shift; r=../thomas2014/inpl_run/fd_checks/thomas2014/thomas2014_dx50_inpl
for f in "$@"; do o=inpl50_$f; mkdir -p $o/fd; cp $r/{geom.in,rsf_ab.in,rsf_ic.in,stations.in,stations.idx} $o/; ( cd $o/fd; nice -n 6 ../../../build_floor/bin/rsf_solve -geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -rsf_stations ../stations.in -full_space 1 -dc 0.008 -sigma_init 50e6 \
 -v0 1e-6 -f0 0.6 -vpl 1.584e-9 -shear_modulus 3.0e10 -s_wave_speed 3300 -rtol 1e-6 -stop_time_yr 39.95 -track_events 1 -vel_event 1e-3 -dt_monitor_yr 10 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 -fd_mode 1 -fd_cfl $f -fd_stations $(cat ../stations.idx) > run.log 2>&1 )
echo "inpl50 $f: $(grep 'phase [0-9]*: t' $o/fd/run.log | sed -E 's/.*: t ([0-9.]+) yr.*rate ([0-9.]+) .*mean slip ([0-9.]+).*/\1 \2 \3;/' | tr '\n' ' ')"; done
