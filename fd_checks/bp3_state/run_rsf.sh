#!/bin/bash
# the event on its own with rsf_solve.v3: with head wave, without, from the states A30 (cycle run with all fixes) and B30 (without head wave). usage: run_rsf.sh threads state ...
export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1; shift
bin=/home/twb/progs/src/interact/fd_checks/cascadia/rsf_solve.v3
for s in "$@"; do for v in "head: " "nohead:-fd_hpcdh_nohead 1"; do ( mkdir -p $s/rsf_${v%%:*}; cd $s/rsf_${v%%:*}
nice -n 6 $bin -geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -rsf_sigma_file ../rsf_sigma.in -rsf_vpl_file ../rsf_vpl.in -rsf_stations ../stations.in -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 \
 -shear_modulus 3.2038e10 -s_wave_speed 3464 -rtol 1e-6 -stop_time_yr 2.5e-4 -track_events 1 -vel_event 1e-3 -dt_monitor_yr 50 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 -calc_sigma_dot 1 \
 -fd_mode 1 -fd_stations $(cat ../stations.idx) ${v#*:} > run.log 2>&1 ); done; done
