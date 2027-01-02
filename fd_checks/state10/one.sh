#!/bin/bash
# usage: one.sh dz threads
cd /home/twb/progs/src/interact/fd_checks/state10/dz$1; mkdir -p fd; cd fd; export OMP_NUM_THREADS=$2 OPENBLAS_NUM_THREADS=1; s=$(date +%s)
nice -n 6 ../../../floor15/bin/rsf_solve -geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -rsf_sigma_file ../rsf_sigma.in -rsf_vpl_file ../rsf_vpl.in -rsf_stations ../stations.in -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 -shear_modulus 3.2038e10 -s_wave_speed 3464 -rtol 1e-6 -stop_time_yr 1.2 -track_events 1 -vel_event 1e-3 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 0.1 -calc_sigma_dot 1 -fd_mode 1 -fd_stations $(cat ../stations.idx) > run.log 2>&1
echo "dz$1 rc $? $(hostname) $(( $(date +%s) - s )) s $(date '+%F %H:%M')" >> ../../log
