#!/bin/bash
# our QD solver for 1.05 yr from the states in */ (see log). usage: run.sh threads dir ..
export OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=1; shift
for d in $*; do cd /home/twb/progs/src/interact/fd_checks/after10/$d/fd
nice -n 6 ../../../floor15/bin/rsf_solve -geom_file ../geom.in -rsf_file ../rsf_ab.in -rsf_ic_file ../rsf_ic.in -rsf_sigma_file ../rsf_sigma.in -rsf_vpl_file ../rsf_vpl.in -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 -shear_modulus 3.2038e10 -s_wave_speed 3464 -rtol 1e-6 -stop_time_yr 1.05 -track_events 1 -vel_event 1e-3 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 0.02 -calc_sigma_dot 1 > run.log 2>&1
echo "$d rc $? $(hostname) $(date '+%F %H:%M')" >> ../../log; done
