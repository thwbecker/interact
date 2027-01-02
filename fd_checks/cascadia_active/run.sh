#!/bin/bash
# one run of a splay test. usage: run.sh nranks dir name [options]   (inputs dir/geom, output dir/name)
cd /home/twb/progs/src/interact/fd_checks/cascadia_active; n=$1; d=$2; r=$3; shift 3
[ -e $d/$r ] && { echo "$d/$r exists"; exit 1; }
mkdir -p $d/$r; cd $d/$r; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cmd="mpirun -np $n ../../rsf_solve -geom_file ../geom/geom_PD13.in -rsf_file ../geom/rsf_ab.in -rsf_dc_file ../geom/rsf_dc.in -rsf_sigma_file ../geom/rsf_sigma.in -rsf_vpl_file ../geom/rsf_vpl.in -rsf_ic_file ../geom/rsf_ic.in -state_law 1 -shear_modulus 3.0e10 -s_wave_speed 3464 -f0 0.6 -v0 1e-6 -vpl 1.2e-9 -calc_sigma_dot 1 -vel_event 1e-3 -track_events 1 -ts_rk_type 3bs -rtol 1e-5 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1 -stop_time_yr 5000 $*"
echo "$cmd" > run.log; s=$(date +%s); nice -n 5 $cmd >> run.log 2>&1; rc=$?
echo "$d $r rc $rc wall $(( $(date +%s) - s )) s $(hostname) $(date '+%F %H:%M')" >> ../../log
