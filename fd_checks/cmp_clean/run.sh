#!/bin/bash
# the same runs with the program before (old) and after (new) the clean-up, on this machine. usage: run.sh old|new
cd /home/twb/progs/src/interact/fd_checks/cmp_clean/$1; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 R=$PWD
G=/home/twb/progs/src/interact/fd_checks/cascadia_prep/hb_base/geom
C="-geom_file $G/geom_PD13.in -rsf_file $G/rsf_ab.in -rsf_dc_file $G/rsf_dc.in -rsf_sigma_file $G/rsf_sigma.in -rsf_vpl_file $G/rsf_vpl.in -rsf_ic_file $G/rsf_ic.in -state_law 1 -shear_modulus 3.0e10 -s_wave_speed 3464 -f0 0.6 -v0 1e-6 -vpl 1.2e-9 -vel_event 1e-3 -track_events 1 -ts_rk_type 3bs -rtol 1e-5 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 2 -fd_mode 1 -fd_stations 81,204"
for v in 0 1; do mkdir -p pd13_s$v; ( cd pd13_s$v; mpirun -np 8 $R/bin/rsf_solve $C -calc_sigma_dot $v -stop_time_yr 100 > run.log 2>&1 ) & done
for n in 1 4; do mkdir -p tpv10_$n; ( cd tpv10_$n; mpirun -np $n $R/bin/fd3d_test tpv10 1000 30000 0 2 tpv10 > run.log 2>&1 ) & done
wait; echo done > cycle.done
