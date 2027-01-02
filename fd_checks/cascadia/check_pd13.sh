#!/bin/bash
# does the QD-FD difference of PD13 (sigma variant) depend on FD settings? first event only (to 20 yr), 500 m; and on the method of
# the reflected waves (Cagniard-de Hoop against DWN), 1 and 2 km. usage: check_pd13.sh ranks
R=/home/twb/progs/src/interact; cd $R/fd_checks/cascadia; mkdir -p check; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
run() { h=$1; n=$2; shift 2; g=$R/fd_checks/cascadia/check/geom_$h; [ -s $g/rsf_ab.in ] || python3 $R/fully_dynamic/subduction2d/coarsen_2d.py $R/test_twod/cascadia/PD13_nosigma $g $h > /dev/null
  mkdir -p check/${n}_$h; cd check/${n}_$h; nice -n 5 mpirun -np $NP $R/bin/rsf_solve -geom_file $g/geom_PD13.in -rsf_file $g/rsf_ab.in -rsf_dc_file $g/rsf_dc.in -rsf_sigma_file $g/rsf_sigma.in -rsf_vpl_file $g/rsf_vpl.in \
   -rsf_ic_file $g/rsf_ic.in -state_law 1 -shear_modulus 3.0e10 -s_wave_speed 3464 -f0 0.6 -v0 1e-6 -vpl 1.2e-9 -vel_event 1e-3 -track_events 1 -ts_rk_type 3bs -rtol 1e-5 -stop_time_yr 20 -fd_mode 1 "$@" > run.log 2>&1
  echo "$n $h m: $(grep 'rsf_fd: phase 1' run.log | grep -oE 'over.*mean slip [0-9.]+ m')"; cd $R/fd_checks/cascadia; }
NP=$1; C="-calc_sigma_dot 1"
run 500 base $C; run 500 old_keep0 $C -fd_hp_keep 0; run 500 old_keep0_tol2 $C -fd_hp_keep 0 -fd_tol 1e-2; run 500 tol5 $C -fd_tol 1e-5 -fd_ctol 1e-7; run 500 win3 $C -fd_hpdwn_win 3
run 500 ctol8 $C -fd_ctol 1e-8; run 500 xi $C -fd_xi 0.1; run 500 nl0 $C -fd_nl 0; run 500 coarse0 $C -fd_coarse 0; run 500 vback $C -fd_vback 1e-5; run 500 fullspace $C -full_space 1; run 500 nosigma
run 1000 base $C; run 2000 base $C; run 2000 dwn $C -fd_hp_method dwn -fd_hpdwn_q 4
