#!/bin/bash
# PD07, 250 m, normal stress evolving: event 1 with stations on the top element of every splay, four second ones, one lower end and the megathrust tip (at most 16), to find the elements that keep slipping. usage: pd07_diag.sh ranks
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
s=1243,1244,1279,1300,1328,1351,1363,1378,1395,1420,1242,1278,1327,1350,1228,0
d=fd_checks/cascadia/2d_PD07_sigma_250m_diag_nl0
nice -n 5 fd_checks/cascadia/.run_2d_frozen.sh "m" 250 $1 mpirun 13 fd_checks/cascadia/inputs/PD07 $d "-fd_nl 0 -calc_sigma_dot 1 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 2" $s > $d.log 2>&1
echo "cascadia PD07 sigma 250 m diag -fd_nl 0 ended $(date '+%F %H:%M')" >> fd_checks/validation/runs.txt
