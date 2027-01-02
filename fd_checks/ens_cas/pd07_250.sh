#!/bin/bash
# PD07 evolving, 250 m, default step, long enough for the settled cycle (events 5 to 8); usage: pd07_250.sh ranks
cd /home/twb/progs/src/interact; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; d=fd_checks/ens_cas/PD07_sigma_250_4500yr
nice -n 12 fd_checks/cascadia/.run_2d_v3.sh "m" 250 $1 "mpirun -bind-to none" 4500 fd_checks/cascadia/inputs/PD07 $d "-calc_sigma_dot 1 -rsf_series_file rsf_series.bin -rsf_series_dt_yr 2" auto > $d.log 2>&1
echo "cascadia v3 PD07 sigma 250 m 4500 yr done on theo3 $(date '+%F %H:%M')" >> fd_checks/validation/runs.txt
