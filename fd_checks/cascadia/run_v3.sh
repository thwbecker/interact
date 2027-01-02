#!/bin/bash
# Cascadia with all fixes of 2026-12-23 (rsf_solve.v3, private copy fd_checks/build_floor), one run after the other, QD not repeated. usage: run_v3.sh ranks "section h years sigma|nosigma" ...
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
np=$1; shift
for r in "$@"; do
  set -- $r; o=""; [ "$4" = sigma ] && o="-calc_sigma_dot 1"
  d=fd_checks/cascadia/v3_$1_$4_$2m_$3yr
  nice -n 5 fd_checks/cascadia/.run_2d_v3.sh "m" $2 $np mpirun $3 fd_checks/cascadia/inputs/$1 $d "$o -rsf_series_file rsf_series.bin -rsf_series_dt_yr 2" auto > $d.log 2>&1
  echo "cascadia v3 $1 $4 $2 m $3 yr done $(date '+%F %H:%M')" >> fd_checks/validation/runs.txt
done
