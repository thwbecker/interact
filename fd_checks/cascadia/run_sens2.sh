#!/bin/bash
# continues run_sens.sh (stopped 2026-12-22 19:45 after starting PD13_ba2 nosigma 250 m), with a frozen binary. usage: run_sens2.sh ranks wait_pid "section h years variant" ...
np=$1; w=$2; shift 2; S="-rsf_series_file rsf_series.bin -rsf_series_dt_yr 2"; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
if [ $w -gt 0 ]; then while kill -0 $w 2>/dev/null; do sleep 30; done; echo "cascadia PD13_ba2 nosigma 250 m 8000 yr done $(date '+%F %H:%M') a7096ee5" >> fd_checks/validation/runs.txt; fi
for c in "$@"; do set -- $c; o="$S"; [ $4 = sigma ] && o="-calc_sigma_dot 1 $S"; d=fd_checks/cascadia/2d_$1_$4_$2m_$3yr
  nice -n 5 fd_checks/cascadia/.run_2d_frozen.sh "q m c" $2 $np mpirun $3 fd_checks/cascadia/inputs/$1 $d "$o" > $d.log 2>&1
  echo "cascadia $1 $4 $2 m $3 yr done $(date '+%F %H:%M') $(hostname) a7096ee5" >> fd_checks/validation/runs.txt; done
