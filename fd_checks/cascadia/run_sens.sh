#!/bin/bash
# QD against FD (2026-12-22): PD13 with b - a and sigma scaled (scale_section.py), PD06 and PD07; from the repository root.
# usage: run_sens.sh ranks "section h years" ...   both normal-stress variants of each; output 2d_<section>_<variant>_<h>m_<years>yr
np=$1; shift; S="-rsf_series_file rsf_series.bin -rsf_series_dt_yr 2"; export OPENBLAS_NUM_THREADS=1
for c in "$@"; do set -- $c
  for v in sigma nosigma; do o="$S"; [ $v = sigma ] && o="-calc_sigma_dot 1 $S"; d=fd_checks/cascadia/2d_$1_${v}_$2m_$3yr
    nice -n 5 fully_dynamic/subduction2d/run_2d_cascadia.sh "q m c" $2 $np mpirun $3 fd_checks/cascadia/inputs/$1 $d "$o" > $d.log 2>&1
    echo "cascadia $1 $v $2 m $3 yr done $(date '+%F %H:%M') $(md5sum bin/rsf_solve | cut -c1-8)" >> fd_checks/validation/runs.txt; done; done
