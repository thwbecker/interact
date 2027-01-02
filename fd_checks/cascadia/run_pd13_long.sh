#!/bin/bash
# PD13 at 500 m to 5000 yr, QD and FD, both variants (statistics over several events; as long as test_twod/cascadia's QD runs)
S="-rsf_series_file rsf_series.bin -rsf_series_dt_yr 2"; export OPENBLAS_NUM_THREADS=1
for v in sigma nosigma; do o="$S"; [ $v = sigma ] && o="-calc_sigma_dot 1 $S"
  nice -n 5 fully_dynamic/subduction2d/run_2d_cascadia.sh "q m c" 500 20 mpirun 5000 test_twod/cascadia/PD13_nosigma fd_checks/cascadia/2d_PD13_${v}_500m_5000yr "$o" > fd_checks/cascadia/2d_PD13_${v}_500m_5000yr.log 2>&1
  echo "cascadia PD13 $v 500 m 5000 yr done $(date '+%F %H:%M')" >> fd_checks/validation/runs.txt; done
