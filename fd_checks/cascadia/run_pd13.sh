#!/bin/bash
# PD13 (megathrust and 4 splays), QD against FD with the half-plane code of 2026-12-21 (-fd_hp_keep, cdh_entry_split), 1100 yr
# (3 events): sigma variant (-calc_sigma_dot 1) at 500 and 250 m, then fixed normal stress at 250 m. From the repository root.
S="-rsf_series_file rsf_series.bin -rsf_series_dt_yr 1"; export OPENBLAS_NUM_THREADS=1
for a in "500 sigma" "250 sigma" "250 nosigma"; do set -- $a
  o="$S"; [ $2 = sigma ] && o="-calc_sigma_dot 1 $S"
  nice -n 5 fully_dynamic/subduction2d/run_2d_cascadia.sh "q m c" $1 28 mpirun 1100 test_twod/cascadia/PD13_nosigma fd_checks/cascadia/2d_PD13_$2_$1m "$o" > fd_checks/cascadia/2d_PD13_$2_$1m.log 2>&1
  echo "cascadia PD13 $2 $1 m done $(date '+%F %H:%M')" >> fd_checks/validation/runs.txt
done
