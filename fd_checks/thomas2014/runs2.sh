#!/bin/bash
# Thomas et al. (2014) comparison, 2600 yr (their Figures 3 and 4). usage: runs2.sh a|b
export OPENBLAS_NUM_THREADS=1; R=fd_checks/thomas2014/.run_frozen.sh
L(){ echo "thomas $* done $(date '+%F %H:%M')" >> fd_checks/validation/runs.txt; }
case $1 in
a) OMP_NUM_THREADS=8 nice -n 5 $R 50 2600 f 0.004 "" "-fd_profile 1"; L fd 50 m ;;
b) export OMP_NUM_THREADS=1; for c in "100 1" "50 1" "100 3" "30 1"; do set -- $c; t=""; [ $2 = 3 ] && t=_3c; nice -n 5 $R $1 2600 q 0.004 "mpirun -np 8" "" "$t" $2; L qd $1 m copies $2; done ;;
esac
