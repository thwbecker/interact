#!/bin/bash
# Thomas et al. (2014), FD statistics against element size and initial state (2026-12-22). usage: runs3.sh a|b|c
export OPENBLAS_NUM_THREADS=1; R=fd_checks/thomas2014/.run_g36.sh
L(){ echo "thomas $* done $(date '+%F %H:%M')" >> fd_checks/validation/runs.txt; }
G="-shear_modulus 3.6e10"
case $1 in
a) OMP_NUM_THREADS=8 nice -n 5 $R 50 2600 f 0.004 "" "$G" _G36 1 anti ; L fd 50 m G36 ;;
b) OMP_NUM_THREADS=8 nice -n 5 $R 50 2600 f 0.004 "" "$G" _G36_th1 1 anti 3.15576e7; L fd 50 m G36 th1yr ;;
c) export OMP_NUM_THREADS=4
   nice -n 5 $R 100 2600 f 0.004 "" "" _G30fd 1 anti 0; L fd 100 m G30
   nice -n 5 $R 100 2600 f 0.004 "" "$G" _G36_th1 1 anti 3.15576e7; L fd 100 m G36 th1yr ;;
esac
