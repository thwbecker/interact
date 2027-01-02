#!/bin/bash
# Thomas et al. (2014), 36 GPa, first events (to 40 yr) at 30 m, their element size being 29 m: peak slip rate against element size; after tol_check.sh
while pgrep -f 'thomas2014/tol_check.s[h]' > /dev/null; do sleep 20; done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4
nice -n 5 fd_checks/thomas2014/.run_g36.sh 30 40 f 0.004 "" "-shear_modulus 3.6e10" _G36
echo "thomas fd 30 m G36 to 40 yr done $(date '+%F %H:%M')" >> fd_checks/validation/runs.txt
