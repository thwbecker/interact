#!/bin/bash
# as full30.sh, from the second initial state (theta0 1 yr): two runs at 30 m for the FD event statistics; two days or so on 8 threads
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=8
nice -n 5 fd_checks/thomas2014/.run_g36.sh 30 2600 f 0.004 "" "-shear_modulus 3.6e10" _G36_full_th1 1 anti 3.15576e7
echo "thomas fd 30 m G36 full th1yr done $(date '+%F %H:%M') $(hostname)" >> fd_checks/validation/runs.txt
