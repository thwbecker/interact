#!/bin/bash
# Thomas et al. (2014), 36 GPa, L 8 mm, the whole 2600 yr at 30 m (their element size 29 m): FD event statistics at the same resolution as theirs; about 1 day on 8 threads
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=8
nice -n 5 fd_checks/thomas2014/.run_g36.sh 30 2600 f 0.004 "" "-shear_modulus 3.6e10" _G36_full
echo "thomas fd 30 m G36 full done $(date '+%F %H:%M') $(hostname)" >> fd_checks/validation/runs.txt
