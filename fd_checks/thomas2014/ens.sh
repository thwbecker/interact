#!/bin/bash
# Thomas et al. (2014), 36 GPa, 100 m, 2600 yr: scatter of the statistics between initial states. usage: ens.sh theta0_s tag
export OPENBLAS_NUM_THREADS=1; R=fd_checks/thomas2014/.run_g36.sh; G="-shear_modulus 3.6e10"
OMP_NUM_THREADS=8 $R 100 2600 f 0.004 "" "$G" _G36_$2 1 anti $1; echo "thomas fd 100 m G36 $2 done $(date '+%F %H:%M') $(hostname)" >> fd_checks/validation/runs.txt
OMP_NUM_THREADS=1 $R 100 2600 q 0.004 "mpirun -np 8" "$G" _G36_$2 1 anti $1; echo "thomas qd 100 m G36 $2 done $(date '+%F %H:%M') $(hostname)" >> fd_checks/validation/runs.txt
