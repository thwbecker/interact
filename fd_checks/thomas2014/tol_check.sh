#!/bin/bash
# Thomas et al. (2014), 36 GPa, 100 m, to 330 yr: does -fd_tol (default 1e-2 for antiplane) change the FD events? against thomas2014_dx100_G36/fd
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4; R=fd_checks/thomas2014/.run_g36.sh
for t in 1e-3 1e-5; do nice -n 5 $R 100 330 f 0.004 "" "-shear_modulus 3.6e10 -fd_tol $t -fd_ctol 1e-7" _G36_tol$t; echo "thomas fd 100 m G36 tol $t done $(date '+%F %H:%M')" >> fd_checks/validation/runs.txt; done
