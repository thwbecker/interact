#!/bin/bash
# Thomas et al. (2014) geometry, 36 GPa, with L 26 mm: quasi-static cohesive zone 1.1 km = 22 cells of 50 m (criterion of Lambert and Lapusta, 2021), so that
# sequences should converge; against sem2dpack (sem_G36_L26_h*), 2600 yr
export OPENBLAS_NUM_THREADS=1; R=fd_checks/thomas2014/.run_g36.sh; G="-shear_modulus 3.6e10 -dc 0.026"
L(){ echo "thomas $* done $(date '+%F %H:%M') $(hostname)" >> fd_checks/validation/runs.txt; }
OMP_NUM_THREADS=4 nice -n 5 $R 100 2600 f 0.004 "" "$G" _G36_L26; L fd 100 m G36 L26
while pgrep -f 'thomas2014/res30.s[h]' > /dev/null; do sleep 30; done
OMP_NUM_THREADS=1 nice -n 5 $R 50 2600 q 0.004 "mpirun -np 8" "$G" _G36_L26; L qd 50 m G36 L26
OMP_NUM_THREADS=8 nice -n 5 $R 50 2600 f 0.004 "" "$G" _G36_L26; L fd 50 m G36 L26
