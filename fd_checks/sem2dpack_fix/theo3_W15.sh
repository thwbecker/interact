#!/bin/bash
# sem2dpack cycles, all dips, mesh with a uniform fine zone of 15 km on each side of the fault (mk_bp3_dip_2s.py, Wy 15), 1200 km box, on theo3, one core each. Else as run_C_*_s0.3_L1200
cd /home/twb/progs/src/interact/fd_checks/sem2dpack_fix; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PETSC_DIR=/home/twb/progs/src/petsc/ PETSC_ARCH=arch-linux-c-opt
for r in run_C_{30,30n,60,60n,90}_s0.3_L1200_W15; do ( cd $r; exec nice -n 5 ../C/SRC/sem2dpack Par.inp -ksp_type preonly -pc_type lu -pc_factor_mat_ordering_type nd > run.log 2>&1 ) & done; wait
