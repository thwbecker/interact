#!/bin/bash
# sem2dpack, 30 degrees normal, on donny, one core each: is event 2 (304 yr, ours 311) still moving with the box (2400, 3600 km), the far element size (H60, 60 km), the quasi-static step or the mesh? (second start: fmax 0.02 Hz, used by the resolution check only)
cd /home/twb/progs/src/interact/fd_checks/sem2dpack_fix; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PETSC_DIR=/home/twb/progs/src/petsc/ PETSC_ARCH=arch-linux-c-opt
for r in run_C_30n_s0.3_L3600_H60 run_C_30n_s0.3_L1200_H60; do ( cd $r; exec nice -n 5 ../C/SRC/sem2dpack Par.inp -ksp_type preonly -pc_type lu -pc_factor_mat_ordering_type nd > run.log 2>&1 ) & done; wait
