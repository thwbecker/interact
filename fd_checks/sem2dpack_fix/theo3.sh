#!/bin/bash
# sem2dpack cycle runs on theo3, one core each: step, domain size, response delay, patches, 90 degrees, finer meshes
cd /home/twb/progs/src/interact/fd_checks/sem2dpack_fix; export OMP_NUM_THREADS=1 PETSC_DIR=/home/twb/progs/src/petsc/ PETSC_ARCH=arch-linux-c-opt
for r in run_C_60_s0.15 run_C_60_s0.3_L1200 run_C_60_s0.3_T0.06 run_A_60_s0.3 run_B_30_s0.3 run_C_90_s0.3 run_C_30_h0.1_s0.3 run_C_60_s0.3_h0.133; do b=$(echo $r | cut -c5); ( cd $r; exec nice -n 5 ../$b/SRC/sem2dpack Par.inp -ksp_type preonly -pc_type lu -pc_factor_mat_ordering_type nd > run.log 2>&1 ) & done; wait
