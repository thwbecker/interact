#!/bin/bash
# (MUMPS: PETSc LU stops above 2^31 factor entries) sem2dpack with the normal-stress floor (fd_checks/paths/sem_src) in the given directories, one core each
D=/home/twb/progs/src/interact/fd_checks; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PETSC_DIR=/home/twb/progs/src/petsc/ PETSC_ARCH=arch-linux-c-opt
ulimit -v 250000000   # 250 GB per run, for theo3 (1 TB) only, at most two at a time
for d in "$@"; do ( cd $D/close2d/$d; nice -n 6 $D/paths/sem_src/sem2dpack Par.inp -ksp_type preonly -pc_type lu -pc_factor_mat_solver_type mumps > run.log 2>&1; echo "$d rc $? $(hostname) $(date '+%F %H:%M') $(grep -c 'FATAL' run.log) fatal" >> $D/close2d/log ) & done; wait
