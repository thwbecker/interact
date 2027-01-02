#!/bin/bash
# 3-D runs with the program before (old) and after (new) the clean-up. usage: run3.sh old|new
cd /home/twb/progs/src/interact/fd_checks/cmp_clean/$1; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; R=$PWD
for t in dip msurf pair multi; do src/testing/rsf_solve/e2e/test_fd3d_$t.sh > $t.out 2>&1 & done
for s in lu circ bj; do mkdir -p h6_$s; ( cd h6_$s; $R/bin/fd3d_test h6step 12 2 -fd_strips_solver $s -fd3d_dump sv.txt > run.log 2>&1 ) & done
wait; echo done > e2e.done
