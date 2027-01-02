#!/bin/bash
# new bin/rsf_solve against rsf_solve.v4: Cascadia PD13 500 m evolving normal stress, 8 ranks, to 900 yr (2 events), same inputs, station files must be identical; and MPI against OpenMP with the new one
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; cd /home/twb/progs/src/interact/fd_checks/patch_check
while ! grep -q "^done" log_new; do sleep 10; done
O=$(tr '\n' ' ' < cascadia_opts)
for b in v4 new; do mkdir -p pd13_$b; e=../new/bin/rsf_solve; [ $b = v4 ] && e=../../cascadia/rsf_solve.v4; (cd pd13_$b; nice -n 3 mpirun -np 8 ../$( [ $b = v4 ] && echo ../cascadia/rsf_solve.v4 || echo new/bin/rsf_solve ) $O > run.log 2>&1); done
mkdir -p pd13_omp; (cd pd13_omp; OMP_NUM_THREADS=8 nice -n 3 ../new/bin/rsf_solve $O > run.log 2>&1); echo done > log_pd13
