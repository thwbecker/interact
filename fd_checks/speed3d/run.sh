#!/bin/bash
# wall time and memory of TPV101 (3-D, one plane, whole space, rate and state, second order) against element size and ranks. usage: run.sh "dx ranks" ...
cd /home/twb/progs/src/interact/fd_checks/speed3d; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for r in "$@"; do set -- $r; d=tpv101_dx$1_r$2; mkdir -p $d; cd $d
  /usr/bin/time -v mpirun -np $2 ../../build_prep/bin/fd3d_test tpv101 $1 - 15 -fd3d_nl 1 -fd3d_small 1 -fd3d_prof 1 > run.log 2>&1
  echo "$d rc $? $(hostname) $(grep -E 'Elapsed' run.log | awk '{print $NF}') $(grep Maximum run.log | awk '{print $NF/1e6}') GB per rank, load $(cut -d' ' -f1 /proc/loadavg) $(date '+%F %H:%M')" >> ../log; cd ..
done
