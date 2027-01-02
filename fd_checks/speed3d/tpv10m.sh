#!/bin/bash
# TPV10 (60 degree normal fault to the surface, 3-D, virtual surface) at several element sizes. usage: tpv10.sh "dx ranks" ...
cd /home/twb/progs/src/interact/fd_checks/speed3d; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for r in "$@"; do set -- $r; d=tpv10_dx$1_r$2_m$3; mkdir -p $d; cd $d
  /usr/bin/time -v nice -n 5 mpirun -np $2 ../bin/fd3d_test tpv10 $1 30000 0 $3 tpv10 > run.log 2>&1
  echo "$d rc $? $(hostname) $(grep -E 'Elapsed' run.log | awk '{print $NF}') $(grep Maximum run.log | awk '{print $NF/1e6}') GB per rank, load $(cut -d' ' -f1 /proc/loadavg) $(date '+%F %H:%M')" >> ../log; cd ..
done
