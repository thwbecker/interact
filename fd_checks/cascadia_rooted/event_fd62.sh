#!/bin/bash
# theo3: FD at 62.5 m, once the QD runs there are done: B the 9290 yr sequence (e_g250_h62), then C event 1 from the common initial state (r_g250_h62, 60 yr). usage: event_fd62.sh ranks
# guard: stops this run (only its own mpirun) if less than 60 GB of memory are left on the machine
D=/home/twb/progs/src/interact/fd_checks/cascadia_active; cd $D; L=$D/../cascadia_rooted/mem.log
until grep -q "^r_g250_h62 qd rc" log && grep -q "^e_g250_h62 qd rc" log; do sleep 30; done
one(){ d=$1; t=$2; bash $D/run.sh $n $d fd_mpi -rsf_stress_rate_file ../geom/rsf_stress_rate.in -fd_mode 1 -stop_time_yr $t -sigma_floor 1e6 -fd_hp_mem 3e9 & p=$!
  while kill -0 $p 2>/dev/null; do m=$(awk '/MemAvailable/{print int($2/1e6)}' /proc/meminfo); echo "$(date '+%F %H:%M') $d avail $m GB" >> $L
    if [ $m -lt 60 ]; then echo "$d stopped, memory" >> $L; pkill -TERM -P $p mpirun; fi; sleep 60; done; wait $p; }
n=$1; one e_g250_h62 200; one r_g250_h62 60
