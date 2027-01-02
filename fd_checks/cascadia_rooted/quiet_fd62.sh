#!/bin/bash
# theo3: FD at 62.5 m of event 3 of run A (a1661_g250_h62, splays quiet at 125 m), QD and FD, 30 yr; then C, event 1 (r_g250_h62, 60 yr). usage: quiet_fd62.sh ranks
# guard: stops this run (only its own mpirun) if less than 60 GB of memory are left on the machine
D=/home/twb/progs/src/interact/fd_checks/cascadia_active; cd $D; L=$D/../cascadia_rooted/mem.log; n=$1
one(){ d=$1; t=$2; bash $D/run.sh $n $d fd_mpi -rsf_stress_rate_file ../geom/rsf_stress_rate.in -fd_mode 1 -stop_time_yr $t -sigma_floor 1e6 -fd_hp_mem 3e9 & p=$!
  while kill -0 $p 2>/dev/null; do m=$(awk '/MemAvailable/{print int($2/1e6)}' /proc/meminfo); echo "$(date '+%F %H:%M') $d avail $m GB" >> $L
    if [ $m -lt 60 ]; then echo "$d stopped, memory" >> $L; pkill -TERM -P $p mpirun; fi; sleep 60; done; wait $p; }
bash $D/run.sh $n a1661_g250_h62 qd -rsf_stress_rate_file ../geom/rsf_stress_rate.in -stop_time_yr 110 -sigma_floor 1e6
one a1661_g250_h62 30; one r_g250_h62 60
