#!/bin/bash
# 2026-12-22 20:00, theo3: PD06 and PD07 again with coarsen_2d.py fixed; replaces theo3.sh (its ens.sh jobs, 24 threads, go on)
cd /home/twb/progs/src/interact
fd_checks/cascadia/run_sens2.sh 24 0 "PD06 250 2500 sigma" "PD06 250 2500 nosigma" & p=$!
while pgrep -f 'thomas2014/ens.s[h]' > /dev/null; do sleep 30; done
fd_checks/cascadia/run_sens2.sh 24 0 "PD06 500 5000 sigma" "PD06 500 5000 nosigma" "PD07 500 5000 sigma" "PD07 500 5000 nosigma"
wait $p
