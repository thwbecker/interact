#!/bin/bash
# overnight 2026-12-22 on theo3 (48 cores): Thomas ensemble (3 x 8) and PD06 sigma 250 m (24 ranks), then PD06 nosigma 250 m (24)
cd /home/twb/progs/src/interact
for c in "1e7 th0.3" "1.578e8 th5" "9.467e8 th30"; do set -- $c; fd_checks/thomas2014/ens.sh $1 $2 > fd_checks/thomas2014/ens_$2.log 2>&1 & e="$e $!"; done
fd_checks/cascadia/run_sens2.sh 24 0 "PD06 250 5000 sigma" & p=$!
wait $e
fd_checks/cascadia/run_sens2.sh 24 0 "PD06 250 5000 nosigma"
wait $p
