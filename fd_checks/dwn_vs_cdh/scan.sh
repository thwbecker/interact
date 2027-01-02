#!/bin/bash
cd /home/twb/progs/src/interact/fd_checks/dwn_vs_cdh
./cfl.sh 4 "200 0.42 ref" "200 0.46 ref" "200 0.48 ref" "200 0.52 ref" "200 0.54 ref" "200 0.58 ref" "100 0.5 ref" "100 0.48 ref" "100 0.52 ref" "100 0.46 ref" "100 0.54 ref" > scan_ref.log 2>&1 &
./cfl.sh 4 "200 0.42 avg" "200 0.46 avg" "200 0.48 avg" "200 0.52 avg" "200 0.54 avg" "200 0.58 avg" "100 0.5 avg" "100 0.48 avg" "100 0.52 avg" > scan_avg.log 2>&1 &
wait
