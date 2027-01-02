#!/bin/bash
# one job at a time on maude; two other sem2dpack jobs (one core each) run there
cd /home/twb/progs/src/interact/fd_checks/perf60
./sem.sh 60t_e1_h0.8_W7.5 60t_e1_h0.4_W7.5
for r in "200 1 1" "200 8 1" "200 1 8" "100 1 1" "100 8 1" "100 1 8" "100 1 16"  "50 8 1" "50 1 16"; do ./one.sh $r; done
./sem.sh 60t_e1_h0.2_W7.5
./one.sh 50 1 1; echo series done >> log
