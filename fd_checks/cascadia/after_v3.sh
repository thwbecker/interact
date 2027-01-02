#!/bin/bash
# after the first run_v3.sh series: PD07 and PD06 at 250 m with all fixes, evolving normal stress. from the repository root
while pgrep -f "run_v3.sh 12 PD1[3]" > /dev/null; do sleep 60; done
exec fd_checks/cascadia/run_v3.sh 12 "PD07 250 2500 sigma" "PD06 250 2500 sigma"
