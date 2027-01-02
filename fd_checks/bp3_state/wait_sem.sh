#!/bin/bash
# wait until the six sem2dpack runs from given states are done
b=/home/twb/progs/src/interact/fd_checks/bp3_state; R="A30/sem_h0.1_T0.02 A30/sem_h0.2_T0.05 ev2_50/sem_s0.50/sem_h0.2_T0.02 ev2_50/sem_s0.50/sem_h0.1_T0.02 ev2_50/sem_s0.52/sem_h0.2_T0.02 ev2_50/sem_s0.52/sem_h0.1_T0.02"
r(){ for p in $(pgrep -x sem2dpack); do readlink /proc/$p/cwd; done | grep -c bp3_state; }; while [ $(r) -gt 0 ]; do sleep 60; done; date; for q in $R; do echo "$q $(tail -n 3 $b/$q/run.log | tr -s ' -' | tr '\n' ' ' | cut -c1-120)"; done
