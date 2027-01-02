#!/bin/bash
# wait for n more result lines of the runs of 2026-12-24/25, or event 2 of BP3 at 25 m. usage: wait2.sh n
cd /home/twb/progs/src/interact/fd_checks; r=bp3_v4/fd_checks/bp3/bp3_thrust_30_dz25_long/fd/run.log
f(){ cat ens_cas/log ens_bp3/log cfl_test/a.log cfl_test/c.log bp3_state/ev2_50/log 2>/dev/null | grep -c .; }; g(){ grep -c "phase [0-9]*: t" $r; }
n0=$(f); g0=$(g); until [ $(f) -ge $((n0+$1)) ] || [ $(g) -gt $g0 ]; do sleep 60; done; date; tail -n 5 bp3_state/ev2_50/log; grep "phase [0-9]*: t" $r | cut -c1-160
