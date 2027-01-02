#!/bin/bash
# after the queues: BP3 30 degrees thrust 50 m with all fixes (is event 2 large?), when the 200 m runs are done; then BP1-FD 50 m to 1500 yr and the test suite on the fixed copy, when the 100 m series is done. from fd_checks/bp3_v3
R=/home/twb/progs/src/interact
export OPENBLAS_NUM_THREADS=1
( while pgrep -f "q200.s[h]" > /dev/null; do sleep 60; done
  OMP_NUM_THREADS=8 nice -n 5 ../../fully_dynamic/benchmarks/run_bp3.sh 30 thrust 50 370 f " " all > log_30_thrust_50 2>&1; echo "bp3_v3 30 thrust 50 m all done $(date '+%F %H:%M')" >> ../validation/runs.txt ) &
( while pgrep -f "queue.sh [8]" > /dev/null; do sleep 60; done
  cd $R/fd_checks/build_floor; OMP_NUM_THREADS=8 nice -n 5 make rsf_testing > make_testing.log 2>&1
  OMP_NUM_THREADS=8 nice -n 5 src/testing/rsf_solve/run_tests.sh unit,ruptures,rsf > tests_v3.log 2>&1; echo "test suite on build_floor done $(date '+%F %H:%M'): $(tail -n 1 tests_v3.log)" >> $R/fd_checks/validation/runs.txt ) &
wait
