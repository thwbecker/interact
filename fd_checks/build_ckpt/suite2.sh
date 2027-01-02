#!/bin/bash
cd /home/twb/progs/src/interact/fd_checks/build_names; export OMP_NUM_THREADS=8 TDD_LIB=$PWD/tdd/libtdd.so
nice -n 6 sh src/testing/rsf_solve/run_tests.sh all > suite2.log 2>&1; echo "suite rc $?" >> suite2.log
