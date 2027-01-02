#!/bin/bash
cd /home/twb/progs/src/interact/fd_checks/build_names; export OMP_NUM_THREADS=8
mkdir -p tdd; gfortran -O2 -fPIC -shared -cpp -Isrc/includes -DUSE_DOUBLE_PRECISION src/green/tdd_coeff.F -o tdd/libtdd.so
export TDD_LIB=$PWD/tdd/libtdd.so
nice -n 6 sh src/testing/rsf_solve/run_tests.sh all > suite.log 2>&1; echo "suite rc $?" >> suite.log
