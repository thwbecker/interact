#!/bin/sh
# Curved in-plane fault in the whole plane, rate-and-state friction with normal stress changes: the seamount of Romanet and Ozawa (2021), 300 m high, 80 m
# elements (fully_dynamic/benchmarks/run_romanet2021.sh; slip within 1.4 percent rms of their space-time solution). With default options, so that it fails if
# the window tolerance of non-parallel pairs is loosened again (-fd_tol 1e-2: mean slip 1.87 instead of 1.05 m). From the repository root, after make bin/rsf_solve.
R=`pwd`
t=`mktemp -d`
trap 'rm -rf $t' EXIT
ln -s $R/bin $t/bin
cd $t
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $R/fully_dynamic/benchmarks/run_romanet2021.sh 80 300 f " " > out 2>&1
s=`grep 'rsf_fd: phase 1:' fd_checks/romanet2021/A300_dx80/fd/run.log | sed 's/.*mean slip \([0-9.]*\) m.*/\1/'`
awk -v s="$s" 'BEGIN {ok = (s > 1.041 && s < 1.061); printf "mean slip %s m (1.0512, 1 percent): %s\n", s, ok ? "PASS" : "FAIL"; exit !ok}'
