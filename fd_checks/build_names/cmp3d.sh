#!/bin/bash
# outputs of the 3-D test driver before (bin_old) and after (bin) the patch, byte by byte
cd /home/twb/progs/src/interact/fd_checks/build_names; export OMP_NUM_THREADS=4
R=$PWD; n=0; bad=0
run(){ nm=$1; shift; for v in bin_old bin; do mkdir -p c3/$nm/$v; (cd c3/$nm/$v; nice -n 6 $R/$v/fd3d_test "$@" -fd3d_dump dump.txt > out 2> err; echo "rc $?" >> out); done
  n=$((n+1)); if diff -rq c3/$nm/bin_old c3/$nm/bin > c3/$nm/diff; then echo "identical $nm: $(tail -n 2 c3/$nm/bin/out | tr '\n' ' ' | cut -c1-110)"; else bad=$((bad+1)); echo "DIFFERENT $nm"; head -3 c3/$nm/diff; fi; }
run h6step0 h6step 8 0; run h6step12lu h6step 12 2 -fd_strips_solver lu; run h6step12bj h6step 12 2 -fd_strips_solver bj; run h6step12circ h6step 12 2 -fd_strips_solver circ
run h6strips h6strips; run h6frames h6frames; run h6strike h6strike 30 6; run h6strike_corner h6strike 30 6 -fd3d_h6_junction 1 -fd3d_h6_gap 500
run multipair multipair; for c in 0 1 2; do run multi$c multi $c; run msurf$c msurf $c 2; done
run pair pair; run tpv14 tpv14 1000 14 10; run tpv14nodp tpv14 1000 14 10 -fd3d_dp 0; run tpv101 tpv101 500 - 4 -fd3d_nl 1; run tpv10 tpv10 1000 30000 0 2 tv; run nk tpv101 500 - 4 -fd3d_nk 1; run dbg tpv14 1000 14 4 -fd_debug_iters 1 -fd_strips_diag 1
echo "done: $n cases, $bad different"
