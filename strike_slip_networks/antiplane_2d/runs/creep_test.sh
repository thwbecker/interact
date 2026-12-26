#!/bin/bash
# creep_test.sh [dry]: onset of partial ruptures with other friction of the creeping zone (a - b 0.0015 and
# 0.015 instead of 0.005): aging law for all a/b, slip law at a/b 0.5; aging law with 0.005 at the
# same W/L_inf as a control (jackie)
dry=${1-}
export PATH=/tmp/rsf_solve_jackie:/home/twb/progs/src/petsc/build/bin:$PATH OMP_NUM_THREADS=1
cd /home/twb/progs/src/interact/strike_slip_networks/antiplane_2d
c="python3 ./run_phase_diagram.py --cmin 15.4"
[ "$dry" = dry ] && c="$c --dry"
h="-use_hmatrix 4 -hmmvp_tol 1e-3"
slip=""
for x in 64 90 128 181 256; do slip="$slip si_slip_b0.02_ab0.5_X$x"; done
for v in 0.0015 0.015; do
 $c --laws slip --cycles 12 --maxcells 12000 --maxnp 8 --ncpus 78 --dir creep_slip_$v --gen_opts="--vs_ab $v" --rsf_opts="$h" --only $slip > creep_slip_$v.log 2>&1 &
 sleep 20
done
for v in 0.0015 0.005 0.015; do
 $c --laws aging --x 4.8 5.7 6.7 8 9.5 11 13.5 16 19 23 27 32 38 45 54 --maxcells 1500 --maxnp 4 --ncpus 90 --order small --dir creep_aging_$v --gen_opts="--vs_ab $v" > creep_aging_$v.s.log 2>&1
 $c --laws aging --x 4.8 5.7 6.7 8 9.5 11 13.5 16 19 23 27 32 38 45 54 --maxcells 9000 --maxnp 6 --ncpus 90 --order small --dir creep_aging_$v --gen_opts="--vs_ab $v" --rsf_opts="$h" > creep_aging_$v.log 2>&1
done
wait
echo CREEPTESTDONE
