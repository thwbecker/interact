#!/bin/bash
# long_creep.sh [binary dir]: aging law, both sides of each onset with a - b 0.0015 and 0.015 in the creeping part (creep_test.sh), for 90
# recurrence estimates in place of 30; matrices as in creep_test.sh (dense up to 1500 cells, hmmvp above)
export PATH=${1-/tmp/rsf_solve_jackie}:/home/twb/progs/src/petsc/build/bin:$PATH OMP_NUM_THREADS=1
cd "$(dirname "$0")/.." || exit 1
h=$(sed -n 's/^h="\(.*\)"$/\1/p' runs/creep_test.sh)
[ -n "$h" ] || { echo "no H-matrix options found in creep_test.sh"; exit 1; }
one() {
    v=$1; shift; o=""
    for q in "$@"; do o="$o si_aging_b0.02_ab$q"; done
    c="python3 ./run_phase_diagram.py --cmin 15.4 --laws aging --cycles 90 --x 11 13.5 16 19 23 27 32 38 45 54 --maxnp 4 --ncpus 90 --order small --dir creep_long_$v --only $o"
    $c --maxcells 1500 --gen_opts="--vs_ab $v" > creep_long_$v.s.log 2>&1
    $c --maxcells 9000 --gen_opts="--vs_ab $v" --rsf_opts="$h" > creep_long_$v.log 2>&1
}
one 0.0015 0.1_X54 0.2_X54 0.3_X45 0.3_X54 0.4_X45 0.4_X54 0.5_X32 0.5_X38 0.625_X27 0.625_X32 0.75_X19 0.75_X23 0.875_X11 0.875_X13.5 &
one 0.015 0.1_X19 0.1_X23 0.2_X16 0.2_X19 0.3_X16 0.3_X19 0.4_X13.5 0.4_X16 0.5_X13.5 0.5_X16 0.625_X11 0.625_X13.5 0.75_X16 0.75_X19 0.875_X11 0.875_X13.5 &
wait
echo LONG_CREEP_DONE
