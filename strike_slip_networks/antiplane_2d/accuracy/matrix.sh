#!/bin/bash
# matrix.sh cores solver: matrix errors on the faults of setups.py (W/hc 22): hmmvp at three tolerances, 5dp with rtol 1e-9; compare with the dense 5dp_1e-9 of sweep.sh
cd "$(dirname "$0")"
export PATH=/home/twb/progs/src/petsc/build/bin:$PATH OMP_NUM_THREADS=1 SOLVER=$2
one() {
    # name law tolerance
    local d=runs/matrix_X22_$1_$2/hmmvp_$3
    grep -qs '^wall' $d/rsf_solve.log && return
    python3 setups.py $1 22 $2 $d
    (cd $d && /usr/bin/time -f "wall %e s" $SOLVER $(cat run.opts) -use_hmatrix 4 -hmmvp_tol $3 -rsf_catalog -vel_event 0.01 -stop_time_yr 4.5 -ts_rk_type 5dp -rtol 1e-9 > rsf_solve.log 2>&1 < /dev/null)
}
export -f one
for t in 1e-3 1e-6 1e-9; do for law in aging slip; do for n in one_vs two two_vs; do echo $n $law $t; done; done; done | xargs -P $1 -L 1 bash -c 'one "$@"' _
echo MATRIX_DONE
