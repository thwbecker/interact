#!/bin/bash
# large.sh W/hc cores solver [recurrence time in yr]: the settings that matter of sweep.sh on a larger fault with a creeping part below (one_vs), dense, 4 ranks each
cd "$(dirname "$0")"
export PATH=/home/twb/progs/src/petsc/build/bin:$PATH OMP_NUM_THREADS=1 X=$1 SOLVER=$3 STOP=${4-7}
one() {
    local d=runs/X${X}_$1_$2/$3_$4_1e10
    grep -qs '^wall' $d/rsf_solve.log && return
    python3 setups.py $1 $X $2 $d
    (cd $d && /usr/bin/time -f "wall %e s" mpirun -np 4 $SOLVER $(cat run.opts) -use_hmatrix 0 -rsf_catalog -vel_event 0.01 -stop_time_yr $STOP -ts_rk_type $3 -rtol $4 > rsf_solve.log 2>&1 < /dev/null)
}
export -f one
for c in "5dp 1e-11" "3bs 1e-5" "5dp 1e-6" "5dp 1e-7" "5dp 1e-9" "3bs 1e-6"; do echo one_vs aging $c; done | xargs -P $(($2 / 4)) -L 1 bash -c 'one "$@"' _
echo LARGE_DONE
