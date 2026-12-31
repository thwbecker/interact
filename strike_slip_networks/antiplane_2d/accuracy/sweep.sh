#!/bin/bash
# sweep.sh W/hc cores solver: schemes and tolerances of rsf_solve on the four faults of setups.py, both laws, dense matrix, one rank each, 4.5 yr
cd "$(dirname "$0")"
export PATH=/home/twb/progs/src/petsc/build/bin:$PATH OMP_NUM_THREADS=1 X=$1 SOLVER=$3
one() {
    # name law scheme rtol dt_max
    local d=runs/X${X}_$1_$2/$3_$4_$5
    grep -qs '^wall' $d/rsf_solve.log && return
    python3 setups.py $1 $X $2 $d
    (cd $d && /usr/bin/time -f "wall %e s" $SOLVER $(cat run.opts) -use_hmatrix 0 -rsf_catalog -vel_event 0.01 -stop_time_yr 4.5 -ts_rk_type $3 -rtol $4 -dt_max $5 > rsf_solve.log 2>&1 < /dev/null)
}
export -f one
for c in "5dp 1e-11 1e10" "3bs 1e-4 1e10" "3bs 1e-5 1e10" "3bs 1e-6 1e10" "3bs 1e-7 1e10" "3bs 1e-8 1e10" "5dp 1e-4 1e10" "5dp 1e-5 1e10" "5dp 1e-6 1e10" "5dp 1e-7 1e10" \
    "5dp 1e-8 1e10" "5dp 1e-9 1e10" "5dp 1e-10 1e10" "8vr 1e-7 1e10" "8vr 1e-9 1e10" "3bs 1e-5 1e4" "3bs 1e-5 1e3" "3bs 1e-7 1e3" "5dp 1e-7 1e3"; do
    for law in aging slip; do for name in two two_vs one one_vs; do echo $name $law $c; done; done
done | xargs -P $2 -L 1 bash -c 'one "$@"' _
echo SWEEP_DONE
