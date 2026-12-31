#!/bin/bash
# bp5.sh cores solver: SEAS BP5-QD with 2 km cells (3-D, under-resolved, for the cost and accuracy of the time steps only), dense, one rank each, 750 yr
cd "$(dirname "$0")"
export PATH=/home/twb/progs/src/petsc/build/bin:$PATH OMP_NUM_THREADS=1 SOLVER=$2 IN=$(cd ../../../seas_bp_tests/bp5 && pwd)
one() {
    local d=runs/bp5_2km/$1_$2_1e10
    grep -qs '^wall' $d/rsf_solve.log && return
    mkdir -p $d
    (cd $d && /usr/bin/time -f "wall %e s" $SOLVER -geom_file $IN/geom_bp5_2km.in -rsf_file $IN/rsf_bp5_2km.dat -rsf_ic_file $IN/ic_bp5_2km.in -rsf_dc_file $IN/dc_bp5_2km.in \
        -use_hmatrix 0 -shear_modulus 3.204e10 -s_wave_speed 3464 -f0 0.6 -dc 0.14 -vpl 1e-9 -v0 1e-6 -sigma_init 25e6 -rsf_catalog -vel_event 0.01 -stop_time_yr 750 \
        -ts_rk_type $1 -rtol $2 > rsf_solve.log 2>&1 < /dev/null)
}
export -f one
printf '%s\n' "5dp 1e-10" "3bs 1e-4" "3bs 1e-5" "3bs 1e-6" "5dp 1e-4" "5dp 1e-5" "5dp 1e-6" "5dp 1e-7" "5dp 1e-8" | xargs -P $1 -L 1 bash -c 'one "$@"' _
echo BP5_DONE
