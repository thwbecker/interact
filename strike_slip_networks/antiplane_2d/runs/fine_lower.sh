#!/bin/bash
# fine_lower.sh slip | two [binary_directory] [cores] [dry]: largest sizes with full ruptures only again with 30.8 cells per min(L_inf, L_b) in place of 15.4,
# standard start, 12 recurrence estimates, for the slip law (all a - b, b 0.01) and the matched two-state law; not a/b 0.1, W/L_inf 724
bin=${2-/tmp/rsf_solve_jackie}
nc=${3-90}
dry=${4-}
export PATH=$bin:/home/twb/progs/src/petsc/build/bin:$PATH OMP_NUM_THREADS=1
cd "$(dirname "$0")/.." || exit 1
c="python3 -W ignore ./run_phase_diagram.py --plan grid --maxcells 45000 --maxnp 8 --ncpus $nc --cycles 12 --cmin 30.8 --xmax 1000"
[ "$dry" = dry ] && c="$c --dry"
h="-use_hmatrix 4 -hmmvp_tol 1e-3"
two() {
    $c --laws two --c1min 20.6 --dir two_fine_lower --rsf_opts="$h" --gen_opts="--b2_b1 $2 --rho 0.2" --only si_two_b0.02_ab$1 > fine_lower_two_${1%_X*}.log 2>&1
}
if [ "$1" = slip ]; then
    for v in 0.0015 0.015; do
        $c --laws slip --x 128 --dir fine_lower_$v --rsf_opts="$h" --gen_opts="--vs_ab $v" --only si_slip_b0.02_ab0.5_X128 > fine_lower_$v.log 2>&1 &
        sleep 5
    done
    $c --laws slip --x 128 181 256 362 --dir fine_lower_0.005 --rsf_opts="$h" --only si_slip_b0.01_ab0.5_X128 si_slip_b0.02_ab0.4_X181 si_slip_b0.02_ab0.5_X181 \
        si_slip_b0.02_ab0.3_X256 si_slip_b0.02_ab0.2_X362 > fine_lower_0.005.log 2>&1 &
else
    two 0.3_X256 4 &
    sleep 5
    two 0.4_X181 1.857142857143 &
    sleep 5
    two 0.5_X181 1 &
    sleep 5
    two 0.625_X128 0.454545454545 &
fi
wait
echo "FINE_LOWER_DONE $1"
