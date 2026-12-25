#!/bin/bash
# gaps_fine2.sh [dry]: partial side of the onsets with 30.8 cells from the standard start (knox): slip law at
# a/b 0.625 and 0.75 (W/L_inf 90 has full ruptures only with these cells, so 128), two-state law matched
# to the slip law at a/b 0.3, 0.5, 0.75
dry=${1-}
export LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/ PATH=/tmp/rsf_solve_knox:/home/twb/progs/src/petsc/build/bin:$PATH OMP_NUM_THREADS=1
cd /home/twb/progs/src/interact/strike_slip_networks/antiplane_2d
c="python3 ./run_phase_diagram.py --plan grid --maxcells 45000 --maxnp 8 --ncpus 60 --cycles 8 --cmin 30.8"
[ "$dry" = dry ] && c="$c --dry"
two(){
 $c --laws two --c1min 20.6 --dir two_fine_h --rsf_opts="-use_hmatrix 4 -hmmvp_tol 1e-3" --gen_opts="--b2_b1 $2 --rho 0.2" --only si_two_b0.02_ab$1 > fine2_two_${1%_X*}.log 2>&1
}
$c --laws slip --dir slip_fine_k --rsf_opts="-use_hmatrix 4 -hmmvp_tol 1e-3" --only si_slip_b0.02_ab0.625_X181 si_slip_b0.02_ab0.75_X128 > fine2_slip.log 2>&1 &
two 0.3_X362 4 &
two 0.5_X256 1 &
two 0.75_X90 0.142857142857 &
wait
echo GAPS_FINE2_DONE
