#!/bin/bash
# gaps_fine4.sh [dry]: as gaps_fine3.sh, two-state law matched to the slip law at a/b 0.2, W/L_inf 512, 30.8 cells (jackie)
dry=${1-}
export OMP_NUM_THREADS=1 PATH=/tmp/rsf_solve_jackie:/home/twb/progs/src/petsc/build/bin:$PATH
cd /home/twb/progs/src/interact/strike_slip_networks/antiplane_2d
c="python3 ./run_phase_diagram.py --plan grid --maxcells 45000 --maxnp 8 --ncpus 90 --cycles 8 --cmin 30.8 --xmax 1000"
[ "$dry" = dry ] && c="$c --dry"
$c --laws two --c1min 20.6 --dir two_fine_l --rsf_opts="-use_hmatrix 4 -hmmvp_tol 1e-3" --gen_opts="--b2_b1 19 --rho 0.2" --only si_two_b0.02_ab0.2_X512
echo GAPS_FINE4_DONE
