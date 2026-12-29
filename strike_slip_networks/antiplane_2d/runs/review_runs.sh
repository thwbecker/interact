#!/bin/bash
# review_runs.sh [dry]: runs for points raised in the review of 2026-12-28 (jackie)
#   slip law, a/b 0.875, W/L_inf 32 and 45, 15.4 cells: a test of onset_theory.txt, whose predictions (59 for beta 1, 26 for
#     beta 1.5) and the rule for partial ruptures (more than 1.05 events per full rupture) were fixed before the start
#   two-state law, a/b 0.5, W/L_inf 215, 30.8 cells, as in slip_fine_j for the slip law
dry=${1-}
export OMP_NUM_THREADS=1 PATH=/tmp/rsf_solve_jackie:/home/twb/progs/src/petsc/build/bin:$PATH
cd /home/twb/progs/src/interact/strike_slip_networks/antiplane_2d || exit 1
c="python3 ./run_phase_diagram.py --plan grid --maxcells 45000 --maxnp 8 --ncpus 84 --xmax 1000"
[ "$dry" = dry ] && c="$c --dry"
h="-use_hmatrix 4 -hmmvp_tol 1e-3"
$c --laws slip --x 32 45 --cycles 12 --cmin 15.4 --dir review_slip --rsf_opts="$h" --only si_slip_b0.02_ab0.875_X32 si_slip_b0.02_ab0.875_X45 > review_slip.log 2>&1 &
sleep 3
$c --laws two --x 215 --cycles 8 --cmin 30.8 --c1min 20.6 --dir review_two --rsf_opts="$h" --gen_opts="--b2_b1 1 --rho 0.2" --only si_two_b0.02_ab0.5_X215 > review_two.log 2>&1 &
wait
echo REVIEW_RUNS_DONE
