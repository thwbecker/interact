#!/bin/bash
# gaps_fine3.sh [dry]: partial side of the onsets with 30.8 cells from the standard start (jackie): slip law at a/b 0.5
# with a - b 0.0015, 0.015 (W/L_inf 152) and 0.005 (215) in the creeping zone, slip law at b 0.01, a/b 0.5 (181),
# two-state law matched to the slip law at a/b 0.4 (256) and 0.625 (181); a/b 0.2 (512) is left for later
dry=${1-}
export OMP_NUM_THREADS=1 PATH=/tmp/rsf_solve_jackie:/home/twb/progs/src/petsc/build/bin:$PATH
cd /home/twb/progs/src/interact/strike_slip_networks/antiplane_2d
c="python3 ./run_phase_diagram.py --plan grid --maxcells 45000 --maxnp 8 --ncpus 90 --cycles 8 --cmin 30.8 --xmax 1000"
[ "$dry" = dry ] && c="$c --dry"
h="-use_hmatrix 4 -hmmvp_tol 1e-3"
$c --laws slip --x 152 --dir creep_fine_0.0015 --rsf_opts="$h" --gen_opts="--vs_ab 0.0015" --only si_slip_b0.02_ab0.5_X152 > fine3_creep_0.0015.log 2>&1 &
sleep 3
$c --laws slip --x 152 --dir creep_fine_0.015 --rsf_opts="$h" --gen_opts="--vs_ab 0.015" --only si_slip_b0.02_ab0.5_X152 > fine3_creep_0.015.log 2>&1 &
sleep 3
$c --laws slip --x 215 --dir slip_fine_j --rsf_opts="$h" --only si_slip_b0.02_ab0.5_X215 > fine3_slip_215.log 2>&1 &
sleep 3
$c --laws slip --dir slip_fine_i --rsf_opts="$h" --only si_slip_b0.01_ab0.5_X181 > fine3_slip_b0.01.log 2>&1 &
sleep 3
$c --laws two --c1min 20.6 --dir two_fine_i --rsf_opts="$h" --gen_opts="--b2_b1 1.857142857143 --rho 0.2" --only si_two_b0.02_ab0.4_X256 > fine3_two_0.4.log 2>&1 &
sleep 3
$c --laws two --c1min 20.6 --dir two_fine_j --rsf_opts="$h" --gen_opts="--b2_b1 0.454545454545 --rho 0.2" --only si_two_b0.02_ab0.625_X181 > fine3_two_0.625.log 2>&1 &
wait
echo GAPS_FINE3_DONE
