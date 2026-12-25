#!/bin/bash
# gaps_fine.sh: last gaps of the onset review (knox): partial side of the slip-law
# onsets at a/b 0.2, 0.3, 0.75 with 30.8 cells from the alternating state, and the
# two-state run at a/b 0.625, W/L_inf 128 from a second starting state
export LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/ PATH=/tmp/rsf_solve_knox:/home/twb/progs/src/petsc/build/bin:$PATH OMP_NUM_THREADS=1
cd /home/twb/progs/src/interact/strike_slip_networks/antiplane_2d
python3 ./run_phase_diagram.py --plan grid --laws two --cmin 15.4 --c1min 10.3 --maxcells 20000 --maxnp 6 --ncpus 60 --dir two_ic2 --seed 2 --ic_amp 0.5 --rsf_opts="-use_hmatrix 4 -hmmvp_tol 1e-3" --gen_opts="--b2_b1 0.454545454545 --rho 0.2" --only si_two_b0.02_ab0.625_X128 > gaps_two_0.625.log 2>&1 &
cd slip_profiles/cells
for q in "0.2 512 5" "0.3 362 5" "0.75 90 7"; do
 set -- $q; o=R$1_$2_c30.8
 (python3 mklarge.py S$1_$2 $2 30.8 $o 1 2>&1 | grep -v -i warn; echo $3 > $o/stop_yr; ./run1.sh $o 8 /tmp/rsf_solve_knox 160) &
done
wait
echo GAPS_FINE_DONE
