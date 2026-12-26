#!/bin/bash
# creep_test2.sh: slip law a/b 0.5, onset between W/L_inf 128 and 181 with a - b 0.0015 and 0.015 in the
# creeping zone: W/L_inf 152; between 181 and 256 with 0.005: 215 (jackie, in the directories of creep_test.sh)
export OMP_NUM_THREADS=1 PATH=/tmp/rsf_solve_jackie:/home/twb/progs/src/petsc/build/bin:$PATH
cd /home/twb/progs/src/interact/strike_slip_networks/antiplane_2d
h="-use_hmatrix 4 -hmmvp_tol 1e-3"
for q in "0.0015 152" "0.015 152" "0.005 215"; do
 set -- $q
 python3 ./run_phase_diagram.py --laws slip --x $2 --xmax 1000 --cycles 12 --cmin 15.4 --maxcells 12000 --maxnp 8 --ncpus 60 --dir creep_slip_$1 --gen_opts="--vs_ab $1" --rsf_opts="$h" --only si_slip_b0.02_ab0.5_X$2 $DRY > creep2_slip_$1.log 2>&1 &
 sleep 5
done
wait
echo CREEPTEST2DONE
