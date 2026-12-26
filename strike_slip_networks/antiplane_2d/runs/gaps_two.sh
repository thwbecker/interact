#!/bin/bash
# gaps_two.sh: runs for the gaps near the onsets
cd "$(dirname "$0")/.." || exit 1
export LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/ PATH=/tmp/rsf_solve_knox:/home/twb/progs/src/petsc/build/bin:$PATH OMP_NUM_THREADS=1
for q in "0.3 256 4" "0.5 181 1" "0.75 64 0.142857142857"; do set -- $q; python3 ./run_phase_diagram.py --plan grid --laws two --cmin 15.4 --c1min 10.3 --maxcells 20000 --maxnp 6 --ncpus 60 --dir two_ic2 --seed 2 --ic_amp 0.5 --rsf_opts="-use_hmatrix 4 -hmmvp_tol 1e-3" --gen_opts="--b2_b1 $3 --rho 0.2" --only si_two_b0.02_ab$1_X$2 > gaps_two_$1.log 2>&1 & done
cd slip_profiles/cells; python3 mklarge.py R0.625_128_c15.4 128 15.4 R0.625_128_c15.4long 1 2>&1 | grep -v -i warn; echo 40 > R0.625_128_c15.4long/stop_yr; ./run1.sh R0.625_128_c15.4long 6 /tmp/rsf_solve_knox 500; wait
