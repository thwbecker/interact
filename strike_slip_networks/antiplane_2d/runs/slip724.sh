#!/bin/bash
# slip724.sh: slip law, a/b 0.1, W/L_inf 724, 15.4 cells (knox): test of a prediction (partial ruptures from 380 to 655 on; old/HANDOFF_history.md): full ruptures only
export LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/ PATH=/tmp/rsf_solve_knox:/home/twb/progs/src/petsc/build/bin:$PATH OMP_NUM_THREADS=1
cd "$(dirname "$0")/.." || exit 1
python3 ./run_phase_diagram.py --laws slip --x 724 --xmax 1000 --cycles 12 --cmin 15.4 --maxcells 30000 --maxnp 8 --ncpus 62 --dir slip_x512 --rsf_opts="-use_hmatrix 4 -hmmvp_tol 1e-3" --only si_slip_b0.02_ab0.1_X724 $1 > slip724.log 2>&1
