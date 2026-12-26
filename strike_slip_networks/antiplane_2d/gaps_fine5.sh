#!/bin/bash
# gaps_fine5.sh [dry]: slip law at a/b 0.2, W/L_inf 512 with 30.8 cells from the standard start (knox)
dry=${1-}
export OMP_NUM_THREADS=1 LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/
export PATH=/tmp/rsf_solve_knox:/home/twb/progs/src/petsc/build/bin:$PATH
cd /home/twb/progs/src/interact/strike_slip_networks/antiplane_2d
c="python3 ./run_phase_diagram.py --plan grid --maxcells 45000 --maxnp 8 --ncpus 60 --cycles 8 --cmin 30.8 --xmax 1000"
[ "$dry" = dry ] && c="$c --dry"
$c --laws slip --dir slip_fine_l --rsf_opts="-use_hmatrix 4 -hmmvp_tol 1e-3" --only si_slip_b0.02_ab0.2_X512
echo GAPS_FINE5_DONE
