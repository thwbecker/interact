#!/bin/bash
# fine_slip_0.3_0.4.sh [dry]: slip law, smallest sizes with partial ruptures at a/b 0.3 and 0.4 from the standard start with 30.8 cells
# (knox; before, these onsets had 15.4 cells from the standard start and 30.8 only from an alternating state); waits for free cores,
# as the fully dynamic runs there use 4 threads each
dry=${1-}
export LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/ PATH=/tmp/rsf_solve_knox:/home/twb/progs/src/petsc/build/bin:$PATH OMP_NUM_THREADS=1
cd "$(dirname "$0")/.." || exit 1
c="python3 ./run_phase_diagram.py --plan grid --laws slip --x 256 362 --maxcells 45000 --maxnp 8 --ncpus 60 --cycles 12 --cmin 30.8 --dir slip_fine_n"
if [ "$dry" = dry ]; then
    c="$c --dry"
else
    while [ $(pgrep -f "^mpirun.*fd_mode" | wc -l) -gt 11 ]; do
        sleep 60
    done
fi
$c --rsf_opts="-use_hmatrix 4 -hmmvp_tol 1e-3" --only si_slip_b0.02_ab0.3_X362 si_slip_b0.02_ab0.4_X256 > slip_fine_n.log 2>&1
