#!/bin/bash
# long_aging.sh: aging law, both sides of each onset (a - b 0.005 in the creeping part, 15.4 cells) for 90 recurrence estimates in place of 30
export PATH=${1-/tmp/rsf_solve_smokey}:/home/twb/progs/src/petsc/build/bin:$PATH OMP_NUM_THREADS=1
cd "$(dirname "$0")/.." || exit 1
o=""
for q in 0.1_X32 0.1_X38 0.2_X27 0.2_X32 0.3_X19 0.3_X23 0.4_X13.5 0.4_X16 0.5_X11 0.5_X13.5 0.625_X8 0.625_X9.5 0.75_X5.7 0.75_X6.7 0.875_X8 0.875_X9.5; do
    o="$o si_aging_b0.02_ab$q"
done
python3 ./run_phase_diagram.py --cmin 15.4 --laws aging --cycles 90 --x 5.7 6.7 8 9.5 11 13.5 16 19 23 27 32 38 --maxcells 9000 --maxnp 4 --ncpus 32 --order small --dir long_aging --only $o > long_aging.log 2>&1
