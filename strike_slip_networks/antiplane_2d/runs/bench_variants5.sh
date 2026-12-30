#!/bin/bash
# bench_variants5.sh [ncpus] [bindir] [dry]: a - b 0.05 in the creeping part for all cases of Cattania (2019) Fig. 2a up to 1500 cells
# (bench_strong, read by ../old/bench_variants.py) and for the sizes in between of bench_variants2.sh (bench_var/sizes50)
ncpus=${1-60}
bindir=${2-/tmp/rsf_solve_jackie}
dry=${3-}
export OMP_NUM_THREADS=1 PATH=$bindir:/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")/.." || exit 1
c="python3 ./run_phase_diagram.py --laws aging --xmax 1000 --cmin 7.7 --cycles 30 --order small --maxnp 8 --ncpus $ncpus"
[ "$dry" = dry ] && c="$c --dry"
$c --list cattania_fig2a.txt --maxcells 1500 --dir bench_strong --gen_opts="--vs_ab 0.05"
$c --list bench_var/sizes.txt --maxcells 9000 --dir bench_var/sizes50 --gen_opts="--vs_ab 0.05"
echo VARIANTS5_DONE
