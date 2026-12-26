#!/bin/bash
# bench_variants4.sh [ncpus] [bindir] [dry]: the four b 0.01 cases of bench_variants.sh with a - b 0.03, 0.05 and 0.15 in the creeping
# part (towards steady creep at the plate rate); runs in bench_var/vsab30, vsab50, vsab150
ncpus=${1-60}
bindir=${2-/tmp/rsf_solve_jackie}
dry=${3-}
export OMP_NUM_THREADS=1 PATH=$bindir:/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")/.." || exit 1
for v in 30 50 150; do
    c="python3 ./run_phase_diagram.py --laws aging --list bench_var/list4.txt --xmax 1000 --cmin 7.7 --cycles 30 --order small --maxnp 8 --maxcells 9000 --ncpus $ncpus --dir bench_var/vsab$v"
    [ "$dry" = dry ] && c="$c --dry"
    $c --gen_opts="--vs_ab $(echo $v | awk '{print $1/1000}')"
done
echo VARIANTS4_DONE
