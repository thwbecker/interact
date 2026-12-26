#!/bin/bash
# bench_variants3.sh [ncpus] [bindir] [dry]: the creeping part in the four b 0.01 cases of bench_variants.sh; runs in bench_var/<name>
#   vsab15, vsW2, fine   as in bench_variants.sh (same directories, finished runs are skipped)
#   vsab15e4  a - b 0.0015 in the creeping part
#   vsb20     b 0.02 in the creeping part, a - b 0.005
#   vsb02     b 0.002 in the creeping part, a - b 0.005
ncpus=${1-60}
bindir=${2-/tmp/rsf_solve_jackie}
dry=${3-}
export OMP_NUM_THREADS=1 PATH=$bindir:/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")/.." || exit 1
run() {
    name=$1
    cmin=$2
    gen=$3
    c="python3 ./run_phase_diagram.py --laws aging --list bench_var/list4.txt --xmax 1000 --cmin $cmin --cycles 30 --order small --maxnp 8 --maxcells 9000 --ncpus $ncpus --dir bench_var/$name"
    [ "$dry" = dry ] && c="$c --dry"
    $c --gen_opts="$gen"
}
run vsab15e4 7.7 "--vs_ab 0.0015"
run vsb20 7.7 "--vs_b 0.02"
run vsb02 7.7 "--vs_b 0.002"
run vsab15 7.7 "--vs_ab 0.015"
run vsW2 7.7 "--vs_W 2"
run fine 15.4 ""
echo VARIANTS3_DONE
