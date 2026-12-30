#!/bin/bash
# bench_variants.sh [ncpus] [bindir] [dry]: five cases where bench_cattania.sh gives fewer earthquakes per cycle than Cattania
# (2019) Fig. 2a, with one thing changed at a time; runs in bench_var/<variant>, compared by bench_variants.py
#   ic2, ic3  other starting states (seed 2, 3; amplitude of the perturbation 0.5, 0.9)
#   fine      15.4 instead of 7.7 cells per min(L_inf, L_b)
#   vsW2      creeping part 2 W instead of W
#   vsab15    a - b 0.015 instead of 0.005 in the creeping part
#   swapb     b 0.02 where that study has 0.01, and the other way round (check of the symbols read off the figure)
ncpus=${1-80}
bindir=${2-/tmp/rsf_solve_jackie}
dry=${3-}
export OMP_NUM_THREADS=1 PATH=$bindir:/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")/.." || exit 1
mkdir -p bench_var
printf "0.225 0.01 62.8\n0.375 0.01 80.6\n0.525 0.01 46.1\n0.675 0.01 41.9\n0.750 0.02 52.4\n" > bench_var/list.txt
printf "0.225 0.02 62.8\n0.375 0.02 80.6\n0.525 0.02 46.1\n0.675 0.02 41.9\n0.750 0.01 52.4\n" > bench_var/swap.txt
run() {
    name=$1
    list=$2
    cmin=$3
    gen=$4
    shift 4
    c="python3 ./run_phase_diagram.py --laws aging --list bench_var/$list.txt --xmax 1000 --cmin $cmin --cycles 30 --order small --maxnp 8 --maxcells 9000 --ncpus $ncpus --dir bench_var/$name $*"
    [ "$dry" = dry ] && c="$c --dry"
    $c --gen_opts="$gen"
}
run ic2 list 7.7 "" --seed 2 --ic_amp 0.5
run swapb swap 7.7 ""
run ic3 list 7.7 "" --seed 3 --ic_amp 0.9
run vsW2 list 7.7 "--vs_W 2"
run vsab15 list 7.7 "--vs_ab 0.015"
run fine list 15.4 ""
echo VARIANTS_DONE
