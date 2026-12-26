#!/bin/bash
# bench_variants2.sh [ncpus] [bindir] [dry]: further checks of the four b 0.01 cases of bench_variants.sh; runs in bench_var/<name>
#   sizes     W/L_inf between the sizes of Cattania (2019) Fig. 2a, to find where more than 2 earthquakes per cycle begin
#   coarse    3.85 cells per min(L_inf, L_b), under-resolved on purpose, only to see which way coarse cells act
#   rtol4, rtol6   relative tolerance of the time steps 1e-4, 1e-6 instead of 1e-5
ncpus=${1-60}
bindir=${2-/tmp/rsf_solve_jackie}
dry=${3-}
export OMP_NUM_THREADS=1 PATH=$bindir:/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")/.." || exit 1
grep -v "^0.75" bench_var/list.txt > bench_var/list4.txt
for q in "0.225 75 90 105 150" "0.375 95 110 135" "0.525 55 65 78 110" "0.675 50 60 70"; do
    set -- $q
    ab=$1
    shift
    for x in "$@"; do
        echo "$ab 0.01 $x"
    done
done > bench_var/sizes.txt
run() {
    name=$1
    list=$2
    cmin=$3
    rsf=$4
    shift 4
    c="python3 ./run_phase_diagram.py --laws aging --list bench_var/$list.txt --xmax 1000 --cmin $cmin --cycles 30 --order small --maxnp 8 --maxcells 9000 --ncpus $ncpus --dir bench_var/$name $*"
    [ "$dry" = dry ] && c="$c --dry"
    $c --rsf_opts="$rsf"
}
run coarse list4 3.85 "" --coarse_ok
run rtol4 list4 7.7 "-rtol 1e-4"
run rtol6 list4 7.7 "-rtol 1e-6"
run sizes sizes 7.7 ""
echo VARIANTS2_DONE
