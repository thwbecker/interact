#!/bin/bash
# bench_test.sh ncpus bindir maxcells set ...: all cases of Cattania (2019) Fig. 2a up to maxcells cells with the published W in m
# (the published W/L_inf times 4/3, as bench_mu.sh len40) and one thing changed per set; runs in bench_test/<set>, compared by bench_test.py
#   swap        a and b exchanged in the creeping part (a - b still mirrored, but b differs there)
#   ab<value>   the same a - b in the creeping part of all cases
#   ic2, ic3    other starting states (seed 2, 3; amplitude of the perturbation 0.5, 0.9)
#   vsW2        creeping part 2 W long
#   fine        15.4 instead of 7.7 cells per min(L_inf, L_b)
ncpus=$1
bindir=$2
maxcells=$3
shift 3
export OMP_NUM_THREADS=1 LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/ PATH=$bindir:/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")/.." || exit 1
mkdir -p bench_test
for s in "$@"; do
    gen="--vs_ab mirror"
    cmin=7.7
    more=
    case $s in
        swap) gen="--vs_ab mirror --vs_b swap" ;;
        ab*) gen="--vs_ab ${s#ab}" ;;
        ic2) more="--seed 2 --ic_amp 0.5" ;;
        ic3) more="--seed 3 --ic_amp 0.9" ;;
        vsW2) gen="--vs_ab mirror --vs_W 2" ;;
        fine) cmin=15.4 ;;
        *) echo "unknown set $s"; exit 1 ;;
    esac
    python3 ./run_phase_diagram.py --laws aging --list bench_len40/list.txt --xmax 1000 --cmin $cmin --cycles 30 --order small --maxnp 8 --maxcells $maxcells --ncpus $ncpus --dir bench_test/$s $more --gen_opts="$gen" > bench_test/$s.log 2>&1
    echo "$s done $(date '+%m-%d %H:%M')"
done
echo BENCHTEST_DONE
