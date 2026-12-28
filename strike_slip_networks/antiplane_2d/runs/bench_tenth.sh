#!/bin/bash
# bench_tenth.sh ncpus bindir: a/b 0.825, b 0.01, W/L_inf 47.7 of Cattania (2019), too large for the limits of bench_test.sh and
# bench_num.sh, with some of the changes of those sets; runs in bench_test/<set>, compared by bench_test.py
ncpus=$1
bindir=$2
export OMP_NUM_THREADS=1 LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/ PATH=$bindir:/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")/.." || exit 1
awk '($1 == 0.825) && ($3 == 63.6)' bench_len40/list.txt > bench_test/list_tenth.txt
run(){
    dir=$1
    gen=$2
    shift 2
    python3 ./run_phase_diagram.py --laws aging --list bench_test/list_tenth.txt --xmax 1000 --cmin 7.7 --cycles 30 --order small --maxnp 8 --maxcells 12000 --ncpus $ncpus --dir bench_test/$dir "$@" --gen_opts="$gen" > bench_test/tenth_$dir.log 2>&1 &
    sleep 15
}
run ab0.005 "--vs_ab 0.005"
run ab0.01 "--vs_ab 0.01"
run ab0.02 "--vs_ab 0.02"
run vscell2 "--vs_ab mirror --vs_cell 2"
run ic2 "--vs_ab mirror" --seed 2 --ic_amp 0.5
run rtol6 "--vs_ab mirror" "--rsf_opts=-rtol 1e-6"
wait
echo "BENCHTENTH_DONE $(date '+%m-%d %H:%M')"
