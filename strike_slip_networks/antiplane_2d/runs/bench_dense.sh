#!/bin/bash
# bench_dense.sh ncpus bindir: the cases of bench_len40 with 2000 to 3400 cells again with the dense matrix, all else equal.
# bench_len40 has the hmmvp H-matrix (tolerance 1e-3) for these and the sets of bench_test the dense one, so this separates the
# matrix from the change made in each set. Runs in bench_test/dense, compared by bench_test.py
ncpus=$1
bindir=$2
export OMP_NUM_THREADS=1 LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/ PATH=$bindir:/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")/.." || exit 1
list=bench_test/list_dense.txt
: > $list
for r in $(grep -l "backend HMMVP" bench_len40/si_aging_*/rsf_solve.log); do
    m=$(grep -o "backend HMMVP m [0-9]*" $r | awk '{print $4}')
    x=$(echo $r | sed 's/.*_X\([0-9.]*\)\/.*/\1/')
    ab=$(echo $r | sed 's/.*_ab\([0-9.]*\)_X.*/\1/')
    [ $m -le 3400 ] && awk -v ab=$ab -v x=$x '($1 == ab) && ($3 == x)' bench_len40/list.txt >> $list
done
python3 ./run_phase_diagram.py --laws aging --list $list --xmax 1000 --cmin 7.7 --cycles 30 --order small --maxnp 8 --maxcells 3400 --ncpus $ncpus --dir bench_test/dense --gen_opts="--vs_ab mirror" > bench_test/dense.log 2>&1
echo "BENCHDENSE_DONE $(date '+%m-%d %H:%M')"
