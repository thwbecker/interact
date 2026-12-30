#!/bin/bash
# bench_creep.sh ncpus bindir maxcells b vs_ab: the cases of one b of Cattania (2019) Fig. 2a (the published W in m, as bench_test.sh) with
# the same a - b = vs_ab in the creeping part of all of them; a/b 0.75, b 0.02 is left out for vs_ab 0.005, where it is the
# mirrored value. Tests one creeping part for all cases, a 0.025: vs_ab 0.005 at b 0.02, 0.015 at b 0.01
# runs in bench_test/ab<vs_ab>, those there already are kept
ncpus=$1
bindir=$2
maxcells=$3
b=$4
vs_ab=$5
export OMP_NUM_THREADS=1 LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/ PATH=$bindir:/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")/.." || exit 1
mkdir -p bench_test
list=bench_test/list_b${b}_ab$vs_ab.txt
awk -v b="$b" -v v="$vs_ab" '($2 == b) && !(($1 == 0.75) && (v == 0.005))' bench_len40/list.txt > "$list"
python3 ./run_phase_diagram.py --laws aging --list "$list" --xmax 1000 --cmin 7.7 --cycles 30 --order small --maxnp 8 --maxcells $maxcells --ncpus $ncpus --dir bench_test/ab$vs_ab --gen_opts="--vs_ab $vs_ab" > bench_test/creep_b${b}_ab$vs_ab.log 2>&1
echo "BENCHCREEP_DONE $(date '+%m-%d %H:%M')" >> bench_test/creep_b${b}_ab$vs_ab.log
