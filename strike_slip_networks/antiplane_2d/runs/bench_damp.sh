#!/bin/bash
# bench_damp.sh ncpus bindir cs ...: the cases of bench_len40 that differ from Cattania (2019) Fig. 2a, with wave speed cs (m/s) in
# the damping mu/(2 cs), a - b mirrored in the creeping part; runs in bench_test/cs<cs>, compared by bench_test.py. A wide range of
# cs, to see if the damping, the only way b enters at equal a/b and W/L_inf, can give the difference between the two published values of b
ncpus=$1
bindir=$2
shift 2
export OMP_NUM_THREADS=1 LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/ PATH=$bindir:/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")/.." || exit 1
mkdir -p bench_test
for cs in "$@"; do
    list=bench_test/list_cs$cs.txt
    awk '{k = $1 * 1000 "_" $3}
         (k == "150_25.2") || (k == "150_102") || (k == "300_16.67") || (k == "300_134.7") ||
         (k == "225_83.73") || (k == "525_15.47") || (k == "525_61.47") || (k == "675_14.27") || (k == "675_55.87")' bench_len40/list.txt > $list
    python3 ./run_phase_diagram.py --laws aging --list $list --xmax 1000 --cmin 7.7 --cycles 30 --order small --maxnp 8 --maxcells 3000 --ncpus $ncpus --dir bench_test/cs$cs --gen_opts="--vs_ab mirror --cs $cs" > bench_test/cs$cs.log 2>&1 &
    sleep 45
done
wait
echo "BENCHDAMP_DONE $(date '+%m-%d %H:%M')"
