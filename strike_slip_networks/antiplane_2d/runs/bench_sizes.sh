#!/bin/bash
# bench_sizes.sh ncpus bindir: sizes between those of Cattania (2019) Fig. 2a, the published setup and W in m (as bench_mu.sh len40), to
# locate the onset of partial ruptures and the change from 2 to more earthquakes per cycle where they are not in the published interval;
# runs in bench_test_sizes (names in our W/L_inf, 4/3 of the published), listed by bench_sizes.py
ncpus=$1
bindir=$2
export OMP_NUM_THREADS=1 LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/ PATH=$bindir:/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")/.." || exit 1
mkdir -p bench_test_sizes
for q in "0.15 0.02 11 13 15.5 21 24 28 32 43 50 58 67" "0.3 0.02 14.5 17 20 58 67 77 88 115 130" \
    "0.525 0.01 6.7 7.9 9.4 13.5 16 19 53 60 70 80" "0.675 0.01 6.4 7.6 9 12.5 14.5 17 48 55 63 73" \
    "0.225 0.01 36 43 51 70 78 87 97 110" "0.375 0.01 47 55 65"; do
    set -- $q
    ab=$1
    b=$2
    shift 2
    for x in "$@"; do
        awk -v a=$ab -v b=$b -v x=$x 'BEGIN {printf "%s %s %.4g\n", a, b, x * 4 / 3}'
    done
done > bench_test_sizes/list.txt
python3 ./run_phase_diagram.py --laws aging --list bench_test_sizes/list.txt --xmax 1000 --cmin 7.7 --cycles 30 --order small --maxnp 8 --maxcells 5000 --ncpus $ncpus --dir bench_test_sizes --gen_opts="--vs_ab mirror"
echo BENCHSIZES_DONE
