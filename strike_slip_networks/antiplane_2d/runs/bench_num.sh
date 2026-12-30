#!/bin/bash
# bench_num.sh ncpus bindir maxcells set ...: further tests of the comparison with Cattania (2019) Fig. 2a, the published W in m, a - b
# mirrored in the creeping part (as bench_test.sh)
#   rtol6    time-step tolerance 1e-6 instead of 1e-5, all cases, runs in bench_test/rtol6 (bench_test.py)
#   abshift  a/b 0.015 smaller and larger at the same W in m, series 0.525 and 0.675 (b 0.01), runs in bench_test_abshift
#            (W/L_inf goes with (1 - a/b)^2)
#   vscell2  cells in the creeping part twice as large, as in the published simulations, runs in bench_test/vscell2 (bench_test.py)
ncpus=$1
bindir=$2
maxcells=$3
shift 3
export OMP_NUM_THREADS=1 LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/ PATH=$bindir:/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")/.." || exit 1
mkdir -p bench_test bench_test_abshift
for s in "$@"; do
    list=bench_len40/list.txt
    dir=bench_test/$s
    log=bench_test/$s.log
    more=
    gen="--vs_ab mirror"
    case $s in
        vscell2) gen="--vs_ab mirror --vs_cell 2" ;;
        rtol6) more="--rsf_opts=-rtol 1e-6" ;;
        abshift)
            dir=bench_test_abshift
            log=bench_test_abshift.log
            list=bench_test_abshift/list.txt
            awk '(($1 == 0.525) || ($1 == 0.675)) && ($3 > 7) {
                   for (i = -1; i <= 1; i += 2) {
                       r = $1 + i * 0.015
                       printf("%.3f %s %.4g %s %s %s\n", r, $2, $3 * ((1 - r) / (1 - $1))^2, $4, $1, $3)
                   }
                 }' bench_len40/list.txt > $list
            ;;
        *) echo "unknown set $s"; exit 1 ;;
    esac
    python3 ./run_phase_diagram.py --laws aging --list $list --xmax 1000 --cmin 7.7 --cycles 30 --order small --maxnp 8 --maxcells $maxcells --ncpus $ncpus --dir $dir --gen_opts="$gen" ${more:+"$more"} > $log 2>&1
    echo "$s done $(date '+%m-%d %H:%M')"
done
echo BENCHNUM_DONE
