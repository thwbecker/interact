#!/bin/bash
# bench_tenth_h.sh ncpus bindir set ...: a/b 0.825, b 0.01, W/L_inf 47.7 of Cattania (2019) with the changes of bench_tenth.sh, but
# with the hmmvp H-matrix as in bench_len40 (10000 cells are too slow with the dense matrix); runs in bench_test/tenth/<set>
ncpus=$1
bindir=$2
shift 2
export OMP_NUM_THREADS=1 LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/ PATH=$bindir:/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")/.." || exit 1
mkdir -p bench_test/tenth
hm="-use_hmatrix 4 -hmmvp_tol 1e-3"
for set in "$@"; do
    gen="--vs_ab mirror"
    seed=""
    opts="$hm"
    case $set in
        ab*) gen="--vs_ab ${set#ab}" ;;
        vscell2) gen="--vs_ab mirror --vs_cell 2" ;;
        ic2) seed="--seed 2 --ic_amp 0.5" ;;
        rtol6) opts="$hm -rtol 1e-6" ;;
        *) echo "unknown set $set"; exit 1 ;;
    esac
    python3 ./run_phase_diagram.py --laws aging --list bench_test/list_tenth.txt --xmax 1000 --cmin 7.7 --cycles 30 --order small --maxnp 8 --maxcells 12000 --ncpus $ncpus --dir bench_test/tenth/$set $seed --gen_opts="$gen" --rsf_opts="$opts" > bench_test/tenth/$set.log 2>&1 &
    sleep 15
done
wait
echo "BENCHTENTHH_DONE $(date '+%m-%d %H:%M')"
