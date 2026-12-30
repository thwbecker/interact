#!/bin/bash
# bench_cattania.sh fix|mirror [ncpus] [bindir] [dry]: the simulations of Cattania (2019) Fig. 2a (cattania_fig2a.txt,
# digitised) one to one, aging law, the published settings (7.7 cells per min(L_inf, L_b), events above 0.1 m/s), with the
# friction of the creeping part read in two ways: a - b = 0.005 throughout (fix) or b - a of the velocity-weakening
# part (mirror); runs in bench_<set>, one host per set; bindir has rsf_solve
set=${1-fix}
ncpus=${2-60}
bindir=${3-/tmp/rsf_solve_knox}
dry=${4-}
export OMP_NUM_THREADS=1 LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/
export PATH=$bindir:/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")" || exit 1
vs=0.005
[ "$set" = mirror ] && vs=mirror
c="python3 ./run_phase_diagram.py --laws aging --list cattania_fig2a.txt --xmax 1000 --cmin 7.7 --cycles 30 --order small --maxnp 8 --ncpus $ncpus --dir bench_$set"
[ "$dry" = dry ] && c="$c --dry"
$c --maxcells 1500 --gen_opts="--vs_ab $vs" > bench_$set.s.log 2>&1
$c --maxcells 45000 --gen_opts="--vs_ab $vs" --rsf_opts="-use_hmatrix 4 -hmmvp_tol 1e-3" > bench_$set.log 2>&1
echo BENCHDONE
