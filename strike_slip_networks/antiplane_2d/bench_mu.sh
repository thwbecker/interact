#!/bin/bash
# bench_mu.sh mu40|len40|len40_cs<speed> [ncpus] [bindir] [dry] [maxcells]: L_inf in Cattania (2019) Fig. S2 is 1.32 times that for 30 GPa, i.e. an elastic
# modulus of 40 GPa. The cases of bench_cattania.sh up to 2000 cells, creeping part b - a of the velocity-weakening part (the published
# SI, section 6), with
#   mu40   shear modulus 40 GPa
#   len40  shear modulus 30 GPa, 40 GPa only in L_inf: the published W/L_inf times 4/3
#   len40_cs<speed>  as len40, with that shear wave speed in m/s (radiation damping mu/(2 cs); the published cs is not stated)
# more than 2000 cells (default maximum): hmmvp, 1e-3; runs in bench_<set>, compared by bench_mu.py
set=${1-mu40}
ncpus=${2-40}
bindir=${3-/tmp/rsf_solve_jackie}
dry=${4-}
maxcells=${5-2000}
hm=
[ $maxcells -gt 2000 ] && hm="-use_hmatrix 4 -hmmvp_tol 1e-3"
export OMP_NUM_THREADS=1 PATH=$bindir:/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")" || exit 1
list=cattania_fig2a.txt
gen="--vs_ab mirror --mu 40"
if [ "${set#len40}" != "$set" ]; then
    mkdir -p bench_$set
    list=bench_$set/list.txt
    gen="--vs_ab mirror"
    [ "${set#len40_cs}" != "$set" ] && gen="$gen --cs ${set#len40_cs}"
    awk '$1 !~ /#/ {printf "%s %s %.4g %s\n", $1, $2, $3 * 4 / 3, $4}' cattania_fig2a.txt > $list
fi
c="python3 ./run_phase_diagram.py --laws aging --list $list --xmax 1000 --cmin 7.7 --cycles 30 --order small --maxnp 8 --maxcells $maxcells --ncpus $ncpus --dir bench_$set"
[ "$dry" = dry ] && c="$c --dry"
$c --gen_opts="$gen" --rsf_opts="$hm"
echo BENCHMU_DONE
