#!/bin/sh
# QD against fully dynamic cycles on several Cascadia sections (megathrust and splays), one
# run_2d_cascadia.sh "q m c" per section, then a short table of the event comparisons.
#
# usage: fully_dynamic/subduction2d/run_cascadia_suite.sh [h_m] [ranks] [years] [sections] [mpi] [extra]
#   h 500 (element size, m), ranks 16 (MPI), years 1500, sections "PD13 PD06 PD07" (directories
#   test_twod/cascadia/<name>_nosigma; give e.g. PD13_sigma to use another variant), mpi "mpirun",
#   extra rsf_solve options (default "-calc_sigma_dot 1": normal stress coupled, which matters on
#   the splays). Output: 2d_<section>_<h>m/ per section (as run_2d_cascadia.sh) and
#   cascadia_suite_<h>m.txt with the comparisons. Run from the repository root after
#   make bin/rsf_solve; OPENBLAS_NUM_THREADS=1 is set for the BLAS.
h=${1-500}
np=${2-16}
years=${3-1500}
sections=${4-PD13 PD06 PD07}
mpi=${5-mpirun}
extra=${6--calc_sigma_dot 1}
[ -x bin/rsf_solve ] || { echo "run from the repository root (bin/rsf_solve not found)"; exit 1; }
sum=cascadia_suite_${h}m.txt
echo "run_cascadia_suite `date`, h $h m, $np ranks, $years yr, options '$extra'" > $sum
for s in $sections; do
  case $s in
    *_*) dir=test_twod/cascadia/$s ;;
    *) dir=test_twod/cascadia/${s}_nosigma ;;
  esac
  [ -d $dir ] || { echo "$s: no directory $dir" >> $sum; continue; }
  out=2d_${s}_${h}m
  OPENBLAS_NUM_THREADS=1 fully_dynamic/subduction2d/run_2d_cascadia.sh "q m c" $h $np "$mpi" $years $dir $out "$extra" > /dev/null 2>&1
  echo "== $s ($dir)" >> $sum
  grep -E 'coarsen_2d|: rc |tables over|rsf_fd: phase|^c: ' $out/summary.txt >> $sum
done
cat $sum
