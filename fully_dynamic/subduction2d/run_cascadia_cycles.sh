#!/bin/sh
# QD and fully dynamic earthquake cycles on the Cascadia sections (megathrust and splays), each
# without and with normal-stress coupling, with figures. One run_2d_cascadia.sh "q m c" per section
# and variant, the all-cell series of both runs (-rsf_series_file), then plot_cascadia_cycles.py.
#
# usage: fully_dynamic/subduction2d/run_cascadia_cycles.sh [h_m] [ranks] [years] [sections] [variants] [mpi] [outdir] [binary]
#   h 500 (element size, m), ranks 16 (MPI), years 1500, sections "PD13 PD06 PD07",
#   variants "nosigma sigma", mpi "mpirun",
#   outdir "fd_checks/cascadia_h<h>" (not under git), binary bin/rsf_solve (for a long series give a private copy).
#   nosigma: normal stress fixed at its initial value; sigma: normal stress follows the slip
#   (-calc_sigma_dot 1, with the floor -sigma_floor, default 1 MPa). The input files of
#   test_twod/cascadia/<name>_nosigma and <name>_sigma are identical, so both variants read the
#   _nosigma directory and differ only in that option.
# Output, all in outdir: 2d_<section>_<variant>_<h>m/ (run_2d_cascadia.sh's summary.txt, qd/, fd_mpi/, and
#   cycles.png, cycles.txt from plot_cascadia_cycles.py, compare.png from plot_cascadia_compare.py),
#   cascadia_geometry_<h>m.png (the sections' faults) and cascadia_cycles_<h>m_<sections>_<variants>.txt, which collects
#   the QD against FD comparisons and event slips. Run from the repository root after
#   make bin/rsf_solve. For runs already done, the figures alone:
#   python3 fully_dynamic/subduction2d/plot_cascadia_compare.py <outdir>/2d_PD*_500m --geometry cascadia_geometry_500m.png
h=${1-500}
np=${2-16}
years=${3-1500}
sections=${4-PD13 PD06 PD07}
variants=${5-nosigma sigma}
mpi=${6-mpirun}
odir=${7-fd_checks/cascadia_h$h}
bin=${8-bin/rsf_solve}
[ -x $bin ] || { echo "run from the repository root ($bin not found)"; exit 1; }
mkdir -p $odir
d=fully_dynamic/subduction2d
tag=`echo $sections $variants | tr ' ' '_'`      # several calls can share an outdir
sum=$odir/cascadia_cycles_${h}m_$tag.txt
outs=""
echo "run_cascadia_cycles `date`, h $h m, $np ranks, $years yr, sections '$sections', variants '$variants'" > $sum
for s in $sections; do
  sec=test_twod/cascadia/${s}_nosigma
  [ -d $sec ] || { echo "$s: no directory $sec" | tee -a $sum; continue; }
  for v in $variants; do
    case $v in
      nosigma) opt="" ;;
      sigma) opt="-calc_sigma_dot 1" ;;
      *) echo "variant $v: nosigma or sigma" | tee -a $sum; continue ;;
    esac
    out=$odir/2d_${s}_${v}_${h}m
    echo "`date`: $s $v -> $out"
    OPENBLAS_NUM_THREADS=1 $d/run_2d_cascadia.sh "q m c" $h $np "$mpi" $years $sec $out \
      "$opt -rsf_series_file rsf_series.bin -rsf_series_dt_yr 1" auto $bin > /dev/null 2>&1
    python3 $d/plot_cascadia_cycles.py $out --runs qd fd_mpi --title "$s, $v, $h m" > /dev/null 2>&1 \
      || echo "  plotting failed for $out" | tee -a $sum
    python3 $d/plot_cascadia_compare.py $out >> $sum 2>&1 || echo "  comparison figure failed for $out" | tee -a $sum
    outs="$outs $out"
    echo "== $s $v ($out)" >> $sum
    grep -E 'coarsen_2d|: rc |tables over|rsf_fd: phase|^c: ' $out/summary.txt >> $sum
    [ -f $out/cycles.txt ] && sed 's/^/   /' $out/cycles.txt >> $sum
  done
done
python3 $d/plot_cascadia_compare.py $outs --geometry $odir/cascadia_geometry_${h}m_$tag.png > /dev/null 2>&1
cat $sum
