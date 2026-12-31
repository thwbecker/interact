#!/bin/bash
# long.sh jobs threads run ...: fully dynamic runs repeated from the start with the same input and options, three times as long (45
# recurrence estimates), directories <run>long; the onsets rested on 4 to 22 events per run. new_<run>: with the rsf_solve that has the
# corrected slip-rate record (2026-12-24), input from <run> if there is no new_<run>. Input from mkfd.py only: with the 9 digits of
# gen_antiplane.py the code finds many segments and fills the memory of the host, hence also the limit of 100 GB (28 GB was the most used). Binaries in /tmp/rsf_fd2_<host>, /tmp/rsf_fd3_<host>
J=$1; export NT=$2; shift 2
export LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/ PATH=/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")" || exit 1
one() {
    s=$1; d=${s}long; from=$s
    [ -e $d ] && { echo "$d exists"; return; }
    [ -e $from ] || from=${s#new_}
    mkdir $d; cp $from/{geom.in,rsf.dat,ic.in,params.txt,run.opts,stations.in} $d/
    N=$(wc -l < $d/geom.in); T=$(python3 -c "print(45*$(sed 's/.*t_est_yr //; s/ .*//' $d/params.txt))")
    v=2; case $s in new_*) v=3;; esac
    ./run1.sh $d $T /tmp/rsf_fd${v}_$(hostname -s)/rsf_solve 1 $NT -fd_mode 1 -fd_lmax $((15*N/2)); echo "$(date +%m-%d\ %H:%M) $d $(tail -n 1 $d/rsf_solve.log)"
}
export -f one
ulimit -v 100000000
printf '%s\n' "$@" | xargs -P $J -I{} bash -c 'one {}'
echo LONGDONE
