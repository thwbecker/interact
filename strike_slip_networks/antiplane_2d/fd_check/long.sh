#!/bin/bash
# long.sh jobs run ...: fully dynamic runs repeated from the start with the same input and options, three times as long (45 recurrence
# estimates), directories <run>long, 4 threads each; the onsets rested on 4 to 22 events per run
J=$1; shift
export LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/ PATH=/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")" || exit 1
one() {
    s=$1; d=${s}long
    [ -e $d ] && { echo "$d exists"; return; }
    mkdir $d; cp $s/{geom.in,rsf.dat,ic.in,params.txt,run.opts,stations.in} $d/
    N=$(wc -l < $d/geom.in); T=$(python3 -c "print(45*$(sed 's/.*t_est_yr //; s/ .*//' $d/params.txt))")
    b=/tmp/rsf_fd2_knox/rsf_solve; case $s in new_*) b=/tmp/rsf_fd3_knox/rsf_solve;; esac
    ./run1.sh $d $T $b 1 4 -fd_mode 1 -fd_lmax $((15*N/2)); echo "$(date +%m-%d\ %H:%M) $d $(tail -n 1 $d/rsf_solve.log)"
}
export -f one
printf '%s\n' "$@" | xargs -P $J -I{} bash -c 'one {}'
echo LONGDONE
