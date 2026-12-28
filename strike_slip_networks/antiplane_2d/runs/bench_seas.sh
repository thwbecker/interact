#!/bin/bash
# bench_seas.sh bindir problem stop_yr ds_km:rtol ...: SEAS benchmarks BP1-QD (bp1, 3000 yr) and BP2-QD (bp2, 1200 yr) of Erickson
# et al. (2020), all given cell sizes and time step tolerances at once with 8 ranks each; runs in bench_seas/, compared with the
# published numbers by bench_seas.py. As used: bp1 3000 0.05:1e-5 0.025:1e-5; bp2 1200 0.025:1e-5 0.05:1e-5 0.05:1e-6 0.1:1e-5 0.2:1e-5
bindir=$1
problem=$2
stop=$3
shift 3
export OMP_NUM_THREADS=1 LD_LIBRARY_PATH=/home/twb/progs/src/gmt/build//lib/ PATH=$bindir:/home/twb/progs/src/petsc/build/bin:$PATH
cd "$(dirname "$0")/.." || exit 1
gen=$PWD/../../visco_elastic/anti_plane_cycles/gen_cycles2d.py
run(){
    ds=$1
    rtol=$2
    dir=bench_seas/${problem}_ds${ds}_rtol$rtol
    mkdir -p $dir
    cd $dir || exit 1
    python3 $gen $problem $ds 40 1 10 cyc > gen.log
    opts=$(sed -n 's/.*pass: //p' gen.log)
    mpirun -np 8 rsf_solve -geom_file cyc_geom.in -rsf_file cyc_rsf.dat -rsf_ic_file cyc_ic.in $opts -rtol $rtol -ts_rk_type 3bs -dt_monitor_yr 5 -rsf_catalog -vel_event 0.01 -rsf_checkpoint_wall 120 -stop_time_yr $stop > rsf_solve.log 2>&1
    echo "$problem ds $ds rtol $rtol rc $? $(date '+%m-%d %H:%M')"
}
for q in "$@"; do
    run ${q%:*} ${q#*:} &
done
wait
echo "BENCHSEAS_DONE $problem"
