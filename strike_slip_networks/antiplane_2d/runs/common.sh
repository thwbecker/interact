# common.sh: matrix and time steps for new runs, and how one run is started; shared by start_states.sh, exact_geometry.sh and wuchen_models.sh.
# To be sourced; changes to the directory above runs/
export PATH=/home/twb/progs/src/petsc/build/bin:$PATH OMP_NUM_THREADS=1
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1
hmatrix="-use_hmatrix 4 -hmmvp_tol 1e-9"
timestep="-ts_rk_type 5dp -rtol 1e-7"       # accuracy/README.md; until 2026-12-31 3bs and 1e-5
export hmatrix timestep

run_case() {
    # directory recurrences ranks [further options]: run the input in the directory, with the settings of run_phase_diagram.py
    local dir=$1 recurrences=$2 ranks=$3
    shift 3
    (
        cd $dir || exit 1
        matrix=$hmatrix
        [ $(wc -l < geom.in) -lt 1500 ] && matrix=""
        read -r stop monitor station <<< "$(awk -v n=$recurrences '{for (i = 1; i < NF; i++) if ($i == "t_est_yr") {t = $(i + 1); print n * t, t / 20, t / 500; exit}}' OFMT=%.10g params.txt)"
        /usr/bin/time -f "wall %e s" mpirun -np $ranks rsf_solve $(cat run.opts) -stop_time_yr $stop $timestep -dt_monitor_yr $monitor \
            -rdx_monitor 0.1 -rsf_catalog -vel_event 0.1 -rsf_stations stations.in -rsf_station_dt_yr $station -rsf_station_vdense 1e-3 \
            -rsf_checkpoint_wall 1800 $matrix "$@" > rsf_solve.log 2>&1
    )
    echo "$(date +%m-%d\ %H:%M) $dir $(tail -n 1 $dir/rsf_solve.log)"
}
export -f run_case
