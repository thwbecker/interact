cd /home/twb/progs/src/interact/fd_checks/cascadia_prep; mkdir -p safety; cd safety; B=../../build_prep/bin/rsf_solve; G=../s13_seed0/geom; export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1
O="-geom_file $G/geom_PD13.in -rsf_file $G/rsf_ab.in -rsf_dc_file $G/rsf_dc.in -rsf_sigma_file $G/rsf_sigma.in -rsf_vpl_file $G/rsf_vpl.in -rsf_ic_file $G/rsf_ic.in -state_law 1 -shear_modulus 3.0e10 -s_wave_speed 3464 -vpl 1.2e-9 -rtol 1e-5 -ts_rk_type 3bs -fd_mode 1"
echo "== hmatrix"; $B $O -use_hmatrix 4 -stop_time_yr 1 2>&1 | grep -m2 -E "use_hmatrix|rsf_fd"
echo "== station"; $B $O -fd_stations 5000 -stop_time_yr 1 2>&1 | grep -m2 "fd_stations"
