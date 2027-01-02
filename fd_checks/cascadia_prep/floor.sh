./one.sh PD07_fl0 rsf_solve.fl 9 PD07 sigma 500 5000 -fd_floor_reset 0 -fd_seed_mid 1 &
./one.sh PD07_fl1 rsf_solve.fl 9 PD07 sigma 500 5000 -fd_floor_reset 1 -fd_seed_mid 1 &
./one.sh PD06_fl0 rsf_solve.fl 9 PD06 sigma 500 5000 -fd_floor_reset 0 -fd_seed_mid 1 &
./one.sh PD06_fl1 rsf_solve.fl 9 PD06 sigma 500 5000 -fd_floor_reset 1 -fd_seed_mid 1 &
wait
