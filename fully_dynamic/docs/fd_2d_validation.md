# 2-D FD validation: results (plan: fd_2d_validation_plan.md)

Run directories: fd_checks/validation/ (s1: timings of fd_dynamic fsrup, s2: sem2dpack timings,
s2b: BP3 timings, s6: BP3 onset comparison); every run in fd_checks/validation/runs.txt.

## Accuracy (status 2026-12-21)

| case | rsf_solve / fd_dynamic | sem2dpack | result |
|---|---|---|---|
| single rupture, vertical, to the surface, half plane, 30 s, every lag | 100 / 50 / 25 m | 100 m elements, ngll 5 (200 to 100 m changes its potency by 0.1 percent) | potency 1.0033 / 1.0021 / 1.0014; slip on 0.1 to 0.9 Lf within 0.2 to 1.1 percent; rupture time 0.31 / 0.23 / 0.18 s early |
| the same, window tolerance 1e-2 with -fd_tail | 100 m | same | potency 1.017 (the window tolerance, not the element size, sets the error here) |
| step 3 (2026-12-21): half plane against sem2dpack 50 m (graded mesh, ngll 5, 5040 s on one core) | 200 / 100 / 50 / 25 m | | tol 1e-2: potency 1.015 / 1.016 / 1.016 / 1.013 (set by the window tolerance); tol 1e-3: 1.0146 / 1.0097 / 1.0056 / 1.0031, slip on 0.1 to 0.9 Lf within 0.26 to 1.7 percent, decreasing with element size; every lag at 50 m: 1.0011 (the same 50 m at tol 1e-3: 1.0056, so most of that excess is the window). Rupture times, median fd - sem: -329 / -249 / -166 / -113 ms (tol 1e-3), shrinking with refinement (nucleation; see the README of sem2dpack_rupture) |
| step 3: whole plane against sem2dpack 50 m (10688 s on one core) | 200 / 100 / 50 / 25 m, tol 1e-2 | | potency 1.0145 / 1.0080 / 1.0048 / 1.0032, slip on 0.1 to 0.9 Lf within 0.2 to 3.1 percent (largest near the top) |
| BP3-FD 90 degrees, event 1, slip over the same interval | 100 / 50 m | h0 0.2 km, one-sided | 0 to 15 km: within 1.2 to 3.8 / 0.7 to 1.4 percent; rupture times at the stations within 0.1 to 0.3 s; state before the event (theta, V, tau) the same to about 0.05 in log10 and 0.03 MPa |
| BP3-FD 90 degrees, events 1 to 2 | 100 / 50 m | one- / two-sided | 91.67 / 91.70 yr against 91.48 / 91.85 yr |
| BP1 antiplane, event 1 | 50 m | h0 0.2 km | slip at 0 to 15 km within 0.4 to 4.5 percent, mean 1.5650 against 1.5656 m (not yet redone with the same-interval definition) |
| BP3-FD 90 degrees, afterslip after event 1 | 50 m | h0 0.2 km, one-sided | slip at 17.5 / 20 / 25 km from 36 days to 1 yr after onset within 1.3 to 2.0 / 1.0 to 1.5 / 0.5 to 1.2 percent, slip rates within 0.03 in log10 (0.1 at 25 km after 0.5 yr); at 3 and 10 yr within 0.8 and 0.4 percent (cmp_afterslip.py; s6/afterslip_dz50.png) |
| BP3-FD 90 degrees, events to 600 yr | 100 / 50 m | h0 0.2 km one- and two-sided, h0 0.1 km one-sided (to 420 yr) | events 1, 2 agree; event 3: sem2dpack 368.3 yr (h0 0.2) and 391.6 yr (h0 0.1), rsf_solve 395.6 / 409.2 yr (100 / 50 m), 393.3 yr (100 m, -rtol 1e-8): not converged in either code (fd_plan.md, 2026-12-21) |
| BP1 antiplane, events to 600 yr | 100 / 50 m | h0 0.2 km | intervals 105.4 / 106.2, 118.9 / 118.9, 112.9 / 112.8 yr against 104.5, 119.4, 112.8; mean slip per event within 1.7 percent |

The BP3 runs at 90 degrees above used -fd_tol 1e-2 (before the 1e-3 default of 2026-12-21).

Open: dipping faults (running); dips below 30 degrees, curved faults and pairs of faults in the half
plane are not checked against an independent solution (HANDOFF.md, section 4, item 3).

## Speed (status 2026-12-20; walter, AMD 64 cores; times are wall clock)

sem2dpack (master) runs on one thread: its process has one thread with OMP_NUM_THREADS=8 (the solver
loop is not parallel), so its times are single-core times.

Single rupture (fsrup, half plane, 15 km, 30 s):

| run | cores | tables | marching | wall | memory |
|---|---|---|---|---|---|
| fd_dynamic 200 m, tol 1e-2 | 8 threads | 3.9 s | 0.7 s | 4.6 s | 54 MB |
| fd_dynamic 100 m, tol 1e-2 | 8 threads | 18.2 s | 8.6 s | 26.8 s | 378 MB |
| fd_dynamic 100 m, tol 1e-2 | 1 thread | 137.4 s | 25.3 s | 162.7 s | 381 MB |
| fd_dynamic 100 m, every lag | 8 threads | 23.4 s | 14.0 s | 37.4 s | 394 MB |
| fd_dynamic 50 m, tol 1e-2 | 8 threads | 107.5 s | 88.1 s | 195.7 s | 2.87 GB |
| fd_dynamic 50 m, every lag | 8 threads | 148.2 s | 161.6 s | 309.9 s | 2.95 GB |
| whole plane 100 / 50 m, tol 1e-2 | 8 threads | 0.7 / 2.6 s | 0.9 / 12.6 s | 1.7 / 15.2 s | 22 / 73 MB |
| sem2dpack h 200 m (graded mesh, 28696 elements) | 1 | | | 356 s | 122 MB |
| sem2dpack h 100 m (graded mesh, 51496 elements) | 1 | | | 1302.6 s | 215 MB |

Where the time goes in the half plane: the reflected-wave part of the dense tables. The direct part
alone builds in under 1 s at 100 m with 20 MB (whole plane); the half plane needs 18 s and 378 MB.
The window tolerance saves little there (50 m: 2.87 against 2.95 GB), because the reflected window
(-fd_hpdwn_win 1.5 times the image S time, here most of the 30 s) and the direct lags up to it
are kept for every pair. Shortening the reflected window saves little time and costs accuracy (100 m:
-fd_hpdwn_win 1.5 / 1.0 / 0.75 / 0.5: 25.3 / 23.3 / 21.6 / 17.4 s, top slip 10.22 / 10.36 / 10.52 /
10.82 m against 10.05 m with every lag).

BP3-FD 90 degrees, 100 m, to 190 yr (one event), 8 threads: run 389 s, of which phase 1 159 s
(history sums 149 s: dense products 122 s, their prefix moments 27 s) and about 230 s set-up
(mostly the table build). -fd_ctol 1e-7 / 1e-6 / 1e-5: lag data 492 / 424 / 350 MB, phase 159 / 154 /
132 s, results identical (mean slip 1.5088 m). The lag values are single precision already.
sem2dpack BP3 (h0 0.2 km, cycle branch) to 300 yr: 3898 s ("solver MPI time", one rank).

Interim conclusion on speed: in the whole plane the FD is fast (Toeplitz tables, FFT convolution).
In the half plane, single-core cost at equal accuracy is of the same order as sem2dpack's (100 m
every lag about 230 s on one core, by the ratio of the 8-thread times, against sem2dpack 200 m 356 s,
which is closer to its converged value); the reflected-wave tables are the reason, and they are
the target of any speed-up.

Series of 2026-12-21 (s2t; half plane, 15 km, 30 s, tol 1e-2; the other socket was loaded), wall s:

| element | 1 thread | 4 | 16 | 32 | whole plane (1 or 32 threads) | sem2dpack, one core |
|---|---|---|---|---|---|---|
| 200 m | 25.6 | 6.7 | 2.1 | 2.1 | 0.2 | 356 |
| 100 m | 157 | 40.9 | 13.3 | 9.6 | 1.3 | 1303 |
| 50 m | 1226 | 308 | 92 | 63 | 13.7 | 5040 |
| 25 m | - | - | 1074 | 674 | 112 (32) | - |

tol 1e-3 costs 10 to 20 percent more. Equal element size is not equal accuracy: sem2dpack has four node
intervals per element and is within 0.1 percent of its 100 m result at 200 m. The interim conclusion
above stands. Not done from the plan: MPI scaling, the cost-against-accuracy figure.
