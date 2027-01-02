# 2-D fully dynamic (FD) runs with rsf_solve: best practices

Started 2026-12-21 (last change 2026-12-24, night) from the 2-D validation (history/fd_2d_validation_plan.md, results in
history/fd_2d_validation.md, full record in fd_plan.md). For setting up the Cascadia QD-against-FD runs and
any other 2-D FD study. Numbers are from walter (AMD EPYC 7532, 64 cores); "verified" means against
sem2dpack (independent spectral-element code) unless stated.

## 1. Options (state of 2026-12-21, night)

| setting | recommendation | evidence |
|---|---|---|
| `-fd_hp_keep` | keep the default 1 in the half plane | without it -fd_tol 1e-3 gave up to 7 percent too much slip on dipping faults, and a BP3 event 20 yr off at 30 degrees |
| `-fd_tol` | default (1e-3 in-plane half plane; 1e-4 in-plane whole plane for curved faults and pairs that are not parallel, since 2026-12-22; 1e-2 elsewhere). With an older binary give 1e-4 for these | curved fault against Romanet and Ozawa (2021): slip 17 percent too large at 1e-2, 0.8 at 1e-4, 0.3 at 1e-5; with -fd_hp_keep, 1e-2, 1e-3, 1e-4 and 1e-6 give the same first event to 0.2 percent; antiplane converged at 1e-2 |
| `-fd_cfl` | in-plane give 0.52: slip-rate errors a third to three quarters smaller than at 0.5 where fronts are sharp (table in fd_2d_validation_matrix.md, assessment point 6), TPV12 1 to 2 points worse. Antiplane 0.5 (no difference). The default since 2026-12-25 (before: 0.5; to repeat older in-plane runs give -fd_cfl 0.5). Not below about 0.45 in-plane (0.25 and 0.125 are unstable). Use 0.46 to 0.54 as a perturbation to test how robust a sequence is (section 3) | exact expanding crack: slip error the same (0.2 to 0.5 percent at 100 m) from 0.42 to 0.58, slip-rate noise in-plane half as large at 0.5; ruptures with friction have 0.5 to 1 percent less slip at 0.5 (2 at the lower end), at 200 and 100 m |
| `-fd_xi` | default 0.25; 0.1 where the acceleration to rupture matters (about 10 to 60 percent more steps); 0.0625 or less for the time of a rupture with the slip law | exact test: 7 to 8 percent error at 0.01 to 0.03 m/s with 0.25, whatever the element size, 1.3 with 0.1, 0.4 with 0.05; BP3 event 1 changes by less than 0.05 percent, whole-plane in-plane events 1 and 2 (100 m) by less than 0.01 with 0.05, antiplane by 0.1 to 0.2; slip law from an imposed start, 60 degrees: rupture 0.13 s late with 0.25, final slip the same |
| `-fd_hpdwn_win` (reflected window) | default 1.5; 1.0 for cycles where time or memory matters, after one check against 1.5 | BP3 30 and 60 degrees: 15 to 30 percent faster phases, event 1 and 2 slip within 0.01 m, times within 0.003 yr; 0.5 fails (7 percent) |
| `-fd_hpdwn_q` (only with -fd_hp_method dwn, the independent check) | 16 to 32 for a check; the default 4 is not converged at shallow dips; the error is at late lags and falls slowly (tables against Cagniard-de Hoop: 6.7e-3 / 2.8e-3 / 1.1e-3 / 4e-5 at q 4 / 8 / 16 / 32) | 10 degrees to the surface: slip 6.661 / 6.584 / 6.592 m at q 4 / 8 / 16, Cagniard-de Hoop 6.583 |
| `-fd_tail` | default 1 | without it half-plane events 10 to 20 percent too small |
| `-fd_ctol` | default 1e-7; give it explicitly if you set -fd_tol (it follows 1e-5 times it) | 1e-7 to 1e-5 same BP3 events |
| `-calc_sigma_dot 1` | on for dipping faults, in QD and FD alike | BP3 eq. 15 |
| `-rtol` / `-ts_rk_type` | 1e-6 for BP1 / BP3; Cascadia needs 1e-5 and 3bs, else the QD part aborts | -rtol 1e-8 changes BP3 events 1 and 2 in the 5th digit |
| `-fd_vsw`, `-fd_vback`, `-vel_event` | 1e-3, 1e-4, 1e-3 m/s (defaults; -vel_event given) | BP3 afterslip agrees with sem2dpack to 1 to 2 percent |
| parallel layout, straight fault in a whole space or antiplane | 1 rank, 8 threads (OMP_NUM_THREADS=8); more ranks only repeat the same work | 240 km antiplane fault (Thomas et al., 2014, set-up), first phase at 100 m: 8 threads 55 s, 16 threads 65 s; before the 2026-12-22 speed-up 231 s on 10 ranks. Needs a binary built after that change |
| parallel layout, dipping or several faults in the half plane | MPI ranks with one thread each, from 32 on; OpenMP is as good at 16 | BP3 60 degrees: 16 threads 287 s, 16 ranks 318 s, 32 ranks 185 s |

## 2. Geometry and resolution

- 100 m elements give single ruptures (d0 0.4 m, stress drop of order 10 MPa) to 0.5 percent in slip (30 degrees normal: 1.2), and
  the first two BP3 events to about 1 percent; check h*/h (20) and Lambda0/h (3) with subduction2d/check_2d_resolution.py.
- What must be resolved depends on the question. Lambda0 = (9 pi / 32) mu' L / (b sigma), mu' = mu antiplane, mu / (1 - nu) in-plane:
  | question | cells in Lambda0 | source |
  |---|---|---|
  | does an event near its limit stop or run through | 4 are not enough, 8 are (one case) | BP3 30 degrees, event 2 from one and the same initial state (2026-12-24): 100 m stops at 5 km, 50 m and sem2dpack (h0 0.2 km, ngll 5) run to the surface; away from the limit 100 m gives the slip to 1 percent above 10 km, 3 at the bottom |
  | slip, stress drop, rupture time of one event | 3 (moving front, median: Day et al., 2005) | theirs; here slip of the first events to 1 to 5 percent at 2.8 to 3.4 cells (Thomas set-up) |
  | peak slip rate | more than 11 | Thomas set-up, first event: 15.7 / 21.0 / 25.8 m/s at 3.4 / 6.8 / 11.3 cells |
  | event statistics, share of ruptures crossing a barrier, FD | 22 or more; above an instability ratio (segment / h*) of about 40 perhaps never | Lambert and Lapusta (2021); one case here: with 22 cells rsf_solve and sem2dpack give the same sequence for 1000 yr (large events), with 11 it is left after the third event |
  | the same, QD | milder, the cohesive zone does not shrink | Lambert and Lapusta (2021) |
  | sequence of events, BP3 30 degrees | 2 (200 m): no two runs alike after event 1; 4 (100 m): event 2 right in four of five runs; 8 (50 m): one run so far | runs with steps 0.44 to 0.56 dx / cs (2026-12-24, fd_checks/ens_bp3) |
  | the same, Cascadia PD13 | 4.7 (500 m): events 1 to 3 alike in eight runs, later ones up to 250 yr apart, mean recurrence and slip within 2 and 4 percent (standard deviation over runs) | fd_checks/ens_cas |
  **Do not use cycle runs with fewer than 4 cells in Lambda0 for anything but tests of the program, and none for single events after the first.**
  Too few cells give plausible but artificial variety (extra small events, irregular large ones); so do too long time steps (Lapusta et al., 2000).
  The statistics agreeing between two element sizes or two initial states is not proof if both are too coarse.
- QD convergence does not show FD convergence: on the Cascadia sections QD is the same at 500 and 250 m to 0.2 percent, while FD recurrence and slip change by up to 15 percent, and the FD/QD
  ratios by up to 0.2. Repeat every FD cycle at half the element size, and read nothing into differences smaller than that change.
- After resampling a section compare it with the original: direction (strike) and sign of the initial shear stress per fault, length, nearly equal elements. Splays turned by
  180 degrees went unnoticed in PD06 and PD07 (coarsen_2d.py, 2026-12-22) until the size check of the marcher stopped a run; do not work around such checks, find the cause.
- Faults may dip as little as 10 degrees and reach the surface. Below that only with the top buried by half an element or more;
  5 degrees to the surface runs but is not confirmed and converges slowly.
- Give a rupture test a firm start (nucleation zone well above strength or longer than critical) where faults interact.

## 3. Comparing cycles

- **Agreement of two cell sizes at one time step is not convergence of an event.** BP3 30 degrees event 2: 0.97 m at 100 and at 50 m with the default step, 0.23 and 0.18 m at 50 m with 0.48 and 0.52.
- **Test the nucleation in QD, it costs minutes:** continue the state after an event without -fd_mode on the same elements, with 0.01 and 1 percent random noise on the start slip rates. BP3 90 degrees event 3, 50 m elements (Lb / h 9): onset 376 to
  391 yr, and with 0.01 percent noise 4 of 10 runs from one state give a slow transient instead of an earthquake. A tighter -rtol does not show this. (fd_checks/bp3_state/ev3_90, ev3_30: noise.py)
- **Do not test convergence by putting a state on split elements** when a creep front is under way: the interpolation is 0.3 MPa off at the front and moved later events by up to 14 yr on BP3 60 degrees, whatever the interpolation, while the runs without a break at 100 and 50 m agree to 0.1 yr. Restart on the same elements (exact to 0.01 yr); for another element size run from the start. (fd_checks/bp3_state/split_test.py)
- **Before reading anything into a sequence, a recurrence or an FD/QD ratio, repeat the run with two or three slightly different steps (-fd_cfl 0.46, 0.48, 0.52, 0.54) and give the spread over the runs.** One run is one draw:
  BP3 30 degrees at 200 m gave 102 yr at the default step and 93.4 +- 4.8 over eight others, so an FD/QD ratio of 1.35 that is 1.25. The spread within one run does not show this. A small change of the initial stress (0.001 to 0.2
  percent) tests less: its runs stay closer together (95.3 +- 3.1) and have no small events.
- A test of tables or tolerances needs a quantity that is not amplified: the first event from one and the same state, not the time of the third.
- Event-by-event agreement is only meaningful for the first events. In BP3 at 90 degrees, events 1 and
  2 agree between codes and resolutions; event 3 (after a long interseismic period following a small
  event 2) moves by tens of years with resolution in both codes (rsf_solve 100 / 50 m: 396 / 409 yr;
  sem2dpack h0 0.2 / 0.1 km: 368 / 392 yr). Compare later events statistically (recurrence interval,
  slip per event, their spread) and over several resolutions.
- Peak slip rate is the quantity most sensitive to the element size; do not compare it between runs of different
  resolution. Thomas et al. (2014) set-up, FD events 1 / 2: 14.4 / 19.2 m/s at 100 m, 18.2 / 25.5 m/s at 50 m (event 1 in the
  paper, 29 m: 27.3 m/s), while the slip changes by 1 / 5 percent (1.740 / 3.265 m and 1.753 / 3.427 m).
- Compare QD and FD, or two codes, with one event finder applied to all curves over long series (20 or more large
  events), and give the standard error. "Mean stress drop" depends on which events count as large, so state the threshold.
- Compare QD with QD first. If the QD runs of two codes differ, the set-up differs, and FD against FD says nothing about the
  FD code until that is found. In order: (1) mean stress against time before the first event (elasticity, loading, friction; not
  chaotic), (2) time, side and slip of the first event (initial state, nucleation, resolution), (3) loading rate and
  event statistics over 20 or more large events. Case: Thomas et al. (2014), history/fd_2d_validation.md.
- Test FD statistics separately from QD, at a second element size and from a second initial state, before reading anything into them.
- Check the reference data like a run: curves traced from a figure can hold pieces twice (Thomas et al., Figure 4: 2 of 20 large FD events, which made a systematic difference out of scatter). A stress history
  cannot jump back to its value before the event. Count events in both data sets by the same rule: joining ruptures within a day raised our share of patch crossings from 53 to 71 percent.
- Figures of one paper can come from different runs and codes. Identify each run by its first events (side, slip profile, loading curve; not chaotic) before comparing statistics with it.
- Spectral codes: ask for the length of the wave history. Windows of one period per mode (Lapusta et al., 2000) halve the peak slip rate of fast antiplane ruptures here (9.8 against 15.3 m/s) and change the
  sequence; windows of rc >= 100 (Lapusta and Liu, 2009) do not. The periodic copies count too: 480 km period, 160 km rupture: 2.3 percent more slip.
- A dynamic phase that does not end: put stations on the shallowest splay elements and compare the slip rate with the growth of slip, and the signs of stress and slip rate. If the rate flips from step to step and the stress is opposite
  to it, the friction solve sees a tensile normal stress (cascadia_2d_qd_fd.md, section 6: -sigma_floor was not applied there before 2026-12-24). Runs of older binaries with the warning "normal stress at the floor" are to be redone. -sigma_floor takes Pa (1e6, not 1); a value like 1 or 5 means no floor in practice, and the run becomes slow (steps of seconds) or looks normal. Check the value in the line "normal stress at the floor (-sigma_floor .. MPa)" of run.log before using a run.
- Compare two binaries with the same number of ranks and threads. The QD part differs in rounding between 8 and 12 ranks, and between ranks and threads; on PD13 at 500 m the first event then starts 3.5 s earlier or later,
  its peak slip rate changes by 0.5 percent, its slip by less than 1 mm of 29 m, and the second event comes up to 0.3 yr (of 857) apart. With equal ranks identical binaries give identical bytes. How far this grows over a
  long sequence of marginal events is not tested.
- Leave out the start-up when averaging: on the Cascadia sections FD takes two to four events to settle (first event up to twice as large, then a
  small one), QD one or two. Average the last events, and check that they are steady.
- State the initial state variable, not only stress and slip rate. A uniform slip rate turns a higher prestress into a higher
  state, a stronger fault: it moved the first event to the wrong side of the fault and by up to 5 yr.
- Repeating the fault every 480 km (240 km of friction, Vpl between, as Kaneko et al., 2010) instead of one fault with
  back-slip changes the mean stress before the first event by less than 0.01 MPa, but the first event
  comes 0.26 yr later and the second rupture slips 2.3 percent more (2026-12-23): use the copies when comparing with a periodic code at that level. Copies without sections
  sliding at Vpl between them are wrong: nothing loads the middle one.
- Use the same definitions on both sides: onset at max slip rate 1e-3 m/s; slip over the same
  interval (a record before onset at the same lead time on both sides); the same depth windows. Know
  each code's output spacing: sem2dpack writes nothing between the end of its dynamic phase and its
  next interseismic record (36 days later in BP3), and rsf_solve's all-cell series has no records
  inside an FD phase (use rsf_events.dat for onsets, fd_phase_*_slip.dat and station files inside a
  phase, fltst_*.dat for the postseismic period).

## 4. Cost

- Single vertical rupture, 15 km, 30 s, quiet machine: 100 m 177 / 30 / 13 s on 1 / 8 / 32 threads, 50 m 227 / 103 s on 8 / 32; memory
  0.39 / 2.9 GB; 25 m 22 GB. The half plane costs far more than the whole plane (one thread: about 100 times), and only it is threaded.
  In a dipping half plane 800 cells of 50 m (BP3) peak at 39 GB while the tables are built and use 6.5 GB after (2026-12-26): count the builds that run at the same time on one machine; four at once on 125 GB lost two runs without a message in the log.
- In cycles the history sums dominate, not the tables: PD13 at 250 m (2026-12-07) 570 s tables, 1032 s per phase, 758 s of it history.
- Halving the element size costs 7 to 10 times the time and memory.
- Dipping fault, one event with the year after it (BP3 60 degrees thrust, event 1, same state 3.2 h before it, `fd_checks/perf60`, maude, 2026-12-27). Slip rms (0 to 20 km, percent of the largest) and stress rms at 1 to 8 km, both 1 yr after, against sem2dpack with h0 0.133 km, and against our 25 m:

  | run | slip, stress (MPa) to sem2dpack 0.133 km | to ours 25 m | wall | core time | peak memory |
  |---|---|---|---|---|---|
  | ours 200 m, 1 / 8 threads | 2.44, 0.076 | 2.29, 0.068 | 8.3 / 1.2 min | 0.14 / 0.16 h | 0.84 GB |
  | ours 100 m, 1 / 8 threads | 0.57, 0.018 | 0.41, 0.011 | 66 / 9.5 min | 1.1 / 1.2 h | 5.9 GB |
  | ours 100 m, 8 / 16 ranks | the same | the same | 10.2 / 6.4 min | 1.4 / 1.7 h | up to 6.5 / 7.0 GB in all |
  | ours 50 m, 1 / 8 threads / 16 ranks | 0.22, 0.009 | 0.06, 0.002 | 693 / 109 / 61 min | 11.5 / 14.2 / 16.1 h | 38 / 38 / up to 47 GB in all |
  | ours 25 m, 12 threads (walter, shared) | 0.16, 0.008 | | 14.6 h | 171 h | 293 GB |
  | sem2dpack h0 0.8 km (nodes about 200 m), one core | 0.61, 0.063 | 0.76, 0.063 | 21 min | 0.35 h | 5.4 GB |
  | sem2dpack h0 0.4 km (100 m), one core | 0.28, 0.011 | 0.44, 0.017 | 47 min | 0.77 h | 9.3 GB |
  | sem2dpack h0 0.2 km (50 m), one core | 0.06, 0.001 | 0.21, 0.008 | 275 min | 4.5 h | 19 GB |

  The two codes approach each other: sem2dpack against ours at 25 m 0.76, 0.44, 0.21, 0.16 percent for h0 0.8, 0.4, 0.2, 0.133 km. Our 50 m run is within 0.06 percent and 0.002 MPa (1 to 8 km) of our 25 m run, so 50 m is enough here and 25 m (293 GB) is for reference only. Each code looks better against its own finest run. sem2dpack needs less core time at equal accuracy (at 0.2 to 0.3 percent about 18 times less against its own reference) and, at that level, also less wall time than ours on 8 threads or 16 ranks; it has no threads.
  At errors of 0.6 percent or more ours is the faster one to wait for with 8 or more cores. Threads and ranks cost the same at 8. Of the 109 min at 50 m the dynamic phase takes 76; the rest is mostly the tables, built once per run, so a cycle with many events pays them once.
  sem2dpack's cycle branch needs two patches and dtScale 0.3 on dipping faults (section 6, benchmarks/sem2dpack_bp3).
- Shallow dips and cycles against sem2dpack (2026-12-30/31; wall times on shared machines, walter, theo3 and donny, so good to some tens of percent only; sem2dpack always on one core; core time is wall times threads). Difference: slip rms in percent of the largest slip, against the run named.

  | case | run | difference | wall | core time |
  |---|---|---|---|---|
  | 10 degrees, one rupture, imposed start (aging10) | ours 100 m, 4 threads | 0.08 to ours 50 m | 13 min | 0.9 h |
  | | ours 50 m, 4 threads | reference | 2.1 h | 8.3 h |
  | | sem2dpack h0 0.4 km, across 2 | 0.74 to ours 50 m | 0.7 h | 0.7 h |
  | | sem2dpack h0 0.2 km, across 1 | 0.11 to ours 50 m | 3.7 h | 3.7 h |
  | 5 degrees, the same (aging05) | ours 100 m, 4 threads | 0.93 to ours 50 m | 11 min | 0.7 h |
  | | ours 50 m, 4 threads | reference | 1.8 h | 7.1 h |
  | | sem2dpack h0 0.4 / 0.2 km, across 2 | 0.64 / 0.62 to ours 50 m | 1.3 / 6.0 h | 1.3 / 6.0 h |
  | 15 degrees, event 2 with the year after it (state15) | ours 100 m, 4 threads | 0.68 to ours 25 m | 7.4 min | 0.5 h |
  | | ours 50 m, 8 threads | 0.32 to ours 25 m | 41 min | 5.5 h |
  | | ours 25 m, 18 threads | reference | 4.7 h | 84 h |
  | | sem2dpack h0 0.2 km, across 2 | 0.42 to ours 25 m | 17.6 h | 17.6 h |
  | 10 degrees, event 1 with the year after it (state10) | ours 100 / 50 m, 10 threads | 0.67 / reference | 3.6 / 34 min | 0.6 / 5.6 h |
  | | sem2dpack h0 0.2 km, across 2 | 1.1 to ours 50 m | 15.3 h | 15.3 h |
  | 60 degrees, slip law, cycle from the start (slipcyc) | ours 100 m, 5 threads, 480 yr, 3 events | 0.99, 0.35 (events 1, 2) to ours 25 m | 16 min | 1.3 h |
  | | ours 50 m, 12 threads, 480 yr, 4 events | 0.24, 0.11 | 2.5 h | 30 h |
  | | ours 25 m, 14 threads, 300 yr, 2 events | reference | 17.2 h | 240 h |
  | | sem2dpack h0 0.2 km, 270 yr, 2 events | 0.05, 0.16 | 21 h | 21 h |

  The references are mostly our own runs, which favours ours; at 10 and 15 degrees no finer sem2dpack run exists yet. Memory: ours 38 GB peak at 50 m, 210 to 290 GB at 25 m (800 and 1600 cells); sem2dpack 26 GB at 60 degrees, 57 GB at 10 degrees (h0 0.2 km, across 2), 76 GB across 1.
  Reading: (1) at 60 degrees, one event, sem2dpack needs less core time for the same error (table above); ours is quicker to wait for only at errors of about 0.6 percent. (2) At 10 and 15 degrees an event with the year after it is cheaper with ours in both wall and core time: sem2dpack's elements are flattened by sin(dip), so its time step shrinks and its mesh grows, while ours has the same number of cells at every dip. (3) At 25 m ours costs 80 h of core time and more and over 200 GB: for reference runs only. (4) sem2dpack has no threads; ours gains 6 to 7 times on 8 threads.
  Limits of size: PETSc with 32-bit indices stops sem2dpack above 2^31 entries of the factors (use -pc_factor_mat_solver_type mumps) and above about 8.6 million unknowns.
- Cascadia sections (ours only): PD06 evolving, 500 m (717 cells), 5000 yr, 9 events: 2.4 h on 9 ranks. PD13 with splays, 1 cm slip distance, 125 m: 2.8 to 4.8 h per event on 24 ranks, so 6000 yr take more than a day. No sem2dpack run of these sections exists.

## 5. Running checks on a shared machine

- The rules for checking a result, drawn from the mistakes made: fd_checking_rules.md.
- Give a long series a private copy of the program (run_2d_cascadia.sh and run_cascadia_cycles.sh take it as last argument).

- Count every job's threads before starting; on walter leave about 12 cores free.
- Do not pin OpenMP threads (OMP_PROC_BIND, OMP_PLACES, taskset) when other jobs run: bound threads
  cannot leave cores that unpinned jobs land on, and every barrier waits for the slowest thread.
- Log each run (command, threads, wall time) in the run directory's runs.txt.

## 6. Reference runs with sem2dpack

- Vertical faults: one-sided (antisymmetric) and two-sided models agree; dipping faults need the
  two-sided skewed mesh (sem_fsrup_dip.py, mk_bp3_dip_2s.py) with Courant min(0.5, 0.5 sin(dip)).
- Cycles on dipping faults (settings of the BP3 comparison of 2026-12-26, matrix points 13 and 14), all four needed or tested:
  - the closed-gap patch (01-closed-fault.patch, `opening=.false.`): without it the normal stress grows rough after event 1 and event 2 at 60 degrees comes 23 yr early;
  - `dtScale=0.3d0` in `&BC_DYNFLT_RSF`: with the default quasi-static step the deep creeping part is noisy at the grid scale at h0 0.2 and 0.1 km, and events move by years to decades; 0.15 gives the same event 1 as 0.3;
  - a delay between normal stress and strength (BC_DYNFLT_NOR kind 2, 0.02 s; 0.06 s changes event 2 by 0.3 yr), Kelvin-Voigt rows, Courant min(0.5, 0.5 sin(dip)); rsf_solve needs none of them in these cases;
  - a box of 1200 km: with 400 km the normal stress drifts by 1e-4 MPa per year, with opposite sign for thrust and normal faulting, which moves event 1 of the 60 degree normal fault by about 1 yr.
  - even spacing for at least 7.5 km on each side of the fault before the elements grow (argument Wy of mk_bp3_dip_2s.py). Elements that grow by 15 percent per row from the fault on return waves of about 1 km to it after 3 s: the stress rings
    by 0.1 to 0.5 MPa, the shallow fault slips 1 to 5 cm too far, and a finer h0 does not show it (validation matrix, point 16). Look at the stress for 3 to 7 s after the slip pulse.
  - for event 2 test a smaller step too: at Courant 0.5 sem2dpack slips 1.2 percent (rms) more than ours at 90 degrees, 0.56 and 0.17 percent at 0.25 and 0.125, and a finer h0 alone did not show it. Raise the damping factor eta by the ratio of the steps, else the damping changes with it (matrix, point 16). At 30 degrees the usual step is Courant 0.25 already; half of it takes the slip difference of event 2 from 3.8 to 2.6 percent. Check the step that was used in Flt05_time_sem2d.tab;
  - an event that stops below the surface needs more resolution than one that breaks through: 30 degrees thrust event 2 is converged to 0.2 percent in ours at 33 m, not in sem2dpack at h0 0.1 km (nodes about 25 m).
  The response patch (02) changes little (60 degrees: event 2 by 0.4 yr, event 3 by 1.1 yr).
- Box size, vertical antiplane fault: fixed sides leave the stress after an event too low, uniformly along the fault, falling with the box size squared: 0.123, 0.032, 0.008 MPa in boxes of 300, 600, 1200 km for 10 m mean slip on 240 km (matrix, point 9). A finer mesh does not show it;
  the stress against the exact statics of the code's own slip does (fd_checks/ev_thomas/statics.py).
- Damp the fault in antiplane runs too (one row of Kelvin-Voigt elements, eta 0.2 steps): without it sem2dpack's slip in the Thomas et al. event is 0.5 and 0.2 percent off at h0 0.5 and 0.25 km, with it 0.05 percent at both (matrix, point 9).
- Resolution tests of one event need the same start state at every element size (fd_checks/ev_ours/mk.py): two cycles with different element sizes reach the event in different states, and that can hide a trend (BP3 90 degrees, event 2: matrix, point 16).
- Before using any code as reference, plot its stress and slip rate along the whole fault between the events, the creeping part too, not only the event list; compare its normal stress with the exact statics of its own slip
  (fd_checks/bp3_state/s60/statics_sem.py), but not within the first minute of an event: the waves still passing make 0.3 MPa at 15 s.
- Kelvin-Voigt damping in sem2dpack is given in units of the global time step. If some elements of the mesh are narrower than those along the fault (between two faults of different dip), the step
  shrinks and with it the damping of the fault: scale the factor by the ratio of the steps (sem_fsrup_dip.py, last argument kv2). Refining does not show this error (it was the same at 200 and 100 m);
  the node-to-node noise of the normal stress and a run with one fault on the same mesh do.
- Comparing cycles of two codes: the time of an event after the first is no test, 0.01 MPa in the stress the event before left can move it by 10 to 20 yr (matrix, point 15). Compare one event from the same state shortly before it (hours at 90 degrees: neutral to 0.002 MPa),
  the stress it leaves at the same time after it (afterslip moves 0.1 MPa at 12 to 15 km between 0.9 and 1.0 yr), the slow phase (benchmarks/hbi_handover) and the slip for the time waited.
- Check sem2dpack's own convergence (two element sizes) before blaming rsf_solve: in BP3 its
  third event moved from 368 to 392 yr between h0 0.2 and 0.1 km (rsf_solve's also moves, section 3).

- Before comparing, check when a run was made against the last change of the code (fd_checks/validation/runs.txt): on 2026-12-23 a run from before a fix was taken as our reference.

- Which paths are checked against what: fd_2d_validation_matrix.md. In-plane cycles: benchmarks/cmp_inplane_sbi.py; SCEC dipping and branching ruptures: tpv_dip2d.py, tpv_branch2d.py (drivers fd_dynamic fsrup -fd_fsrup_case, branch).
- In-plane spectral codes need longer histories than antiplane ones (rc 400 with a taper, step 0.25 dx/cs): with rc 100 the nearly undamped Rayleigh-type modes grow and the run blows up.
- An event can be near the limit between stopping early and running through (BP3 30 degrees, event 2): then a 0.3 percent error in the kernels decides it. Test such events at several element sizes before interpreting them.

## 7. Open

- Independent check of dipping cycles beyond the first event at 60 degrees (which agrees), and at 30 degrees: published BP3-FD results.
- Non-parallel and joining faults against an independent code; dips below 10 degrees to the surface.
- The reflected tail beyond its window (normal stress set to its static value there).

## MPI runs can be killed from outside (2026-12-30)

A run that ends with `Assertion failed in file ... socksm.c at line 565` was stopped by MPICH, not by rsf_solve: every rank listens on a TCP port on all network addresses, also in a run on one machine, and stops the job when something connects and sends bytes it does not know.
Reproduced with a small test program by sending 80 bytes to such a port. What connected to the lost run (theo3, 02:17) is not known; a port scan would do it. `mpirun -iface lo` does not help, the ports are still open to all addresses. rsf_solve has no checkpoint, but a run can be continued from a record of rsf_series.bin between two events: tau, V and sigma of all elements as -rsf_ic_file and -rsf_sigma_file (done for BP3 by benchmarks/sem2dpack_bp3/mk_state_event.py; time and slip start again at zero, values in single precision). For the Cascadia sections there is no script for this yet.

## sem2dpack runs need a memory limit

The static factorization of sem2dpack (PETSc LU, one core) takes 25 to 60 GB for 100,000 to 210,000 spectral elements, but one mesh of 262,000 elements (10 degrees, 15 km fine zone, 2026-12-30) grew to 890 GB and nearly filled theo3. Start it with
`ulimit -v 130000000` (130 GB; fd_checks/close2d/sem.sh) and keep the mesh below about 200,000 elements.

## Recurrence times are a poor check
- Slip law (60 degrees thrust): 0.01 MPa of change in shear stress 1 yr after an event moves the next one by up to 17 yr of 98; aging law up to 1 yr of 85. At 10 and 15 degrees (aging) element sizes of 100 to 25 m, 0.02 to 0.1 MPa apart, give 73 to 109 yr. Compare slip and stress of single events from one state; quote recurrence only as a mean with its spread. (fd_2d_validation_matrix.md, close2d/slip_noise.py)

## Long runs (2027-01-02)

- Use `subduction2d/run_case.sh`, or give `-rsf_checkpoint_wall 1800` yourself: a restart is exact, but a dynamic phase cannot be interrupted, and the tables are built again at each start (1 h for 1900 elements on 24 ranks, 5 h for 3800 on 32).
- Save every 20th coseismic step only (`-rsf_series_stride 20`), full output for single events only (rsf_solve.md, "How much output").
- Run past the start-up before taking means: 12,000 to 15,000 yr for PD06, more than 6000 yr with splays.
- Cost at 24 ranks with splays: 125 m 3 to 5.5 h per event; 62.5 m 34 h on 32 ranks and 460 GB.
- To compare QD and FD for one event, start both from one state (`start_state.py`); to understand a sequence, let FD make its own history. The two gave different answers about the splays.
