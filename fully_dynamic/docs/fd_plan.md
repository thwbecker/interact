# Fully dynamic extension of `rsf_solve`: plan and status

Updated 2026-10-25. Section 0 is the current summary; sections 2 and 3
are the state of 2026-10-12 and are kept for the record; section 4 holds
the dated work notes (newest topics first within the 3-D block). Science
target: rupture jump probabilities across stepovers, comparing
quasi-dynamic (QD) and fully dynamic (FD) sequences on identical fault
systems. For how to resume the work see HANDOFF.md.

## 0. Status summary (2026-10-25)

### 0.1 What the code does

rsf_solve runs seismic-cycle simulations as QD between events and fully
dynamic (space-time boundary integral, inertia and waves) above a slip-rate
threshold (-fd_mode 1), handing stress, state, slip (and normal stress
where coupled) over in both directions. The QD path is untouched when
-fd_mode is not set (bit identity against the master is checked by the
harness, fully_dynamic/c_port/regress_rsf.sh, after every change).

| | 2-D (in-plane and antiplane) | 3-D (planar fault, squares) |
|---|---|---|
| geometry | one fault or parallel segments (stepovers), one plane strain or antiplane problem | one planar fault, strike or dip slip |
| friction | rate and state (aging law, regularized), slip weakening (tests) | the same |
| time scheme | second-order (Noda, Sato and Kurihara 2020) default, first order optional | the same |
| steps | variable substeps (powers of two to 64) with an exact coarse history | fixed fine steps; quasi-steady hand-back (-fd_back_eps) for speed; long steps experimental |
| normal-stress coupling | parallel segments | from the free surface (In plus the surface's dynamic part), with -calc_sigma_dot |
| free surface | antiplane: mirror (exact); in-plane: prototype only | vertical strike slip: mirror (exact for shear) plus optional opening layer (exact); any dip: full virtual surface |
| statics | interact's exact operators (Is, In) | the same, gated against the tables |

### 0.2 What it has been checked against

- 2-D: Kostrov and self-similar cracks (exact), TPV205-2D against Dunham,
  Harris-Day stepover cases, BP1-QD and BP1-FD against the SEAS
  submissions, bit identity of the C code with the Python prototype.
- Time scheme: on BP1-FD the second-order scheme converges 3 to 5 times
  faster than the first-order one; on BP5-FD at 1 km it matches Lambert's
  BICyclE arrivals to 0.1 s and peak slip rates to 2 percent at the same
  step; random-perturbation stability maps for both schemes in 2-D.
- 3-D kernels: Tada's quadrant formulas (slip along x1 and x2, opening)
  against an independent point-source quadrature (1e-8 to 1e-11), Kelvin
  statics, the plane-wave limits; C against Python at 600 points.
- 3-D free surface: mirror plus opening layer converges to Okada's half
  space (4.5e-4 at dx/4); the full virtual surface for buried dipping
  faults against Okada statically (1e-3 to 1e-4) and against the
  independent 2-D plane-strain prototype dynamically (0.3 to 0.6 percent
  in slip, identical rupture times, with and without normal-stress
  coupling, thrust and normal sense).
- SCEC TPV101 (whole space, aging law) at 100 m with the second-order
  scheme: arrivals within 0.08 to 0.13 s, final slip within 1 percent and
  peak slip rates within 2 percent of Dunham's MDSBI and 8 percent of
  Kaneko's SPECFEM3D; second-order convergence from 250 to 100 m. SCEC
  TPV10 (60 degree normal fault reaching the surface, full virtual surface)
  converging towards SPECFEM3D at 1 km and 500 m (final surface slip within
  2 percent at 500 m; arrivals and peaks need finer elements).
- BP4-QD and BP5 setups reproduce the published first-event timing once
  the participants' initial conditions are used (BP4) and the second-order
  scheme is on (BP5).

### 0.3 Findings worth remembering

1. The first-order scheme with end-of-step collocation is stable only
   near cS dt/dx = 0.5 in mode II; the second-order scheme is stable from
   0.4 to at least 2 (2-D). It is the default; the only measured drawback is
   a too-early triggering right at a stepover's jump threshold at coarse
   resolution (Harris-Day, 100 m), where the first-order scheme happened
   to be closer.
2. BP4-QD was 80 yr late against the published runs because the benchmark
   description's uniform pre-stress is not what the participants used
   (steady state at V_init, seed 0.001 m/s); with their setup it matches.
3. For BP5 (vertical strike slip, constant normal stress) the mirror's
   normal-traction error changes the first event by less than 0.5 percent:
   the mirror is adequate and 2 to 12 times cheaper than a surface.
4. The 3-D virtual surface has an unstable checkerboard mode for
   cS dt/hs between about 0.85 and 1.05 (a mixed-mode grid-scale mode that
   does not exist in 2-D; per-mode analysis reproduces the band; Peirce and
   Siebrits' "intermittent instabilities"); the code keeps the ratio at 2.
5. For a fault whose top edge lies in the surface, the full surface
   converges slowly at the trace: the top element's edge carries a
   singular field that only fault refinement removes (surface refinement,
   graded rows and a tied extension row above the surface do not); the
   mirror has no such edge. Buried dipping faults are fine.
6. Low-rank compression of the fault-surface tables after the along-strike
   FFT gains little (thin blocks); the surface is kept small instead
   (narrow strips, graded rows), 0.1 to 1.5 GB at 1 to 2 km.
7. The 3-D long-step (variable substep) solve settles on spurious fast
   solutions near arrested rupture edges with a damped Jacobi iteration;
   it needs a proper nonlinear solver before 3-D sequences become cheap.

### 0.4 Open items, in the order I would take them

1. Surface-breaking dipping faults: a fault-resolution study at the trace
   (quasi-2-D thrust with the top at the surface at 1 km, 500 m, 250 m
   against the 2-D prototype), then TPV10 when the SCEC data return.
2. A robust long-step solver in 3-D (Newton-Krylov with the FFT operator),
   then the coarse history, so sequences on dipping faults and BP5-FD
   sequences become affordable.
3. Stepover ensembles in 2-D and 3-D with the second-order scheme (the
   original goal; the WP6 work below predates the scheme change).
4. 2-D: non-parallel segments in the C code (bends, branches), slip law
   and flash heating; TPV101 station comparison when the data return.
5. Speed: the surface's outer iteration (2 to 12 times a mirror run),
   OpenMP over wavenumbers and lags.

## 1. Approach (settled)

Space-time boundary integral formulation with the static operators of
`rsf_solve` kept and a hereditary dynamic correction added:

    tau_i(t) = tau0 + loading + sum_j Ks[i,j] delta_j(t)
               + sum_{l=1}^{L} sum_j W[l][i,j] V_j(t - l dt) - eta V_i(t)

with W[l] = K[l] - Ks dt, K[l] the pre-integrated kernel for unit slip rate
during one step observed l steps later, and eta = mu/(2 beta) the exact
instantaneous term. Radiation damping is therefore not an approximation;
QD drops the W term. The same holds for normal tractions (Kn, Wn).

Consequences that shape everything else:
- Interseismic phases need no history (W times a slow V is negligible), so
  the existing adaptive QD integrator stays; FD runs only during events.
- In 2-D the correction decays algebraically, so a window L is needed; in
  3-D it is exactly zero once the S wave has crossed the pair.
- The first-lag operator K[1] couples neighbours reached by the P wave
  within one step and must be solved as a coupled (banded) system; a
  lagged or predictor-corrector treatment produces a first-order delay of
  the rupture front.

First target is 2-D plane strain (map view, mode II), because stepover
jumping is controlled by dynamic normal-stress change and the stopping
phase, neither of which exists in antiplane. Known bias: infinitely deep
faults; 2-D results are read as QD-versus-FD differences, not absolute
probabilities.

## 2. What exists and what it has been checked against (state of 2026-10-12, kept for the record)

Python prototype `fdkern` (its README has module-level detail). All items
below are covered by tests unless marked otherwise.

| component | status | checked against |
|---|---|---|
| in-plane segment kernels (closed form, Tada and Madariaga 2001 / Ando et al. 2007) | done | independent derivation from the 3-D Green's function, 4e-14 median; static dislocation limits; plane-wave identity |
| antiplane kernels | done | same route, 6e-15 |
| large-time series of the kernels (needed for the window) | done | closed form at moderate beta t / r |
| windowed W tables, Toeplitz/FFT for parallel pairs, history buffers | done | dense convolution; kinematic self-similar crack |
| fixed-step FD stepper, end-of-step collocation, exact banded K[1] solve | done | exact Kostrov/Broberg self-similar factors (mode II 0.9631/0.8651/0.7662 at v/beta 0.2/0.5/0.8, mode III 0.8257/0.7052; reproduced to 1e-3); independent spectral mode III solver |
| linear slip weakening, forced nucleation | done | SCEC TPV205-2D against Dunham MDSBI 6.25 m: arrivals within 1 to 3 steps at 100/50/25 m, final slip within 0.4 percent, rms slip 0.011 m at 25 m |
| rate-and-state (aging, regularized), banded Newton in log V, exact aging-law state update | done | SEAS BP1-QD and BP1-FD at 50 and 25 m (event times, slip per event, station histories; deep-station peak slip rate still resolution-limited) |
| normal-stress coupling across segments | done | static sign check; Harris and Day cases D and A: trigger delays and locations within 0.2 s and 0.4 km |
| adaptive QD integrator (DOP853 on slip and state) | done | consistency with FD at slow slip rates; periodic sequences |
| QD/FD hand-off both ways, history rebuilt from QD dense output | done | switch threshold 1e-3 versus 1e-2 m/s: 1 percent in slip |
| variable FD steps (k dt_min, k <= 64, from xi dc / Vmax, cumulative kernels) | done | k = 1 versus k = 2 on the self-similar crack; event cost about 2000 steps |
| FD versus QD sequence on one fault | done | recurrence +24 percent, slip +30 percent, peak slip rate x2.5, extent +9 percent, healing by stopping phases visible (compare_qd_fd.py); unchanged at 50 m |
| strong rate weakening (flash heating, slip law) | built | steady-state checks only; low-prestress setup not yet run |
| two-segment sequence driver with jump classification (run_step.py) | running | 1 km step, 2 km overlap, 100 m: QD and FD both give a delayed jump (segment 2 ruptures 28 d after segment 1 in QD, 16 d dilational and 6 d compressional in FD), no dynamic triggering |
| non-parallel segment pairs (dense tables) | not built | needed for branches, TPV14/15-2D |
| free surface, antiplane (image method on a doubled fault) | done | surface-breaking crack relaxes to the static half-space solution; BP1 |
| free surface, in-plane or 3-D | not built | needed for in-plane half-space problems and the 3-D stage |
| C implementation in rsf_solve | not started | WP7 |

Open discrepancy, documented rather than tuned: Harris and Day case A
(S = 0.49) runs near the P-wave speed in our model (2.7 s to 14 km against
their 3.35 s), insensitive to nucleation radius, forced speed and dx, and a
compressional 4 km step is triggered in ours but not in theirs. Their 250 m
grid is coarser than L_c (about 200 m) and they used artificial damping.
Andrews (1976b) or Dunham (2007) transition lengths would settle the speed
question; Hu et al. (2016) or Lozos et al. (2012) the stepover one.

## 3. Numerical choices in force (2026-10-12; superseded where section 0 says so)

- beta dt_min = dx / 2, end-of-step collocation (e_t = 1). This lies on
  the stability island of Tada and Madariaga (2001) for mode II and has
  shown no instability through supershear transitions. A systematic
  stability scan over (h_T, e_t) with rate-and-state friction has not been
  done.
- Window tolerance 1e-2 relative to the static interaction envelope
  mu dx^2 dt / (2 pi (1-nu) r^2); gives L of about 1.3 to 5 S-travel times
  across a pair depending on geometry. Tested on BP1-FD at 50 m: 1e-3
  (window three times longer) changes nothing to the printed precision
  over two events. A spot check on one stepover case with a dynamic jump
  remains worthwhile but is no longer a prerequisite.
- Switch to FD at 1e-3 m/s; return to QD after max V has stayed below
  1e-4 m/s for one full window.
- Resolution: cohesive zone resolved by at least 5 elements. For
  TPV5-like slip weakening that is 50 m; for the rate-and-state test fault
  (dc = 16 mm, b = 0.015, sigma = 50 MPa) 100 m.
- Cost (one core, Python): FD step dominated by the history convolution,
  O(L M) per pair. 30 km fault at 50 m, 12 s event: about 2 minutes; two
  28 km segments at 100 m: 1 minute per 12 s; rate-and-state event at
  N = 300: 30 to 40 s. Memory: tables 8 L M doubles per segment pair.

## 4. Plan

### WP6, stepover sequences: interim results (2026-10-16)
Two parallel 24 km segments, aging law, sigma 50 MPa, b - a = 0.005 on
the weakening parts, 2 km overlap, 100 m elements, QD and FD on identical
setups (run_step.py, sweeps step/step2/step3). Every sequence has the same
structure: segment 0 ruptures, segment 1 follows after a delay, a full
cycle passes (87 to 96 yr QD, 104 to 117 yr FD). With identical segments
the receiver is always within hours to weeks of failure when the source
ruptures, so the jump probability within a month is 1 in both modes and
the QD/FD difference is in the delay:
- 4 km margins (weakening patch 4 km from the step): delayed jumps of
  days to months at all widths 0.5 to 3 km; FD 1.5 to 2.5 times faster.
- 0.5 km margins, 0.5 km width: joint ruptures in both modes.
- 1 km width, dilational, margins 0.25 to 0.5 km: FD immediate (0.4 s
  after the source front reaches the step) or 10 to 30 min; QD 3 to 8 h.
  Immediate triggering occurs only in FD and only here; the case sits on
  the dynamic threshold (a threshold event flips between 0.4 s and 12 min
  at 50 m and with tol 1e-3, everything else reproduces).
- 1 km, margins 0.75 to 1 km: FD 0.5 to 5 h, QD 5 to 24 h. Compressional
  1 km: FD 1 to 3 h, QD 2 to 36 h.
- 1.5 km: FD 3 to 10 h / QD 30 to 40 h (dilational), FD 17 h to 6 d / QD
  2 to 43 d (compressional); 2 km: FD 2 to 3 d / QD 6 to 8 d and 12 to 14
  d / 27 to 30 d (margins 0.5 and 1 km).
- FD events carry about 25 percent more slip and 3 times the peak slip
  rate; dilational triggers faster than compressional throughout.
Design consequence: a probability needs variation of the receiver's
cycle phase at the time of the source event, which identical segments
cannot give. Next sweep: unequal segments (24 and 16 km, or different
a - b on the receiver) so that successive source events find the receiver
at different loading states; the jump probability within a window is then
the fraction of source events followed by a receiver rupture, per mode.

### WP6, C sweep with rsf_solve (2026-10-19, Thor's workstation)
run_step_fd.sh / summarize_rsf_step.py, two 24 km segments, 100 m, 2 km
overlap, 16 cycles per configuration, QD and FD on identical setups
(+W is the dilational side in interact's left-lateral convention):

| width, margin | QD delay | FD delay |
|---|---|---|
| 1.0 km, 0.5 km, dilational | 3 h (15/15) | 6 joint ruptures and 7 within 24 to 53 min |
| 1.0 km, 1.0 km, dilational | 21 h | 2 to 5 h |
| 1.0 km, 0.5 km, compressional | 2 to 36 h (median 21 h) | 2 to 3 h |
| 1.0 km, 1.0 km, compressional | 8 to 14 h | 43 min to 2 h |
| 1.5 km, 0.5 km, dilational | 31 h | 2 to 10 h (median 5 h) |
| 1.5 km, 1.0 km, dilational | 7 d | 2 d |
| 1.5 km, 0.5 km, compressional | 11 to 42 d (median 13 d) | 8 h to 6 d (median 3 d) |
| 1.5 km, 1.0 km, compressional | 7 to 15 d | 23 h to 15 d (median 42 h) |

Every source event is followed by a jump within a year in all 16
configurations and both modes (identical segments: the receiver is always
near failure). Inertia shortens the delay by 3 to 10 and lengthens the
recurrence by about 20 percent (102 to 115 yr against 87 to 97). New with
16 cycles: at 1 km width, 0.5 km margins, dilational, FD settles into a
two-cycle rhythm, segment 0 then segment 1 after 25 to 30 min in one
cycle, segment 1 nucleating and both rupturing in one dynamic phase in the
next; QD gives 3 h in every cycle. FD delays are also much less variable
than QD delays at the same configuration. The Python results (step2/step3)
are confirmed throughout.

Next sweep (to turn delays into a probability): unequal segments, so that
the receiver's cycle phase at the source event varies. Plan: segment 2 of
16 km (or b - a reduced on segment 2), both senses, widths 1 and 1.5 km,
margins 0.5 and 1 km, 30 cycles; report the fraction of source events
followed by a receiver rupture within one day and within one month, QD
against FD. Tooling in place: run_step_fd.sh W ov vs tend mode L2 dba2
(gen_step.py writes segments.txt; stations follow the segment centres),
summarize_rsf_step.py prints P(jump within 1 d) and within 30 d.

### WP6, unequal segments (2026-10-20, Thor's workstation) -- pinned
Second segment 16 km with b - a = 0.004 (first: 24 km, 0.005), 2 km
overlap, 2500 yr, run_step_fd.sh ... 2500 both 16 0.004. Fraction of source
events followed by a rupture of the other segment within 1 d / 30 d:

| width, margin, sense | QD | FD |
|---|---|---|
| 1.0, 0.5, dilational | 0.10 / 0.20 | 0.35 / 0.68 |
| 1.0, 1.0, dilational | 0.03 / 0.31 | 0.20 / 0.51 |
| 1.0, 0.5, compressional | 0.35 / 0.67 | 0.34 / 0.68 |
| 1.0, 1.0, compressional | 0.32 / 0.62 | 0.33 / 0.67 |
| 1.5, 0.5, dilational | 0.00 / 0.09 | 0.08 / 0.30 |
| 1.5, 1.0, dilational | 0.02 / 0.08 | 0.00 / 0.18 |
| 1.5, 0.5, compressional | 0.00 / 0.10 | 0.02 / 0.22 |
| 1.5, 1.0, compressional | 0.00 / 0.17 | 0.08 / 0.26 |

Caveats that limit the meaning of these fractions: most runs are limit
cycles (periods of about 176 to 300 yr with two or three source events per
period; 0.33 and 0.67 are 1/3 and 2/3 of one period), so the effective
sample is a few events, not 40 to 60; jumps in both directions are pooled;
partial re-ruptures within months are counted as source events. A
probability needs the periodicity broken (ensembles over initial
conditions, or along-strike heterogeneity) and per-direction counts. The
exploratory sweeps are paused here; these runs predate the history
alignment fix (fd_c_design.md section 13), whose effect on sequences is
0.1 to 0.2 percent in recurrence.

### WP6, stepover sequences (original plan)
1. Driver for two parallel segments under backslip loading with
   rate-and-state friction, built from cycle.py (run_step.py exists; its
   first QD sequence predates the clock fix and the state-update fix and
   is rerun first); runs at 100 m first.
2. Event bookkeeping: per event, moment per segment, rupture extent,
   peak slip rate, receiver prestress at source nucleation, time of
   receiver nucleation relative to source arrest, receiver stress series at
   the stopping-phase arrival.
3. Jump classification: dynamic (within wave travel plus a few seconds of
   source arrest), postseismic (hours to days), independent. The QD/FD
   difference is expected mostly in the first class.
4. Parameters: step width 0.5 to 5 km, overlap including gaps,
   extensional versus compressional sense, a/b contrast, optional
   velocity-strengthening arrest zones at segment ends. Paired QD/FD runs
   share loading and spin-up; compare events from the spun-up cycle.
5. Ensemble size: tens of events per configuration. At 100 m this is
   hours per configuration in Python; the C port (WP7) is needed for 50 m
   ensembles.
Deliverable: jump probability per class and sense versus step width, QD
and FD, with window and resolution sensitivities on a subset.

### WP5, external checks (in progress)
- Supershear transition length, against Andrews (1976b) and Dunham (2007).
  Andrews: linear slip weakening, forced nucleation at 0.5 beta (the same
  procedure as run_transition.py), grid 0.1 L_c(A) where L_c(A) =
  (8/pi) mu (lambda+mu)/(lambda+2mu) G/(tau_0 - tau_f)^2, which is twice the
  Griffith half-length used in our scripts; his Fig. 9 band at S = 0.75 is
  L_c(A)/L = 0.11 to 0.17, i.e. 6 to 9 L_c(A), with picks "uncertain by a
  factor of 2". Ours at S = 0.75, same nucleation, 38 elements per static
  cohesive zone: 6.0 to 6.4 L_c(A) by the breakdown front (slip reaching
  d0) and 9.2 L_c(A) by first slip (daughter-crack formation), inside his
  band. Dunham: Dugdale friction, static BCS crack plus 20 percent
  perturbation, 40 elements per cohesive zone; at S = 0.5 we get 25.8
  L_fric by the breakdown front against his points read as 18 to 22, and
  his linear-to-Dugdale ratio of about one third is consistent with our
  linear results. The "Andrews fit" quoted earlier from memory is not in
  either paper and is dropped.
- Resolution is the controlling issue for transition problems: with 8 to
  20 elements per cohesive zone the transition occurs 4 to 6 times too
  early (S = 0.75 linear: 1.0 to 1.5 L_c(A) at 8 elements against 6.4 at
  38; Dugdale S = 0.5: 6.4 L_fric at 20 against 25.8 at 40), and the
  insensitivity to dx seen between 100 and 50 m was only because both were
  far from converged. Rule adopted: at least 40 elements per (static)
  cohesive zone wherever supershear transition or near-threshold dynamic
  triggering matters; for slip, stress drop and arrival times (TPV205-2D)
  10 to 20 suffice. The rate-and-state sequence runs at 8 elements per
  cohesive zone should be checked at 50 m for the FD/QD differences.
- Consequence for Harris and Day case A: L_c about 200 m, so our 50 to 100
  m runs had 1 to 2 elements per cohesive zone and are not meaningful for
  the rupture speed or the 4 km compressional jump; their 250 m grid is in
  the same regime. The case must be rerun rescaled (larger d0 at fixed S
  and stress ratios) with 40 elements per cohesive zone. The earlier
  attribution to their grid and damping is withdrawn as unsupported either
  way.
- Transition detection: a slip-rate threshold marks the daughter-crack
  formation; the breakdown front (slip reaching d0) marks the instability.
  Both are now reported.
- Time stepping: CFL 0.25 at e_t = 1 is violently unstable in mode II
  (Tada and Madariaga's map); CFL 0.5 is stable with grid-scale slip-rate
  noise of 10 to 25 percent of the peak behind the front. The
  Peirce-Siebrits epsilon scheme (collocation at e_t dt, implemented as
  the `et` argument of System) halves that noise at e_t = 2 at the cost of
  a 0.5 to 0.7 percent bias in the self-similar crack factors (a time
  delay of order (e_t - 1) dt). Default stays e_t = 1; e_t = 2 is the
  option when noise matters. A systematic (h_T, e_t) scan with
  rate-and-state friction is still open.
- SEAS BP1-QD/FD: done at 50 m (sandbox) and 25 m (workstation, about 2.5
  h for the FD sequence). QD matches group 4 to 0.01 yr and 0.01 m at both
  resolutions; FD matches sem2dpack in event times (302.11 against 302.21
  yr for the second event at 25 m), recurrence and slip per event, and
  Jiang's 25 m SBIM in station peak slip rates at 2.5 and 7.5 km (within 3
  percent at 25 m). Converged with respect to element size: timing, slip,
  recurrence, station histories. Not converged: peak slip rate at the deep
  station (12.5 km, in the nucleation zone), 1.50 m/s at 25 m against 2.27
  (Jiang) and 2.39 (sem2dpack), moving by 18 percent per halving. A 12.5 m
  run would settle it but is not needed for the stepover work. A comparison
  with the rsf_solve BP1-QD output is still worth doing.
- Integration rule adopted from BP1: the aging-law state must be advanced
  with its exact solution over the step; explicit Heun steps produced early
  healing and 40 percent too little shallow slip. The same holds for the
  slip law (exponential relaxation, already in place).
- Enhanced weakening: to be added as strong rate weakening in the
  Noda-Dunham-Rice form (flash heating, slip law), which needs no extra
  state and is what Lambert and Lapusta use; thermal pressurization later.

### Performance options for the prototype (noted 2026-10-16, not started)
About 80 percent of an FD step is the history convolution, which streams
the whole W table (L x M complex, 280 MB at N = 800) once per step and is
memory-bound. Consequences:
- CPU threading buys at most a factor of 2 and is not worth doing;
  parallelism across configurations is already process-level.
- The worthwhile change is algorithmic: a uniformly partitioned FFT
  convolution over the lag axis (per Fourier mode) turns the O(L) work per
  step into O(log L) amortized, a factor of 20 to 50 at L of a few
  thousand, in Python or C alike. Compatible with the variable-step scheme
  because the history stays on the fine grid. Should be prototyped in
  Python before the C port adopts it.
- A GPU version is cheap: the convolution is an elementwise product and a
  reduction, which CuPy runs 20 to 50 times faster than one core, with
  the tables of a 25 m BP1 run (2.3 GB) fitting an 8 GB card. A backend
  switch (numpy or cupy) in shells.py and the stepper's matvecs would do
  it, QD phases staying on the CPU. Cannot be tested in the sandbox;
  would be delivered as a patch with a --gpu flag and a CPU/GPU identity
  test on the single-fault sequence.
Order if pursued: partitioned convolution first (reduces the work), then
the GPU switch for the remainder.

### WP8, 3-D (started 2026-10-21)
Decisions: rectangular (square) elements on planar faults, 2-D Toeplitz
tables and 2-D FFTs over the fault plane, otherwise the same scheme as in
2-D; full space first (TPV3, TPV101, BP4-FD), the free surface afterwards.

Kernels (prototype, fully_dynamic/):
- gen3d_point.py: point moment-tensor displacement (Aki and Richards eq.
  4.29) for a general moment function; Navier residual 3e-14, static
  Kelvin double couple 1e-15.
- tada_quad.py: stress response to a constant slip rate on a quadrantal
  fault, transcribed from Tada (2006, GJI 164, Appendix A, eqs A12-A23; slip
  along x2 by the x1 <-> x2 symmetry), and the square element as four
  quadrants. Checks (check_tada_quad.py and inline): early-time self term
  equals -mu/(2 cT) exactly; late-time slope equals the static stress from
  a Gauss quadrature of the Kelvin double couple to 9 digits (in-plane,
  off-element); response to a cubic slip history, computed by twice
  integrating the Tada ramp response, equals the quadrature of the
  point-source solution over the element to 1e-9 (off-plane and in-plane
  receivers; s31, s32, s11; after both waves and between P and S).
- The response becomes exactly static once the S wave from the farthest
  corner of an element has passed (Huygens), so W[l] vanishes beyond a
  finite, offset-dependent lag.

Marcher (fd3d.py): one planar fault, two slip components, vector slip
weakening with the exact local solve along the traction direction, the
first-lag operator on the 3 x 3 stencil (the P wave reaches the eight
neighbours within dt = 0.5 dx/cS, checked) solved by Jacobi iteration,
history by 2-D FFTs, end-of-step collocation.

SCEC TPV3 (run_tpv3.py; Day et al. 2005, whole space, 30 x 15 km, slip
weakening), station values (PI at 7.5 km along strike, PA at 6 km along
dip):

| dx | PI: V > 0.1 m/s | PI final slip | PA: V > 0.1 m/s | PA final slip |
|---|---|---|---|---|
| 500 m | 2.742 s | 3.177 m | 2.237 s | 2.123 m |
| 250 m | 2.851 s | 3.123 m | 2.670 s | 2.070 m |
| 150 m | 2.901 s | 3.125 m | 2.750 s | 2.061 m |
| Day et al. 2005, Fig. 7 (read off) | about 2.97 s | about 3.12 m | about 2.86 s | about 2.06 m |

Final slip agrees within 0.5 percent at 250 and 150 m. The rupture arrival
converges at first order towards the reference: extrapolating 250 and
150 m gives 2.976 s at PI and 2.87 s at PA. The stress peak at PI is
81.24 MPa (the static strength) at 2.97 s with a single-element station
at 200 m, as in the reference. (The 200 m run is not in the table: the
nucleation patch of 3 km is not a whole number of 200 m elements and came
out 2.8 km wide.) Run times on one core: 10 s at 500 m, 1 min at 250 m,
2 min at 200 m, 7 min at 150 m (single-precision tables). 100 m needs
about 4 GB of tables in this form; the C port with real-to-complex FFTs
and the symmetries of the square element will cut that by about 4.

SCEC TPV101 (fd3d_rs.py, run_tpv101.py; rate and state, aging law, whole
space; computational fault x in [-21, 21] km, y in [-6, 21] km, locked
beyond): vector rate-and-state friction with an exact local solve along the
traction direction, exact aging-law update, predictor-corrector in the
state, nucleation load as specified. Rupture times (bilinear in the
rupture-time field) along strike at y = 7.5 km and along dip at x = 0:

| dx | x = 3, 6, 9, 12, 15 km | y = 4.5, 3, 1.5, 0 km |
|---|---|---|
| 300 m | 2.30, 4.22, 6.43, 8.16, 9.55 s | 2.53, 4.07, 5.78, 7.04 s |
| 250 m | 2.26, 4.02, 5.88, 7.45, 8.79 s | 2.47, 3.81, 5.20, 6.37 s |

The rupture arrests in the transition layer along dip and strike, as it
should, but is far from converged at these resolutions (9 percent faster at
9 km from 300 to 250 m): the process zone is about 400 m, so this problem
needs 100 m or less, which is beyond the Python prototype in memory and
time. TPV101 is therefore a test for the C version. (A first run had the
along-dip half-width of the velocity-weakening region wrong, W instead of
W/2, and ruptured into the velocity-strengthening region; fixed.)

Fixed rake: TPV3 at 250 m with slip and friction restricted to the strike
component (FIXED_RAKE=1) gives the same station values to the printed
digits (PI 2.851 s, 3.122 m; PA 2.670 s, 2.070 m) as the vector version.
rsf_solve's quasi-dynamic state has one slip component per patch (fixed
rake), so the C port keeps that: one table (strike slip to strike
traction) instead of four, and vector slip stays a later extension of both
the QD and the FD parts (BP4 asks for both slip components).

C port, standalone part (2026-10-22): src/rsf_solve/fd3d.c, fd3d.h,
src/testing/rsf_solve/fd3d_test.c. Tada quadrant kernels, square-element
tables as 2-D Toeplitz kernels with 2-D FFTs built from the 1-D FFT (only
the Hermitian half of each spectrum stored; -DFD3D_SINGLE stores it in
single precision, about 1e-5 relative differences in slip-weakening runs),
the 3 x 3 first-lag stencil with a Jacobi solve converged to 1e-13, slip
weakening and rate and state (aging law), slip along a fixed direction.
Against the prototype (fixed rake, 500 m; both codes' Jacobi tolerance
tightened to 1e-13): TPV3 over 12 s to 4e-10 in slip and 2e-9 in slip rate,
TPV101 over 6 s to 6e-9 and 4e-8; both cases are in run_tests.sh.

TPV101 with the C code (fault x in [-19.5, 19.5] km, y in [-4.5, 19.5] km,
FD3D_SMALL=1; at 300 m the station values equal those on the larger fault):

| dx | arrival at (9, 7.5) km | arrival at (0, 3) km | slip at (0, 7.5) km at 12 s |
|---|---|---|---|
| 300 m | 6.32 s | 3.90 s | 6.98 m |
| 250 m | 5.81 s | 3.68 s | 7.24 m |
| 200 m | 5.51 s | 3.61 s | 7.25 m |
| 150 m (single precision) | 5.22 s | 3.40 s | 7.29 m |
| 100 m (Thor) | 5.02 s | 3.31 s | 7.34 m |

With 75 m (Thor: 4.94 s at (9, 7.5) km, 3.26 s at (0, 3) km, hypocentral
slip 7.36 m, peak slip rate 4.77 m/s) the arrivals converge at about first
order (exponents of about 1.3 and 1.0 from 150, 100, 75 m; an earlier fit
without 75 m suggested 2.2 and was wrong), consistent with the first-order
time scheme at fixed CFL. Extrapolated arrivals: about 4.74 s at (9, 7.5) km
and 3.12 s at (0, 3) km, so errors of about 0.19 and 0.14 s (4 percent) at
75 m; hypocentral slip is converged to about 0.3 percent, the peak slip rate
at (9, 7.5) km is still rising (3.96, 4.49, 4.77 m/s from 150 to 75 m). The comparison with other codes is open: the SCEC pages for TPV101
show cross-code summaries but no station time series we could download
(2026-10-22); to return to, e.g. by asking the benchmark organisers or
from published comparisons. Cost: 200 m 7 min, 150 m 13 min on one
core in this sandbox.

rsf_solve 3-D setup and static gate (2026-10-22): with all elements
3-D rectangles, -fd_mode builds the fd3d tables from the geometry (squares
of one size on one plane forming a complete grid, -full_space 1, slip along
strike or dip) and compares their static limit with the assembled Is: a
16 x 8 vertical strike-slip fault of 500 m squares agrees to 3e-10 outside
the 3 x 3 self neighbourhood, with the same sign convention as in 2-D
(Is = +Ks). src/testing/rsf_solve/test_fd3d_gate.sh is the check.
-fd_mode 1 refuses 3-D until the phases are connected.

BP4: the SEAS BP4 description specifies a quasi-dynamic problem
(radiation damping); there is no fully dynamic BP4 reference (Jiang et al.
2022 compare QD only). fully_dynamic/c_port/run_bp4_qd.sh now wraps the
repository's seas_bp_tests/bp4/make_bp4.py (velocity seed Vi = 0.03 m/s in
the nucleation square, state unchanged, as the published runs; the
description's 1.1 tau0 prestress bump nucleates slowly, near 200 yr) and
uses the 3bs integrator as seas_bp_tests/bp4/run_bp4.sh does (without it a
2 km run stopped in a rejection storm at 136 yr). With the prestress bump
(the first version of this script) the events came at 213, 337, 465, ... yr
at 1 km and 192, 353, 508, ... yr at 500 m: recurrence 123 to 128 and 154
to 160 yr, as in Jiang et al. Fig. 5, but shifted (their first large events
near 110 to 125 yr and 155 yr). Dense and H-matrix runs agree to 0.02 yr.
With the velocity seed alone the seeded event died within a minute
(fault-wide mean slip 0.013 m at 1 km, 0.017 m at 500 m) and the next
event came at 193 or 222 yr. The cause is the initial state: the
participants (Jiang et al. 2022, eqs 15-16 and Table 3) started from steady
state at Vinit everywhere (theta = L/Vinit, tau0 the local steady-state
stress with the local a) and seeded BP4 with Vi = 0.001 m/s (0.03 m/s is
BP5's value). With the description's uniform tau0 from amax the
velocity-weakening region starts about 6 MPa below its steady-state stress
and a full rupture would have a dynamic stress drop of only about 0.4 MPa,
so the seed cannot spread. make_bp4.py now defaults to the Jiang et al.
version (init_state = "steady", Vi = 0.001). Results (Thor, 2026-10-23):

| dx | events (yr) | recurrence |
|---|---|---|
| 1 km | 0.00, 117.77, 246.64, 372.32, 499.71, 627.49, 755.21, 882.95 | 125.7 to 128.9 yr |
| 500 m | 0.00, 151.40, 306.03, 460.58, 615.11, 769.65, 924.18 | 154.5 to 154.6 yr |

Jiang et al. (2022), Fig. 5: first spontaneous event at about 110 to
125 yr (1 km) and about 155 yr (500 m), recurrence about 130 and 155 yr.
BP4-QD with rsf_solve agrees with the published runs at both resolutions.

Remaining for M9: the C port (M9): square elements on one planar fault (grid detection
like fd_segments), the quadrant kernels (tada_quad.py) in C, 2-D Toeplitz
tables with 2-D FFTs built from the 1-D FFT, the 3 x 3 first-lag stencil,
the coarse history; the static gate against interact's 3-D full-space
operator; a standalone driver for TPV3 and TPV101 against this prototype
at roundoff, then TPV101 at 100 m against the SCEC reference series, then
BP4 with rsf_solve.

### Time accuracy: second-order marching (2026-10-24)

Why: the BP5-FD first event (half the time step moves arrivals by 0.5 s at
1 km) and TPV101 (arrivals converge at first order) showed that the
first-order time scheme limits accuracy.

Tried and rejected: collocation inside the step (Stepper with sys.et < 1,
e.g. 0.5, kept as an option). TPV205-2D against Dunham: arrivals converge,
but final slip is off by 0.16 to 0.20 m at every resolution and peak slip
rates grow with refinement (+82 percent at 25 m): the oscillatory
instability of interior collocation with piecewise-constant rates that
Tada and Madariaga (2001) mapped.

Adopted: the "NL" scheme of Noda, Sato and Kurihara (2020, Earth Planets
Space 72:76), their adaptation of Noda and Lapusta (2010) to space-domain
boundary integrals. The tables stay as they are; the history stores
midpoint slip rates V^(n-1/2) = (V^(n-1) + V^n)/2, the first lag uses the
end-of-step kernel without its instantaneous part (K1 + eta I), and the
radiation damping acts on the slip rate at the collocation time:
  tau^n = H + (K1 + eta I) (V^(n-1) + V^n)/2 - eta V^n,
slip advances with the trapezoid rule, the slip-weakening strength uses
the slip at t_n, the aging-law state the mean rate over the step. We solve
this implicitly (their corrector iterated to convergence). They report
second-order convergence (1.5 in some mode II cases) and stability for all
modes for 0.40 <= cS dt/dx <= 1.14, which includes our 0.5.
Prototype: Stepper.enable_nl() (fixed steps, k = 1, no normal coupling);
FD_NL=1 for run_tpv205.py and run_rs_rupture.py.

TPV205-2D (slip weakening) against Dunham, arrival (V > 0.1 m/s) / peak
slip rate / final slip:

| scheme | dx | st-045 | st-075 |
|---|---|---|---|
| current | 100 m | -18.8 ms / -4.3 % / -0.014 m | -35.7 ms / -6.6 % / -0.012 m |
| current | 50 m | -11.6 ms / -2.8 % / -0.009 m | -14.1 ms / -4.8 % / -0.006 m |
| NL | 100 m | +39.0 ms / +1.3 % / +0.003 m | +22.0 ms / -4.2 % / -0.003 m |
| NL | 50 m | +24.5 ms / +2.2 % / +0.003 m | +14.8 ms / -2.4 % / -0.001 m |
| NL | 25 m | +10.1 ms / +0.6 % / +0.002 m | +4.0 ms / -0.8 % / -0.0001 m |

With slip weakening the arrival error is not reduced at 100 and 50 m
(cohesive-zone resolution in space dominates), but slip and peak slip
rate are much better.

Rate-and-state rupture (run_rs_rupture.py: in-plane, 20 km, aging law,
a = 0.008, b = 0.012, L = 0.01 m, sigma 50 MPa, steady state at 1e-9 m/s
with an 8 MPa overstressed 2 km patch), against NL at 12.5 m (arrival
interpolated in log V):

| scheme | dx | x = 4 km | x = 7 km |
|---|---|---|---|
| current | 100 m | +18.7 ms / -7.7 % / +0.006 m | +33.7 ms / -16.2 % / +0.017 m |
| current | 50 m | +6.3 ms / -5.9 % / +0.002 m | +11.7 ms / -11.2 % / +0.007 m |
| current | 25 m | +1.9 ms / -3.6 % / -0.000 m | +3.8 ms / -6.6 % / +0.002 m |
| NL | 100 m | +13.1 ms / +3.5 % / +0.019 m | +26.3 ms / +9.2 % / +0.023 m |
| NL | 50 m | +2.7 ms / +1.0 % / +0.008 m | +7.4 ms / +1.7 % / +0.009 m |
| NL | 25 m | +0.6 ms / +0.3 % / +0.002 m | +1.6 ms / +0.7 % / +0.003 m |

NL arrivals and peak slip rates converge at about second order (peak
slip rate error at 25 m 0.3 to 0.7 percent against 3.6 to 6.6 percent);
the reference is itself NL, so its own error is not in these numbers.
C, 3-D (2026-10-24): fd3d.c with nl = 1 (rsf_solve -fd_nl 1; fd3d_test
with FD3D_NL=1). The 3 x 3 first-lag stencil carries half the neighbour
terms, the V_old half goes into the known part, the self coefficient
becomes kdiag/2 - eta/2 (kdiag includes the mirror self-image), the
history receives the step's midpoint rate and slip advances with it. The
mirror check against the explicit doubled fault holds in this scheme too
(4.6e-11, in run_tests.sh). First-order remains the default.

TPV3 (slip weakening, stations PI and PA; reference about 2.97 / 2.86 s,
3.12 / 2.06 m): at 250 m first order 2.851 / 2.670 s, second order
3.067 / 2.959 s; final slip 3.111 / 2.062 m (first order 3.122 / 2.070).
As in 2-D, slip weakening arrivals are limited by the cohesive zone in
space; at 500 m the second-order run is far off (3.54 / 3.61 s).

BP5-FD first event at 1 km, CFL 0.5, against Lambert (BICyclE, 1 km):

| station | Lambert | first order | first order, dt / 2 | second order |
|---|---|---|---|---|
| strk+00dp+00, V > 0.1 m/s | 16.74 s | 17.47 s | 16.96 s | 16.74 s |
| peak slip rate | 2.492 m/s | 2.262 | 2.407 | 2.492 |
| slip at 39 s | 6.690 m | 6.550 | 6.612 | 6.646 |
| strk+16dp+00, V > 0.1 m/s | 20.02 s | 20.64 s | 20.14 s | 19.92 s |
| peak slip rate | 4.072 m/s | 3.421 | 3.755 | 3.988 |
| slip at 39 s | 6.380 m | 6.217 | 6.331 | 6.419 |
| strk-24dp+10, peak slip rate | 1.147 m/s | 1.071 | 1.113 | 1.137 |
| slip at 39 s | 6.569 m | 6.614 | 6.636 | 6.657 |

The second-order scheme at the original step matches Lambert's arrivals
to 0.1 s or better and peak slip rates to 2 percent, better than the
first-order scheme at half the step, at the same cost per step.

Variable substeps (prototype, 2026-10-24): with a step of k substeps the
slip rate varies linearly from V_old to V across the step, substep j
carries (1 - w_j) V_old + w_j V with w_j = (j - 1/2)/k, and
tau = H + C_k V_old + B_k V with B_k = sum_l w(l) K[l] + (w(1) - 1) eta I,
C_k = sum_l (1 - w(l)) K[l] + (1 - w(1)) eta I, w(l) = (k - l + 1/2)/k.
Checks: for k = 1 these are the NL operators exactly; B_k + C_k equals the
first-order cumulative operator K_k to 6e-17 (constant rate). Rate-and-
state rupture at 50 m with k fixed during the whole rupture (a stress
test; the step selector uses k = 1 at high slip rate): the first-order
scheme blows up for k = 2 and 4, NL stays stable (slip error -0.036 m at
k = 2, -0.24 m at k = 4; peak slip rate within 4 percent).

Stability (stab_random.py, after Noda et al. 2020): traction-free in-plane
fault of 64 elements with random initial traction, growth rate of ||V||
for c_p t/dx from 160 to 320 (negative is stable):

| cS dt/dx | 0.3 | 0.4 | 0.5 | 0.7 | 1.0 | 1.5 | 2.0 |
|---|---|---|---|---|---|---|---|
| first order | +0.034 | +0.014 | -0.010 | +0.027 | +0.022 | +0.015 | +0.006 |
| NL | +0.032 | -0.002 | -0.010 | -0.001 | -0.009 | -0.003 | -0.010 |

The first-order scheme with end-of-step collocation is stable only near
our 0.5, an island in mode II (cf. Tada and Madariaga 2001); NL is stable
from 0.4 to at least 2.0, consistent with Noda et al. (0.40 to 1.14 in
their periodic setting). Our first-order runs were stable because they
sit on that island and because rate-and-state friction adds positive
instantaneous rate dependence.

C, 2-D (2026-10-24): fd_march.c with fd_state.nl = 1 (rsf_solve -fd_nl 1,
fd_dynamic with FD_NL=1). fd_sys_ops_nl builds B_k and C_k (band storage
for B_k, dense C_k), fd_sys_push_lin pushes the k substep midpoint rates
from the spatial FFTs of V_old and V (two FFTs per source and step),
fd_step_slipweak and fd_step_rsf branch to the NL variants. TPV205 at
100 m equals the prototype's NL run to 1e-10 in slip and 2e-10 in slip
rate (ref_tpv205_nl_dx100.txt, in run_tests.sh).
Not yet: the coarse history (an NL step suspends it, so slow phases cost
more: the sequence test's phases take 1.8 times the wall time), and
normal-stress coupling (refused with a message; needed for the stepover
work).
Sequence test (test_fd_sequence.sh setup, 100 m, variable substeps):
first order / NL phase 1 2018 / 2019 steps, peak slip rate 2.473 / 2.828
m/s, mean slip 0.9836 / 0.9899 m, recurrence 82.23 / 82.58 yr. The higher
peak slip rate is in line with the TPV205, rate-and-state rupture and
BP5-FD comparisons, where the first-order scheme underestimates it.

Coarse history for NL (2026-10-25): with a rate linear within each
aligned block of Kc substeps, the block's contribution is
A[j] s_1 + (B[j] - w_1 A[j]) (s_Kc - s_1) Kc/(Kc - 1), with the first and
last slices s_1, s_Kc of the block, w_1 = 1/(2 Kc), and the first moments
B[j] = sum_l W[l] ((j+1) Kc - l + 1/2)/Kc built next to A[j]
(fd_sys_set_coarse). On the sequence test the NL run with the coarse sum
equals the run with FD_COARSE_OFF=1 to all printed digits (phase times,
steps, peak slip rates, slip) and takes the first-order wall time again
(5.8 s against 11.5 s per phase).

Normal-stress coupling in NL (2026-10-25): sigma = sigma0 + nsign (Hn +
Cn V_old + Bn V) in both step functions; the refusal in rsf_solve is gone.
Harris and Day case D, W = +500 m (fd_dynamic hd, FD_NL=1), maximum final
slip on segment 2:

| dx | first order | NL |
|---|---|---|
| 100 m | 0.249 m | 1.244 m |
| 50 m | 0.234 m | 0.567 m |
| 25 m | 0.231 m | 0.293 m |

Both converge to an aborted jump (about 0.23 m), but NL at 100 m and 50 m
produces a sustained rupture on segment 2 that is not there at 25 m; the
first-order scheme is already within 8 percent at 100 m for this
quantity. Without normal coupling (FD_NOCOUP=1) both give no jump. The
traces agree until segment 2 starts slipping; the normal stress shows no
oscillation. Whether this is a remaining error in the NL normal coupling
or a genuine resolution sensitivity of near-threshold triggering is open;
it matters directly for the jump statistics. Until it is understood NL is
not the default, and stepover runs should use the first-order scheme or
check both.

NL normal coupling, checks (2026-10-25):
- Operators: Bn + Cn equals the first-order normal operator to 1e-16
  (k = 1 and 4), as B + C does for shear.
- Prototype: Stepper.enable_nl() now includes normal coupling
  (sigma = sigma0 - (Hn + Cn V_old + Bn V)); dump_hd.py takes FD_NL=1. The
  C run equals the prototype on Harris-Day W = 500 m at 100 m to 5e-11 in
  slip and 2e-10 in slip rate (ref_hd_nl_W500_dx100.txt, in run_tests.sh),
  so the over-triggering at 100 and 50 m is a property of the scheme as
  formulated, not an implementation error in C.
- W = -500 m (the other sense, a sustained jump in both schemes): maximum
  slip on segment 2 1.365 / 1.327 m (first order / NL) at 100 m,
  1.381 / 1.364 m at 50 m; the schemes agree.
- W = +500 m at 12.5 m does not fit in the sandbox (tables of several GB);
  to run on a workstation:
  fd_dynamic hd 500 12.5 and FD_NL=1 fd_dynamic hd 500 12.5.
Reading: in this near-threshold case (segment 2 nucleates or not) NL
needs finer elements than the first-order scheme to give the converged
answer; where a jump clearly happens or clearly does not, the schemes
agree. For jump statistics, resolution checks are needed with either
scheme; NL stays opt-in.

Harris-Day W = +500 m, maximum final slip on segment 2 (12.5 m: Thor):

| dx | first order | NL |
|---|---|---|
| 100 m | 0.249 m | 1.244 m |
| 50 m | 0.234 m | 0.567 m |
| 25 m | 0.231 m | 0.293 m |
| 12.5 m | 0.226 m | 0.225 m |

The converged answer is an aborted jump (about 0.225 m). The first-order
scheme is within 11 percent at 100 m; NL gives the wrong qualitative
answer at 100 and 50 m and converges only at 12.5 m. For near-threshold
triggering at the resolutions used for sequences, the first-order scheme
is the safer choice.

BP1-FD at 50 m (2026-10-25), switch times of the dynamic phases, fault-wide
peak slip rate and mean slip per event; first order at 25 m from Thor's
earlier run; group 5 is the densest SEAS FD submission in ref/
(onset at 7.5 km):

| | event 2 | event 3 | peak slip rate, events 1-3 | mean slip, events 1-3 |
|---|---|---|---|---|
| first order, 50 m | 301.69 yr | 420.48 yr | 12.54, 10.81, 11.69 m/s | 1.561, 1.303, 1.461 m |
| first order, 25 m | 302.08 yr | 420.86 yr | 14.17, 12.04, 13.01 m/s | |
| NL, 50 m | 302.55 yr | 421.42 yr | 15.68, 13.13, 14.28 m/s | 1.565, 1.316, 1.464 m |
| group 5 | 302.21 yr | 420.93 yr | | |

Extrapolating the first-order runs at first order (50 and 25 m) gives
about 302.47 and 421.24 yr and peak slip rates of about 15.8, 13.3 and
14.3 m/s: NL at 50 m sits at that limit. Peak slip rates at the stations
(2.5, 7.5, 12.5 km), events 1-3:

| | event 1 | event 2 | event 3 |
|---|---|---|---|
| first order, 50 m | 4.08, 3.30, 1.43 | 2.89, 2.58, 1.18 | 3.51, 3.38, 1.32 |
| NL, 50 m | 4.91, 3.88, 2.07 | 3.62, 2.84, 1.75 | 4.28, 3.99, 1.90 |
| group 5 | 6.08, 4.50, 2.39 | 4.25, 3.41, 2.09 | 4.83, 4.41, 2.24 |

NL is closer to group 5 in all nine values. Wall time per phase in the
sandbox: 38 to 44 s (NL) against 31 to 35 s (first order).

Summary of the two schemes: NL gives smooth quantities (event times,
peak slip rates, arrivals) at about the accuracy of the first-order
scheme at half the element size or better (BP1-FD, BP5-FD, TPV205,
rate-and-state rupture), but at coarse resolution it can mispredict
near-threshold triggering (Harris-Day W = +500 m), where the first-order
scheme is robust. Default stays first order; -fd_nl 1 with resolution
checks for rupture-front details.

BP1-FD with NL at 25 m (Thor): switch times 196.364, 302.628, 421.568 yr,
peak slip rates 16.24, 13.58, 14.73 m/s, mean slip 1.566, 1.316, 1.465 m;
from 50 to 25 m NL changes event times by +0.08 and +0.14 yr and peak slip
rates by 3.2 to 3.6 percent, against +0.39 and +0.38 yr and 11 to 13
percent for the first-order scheme. Wall time 300 to 340 s per phase,
about 25 percent more than first order.

Harris-Day sweep (2026-10-25, tend 10 s instead of 8 s; maximum slip on
segment 2 and triggering time, first V > 0.1 m/s on segment 2):

| W | dx | first order | NL |
|---|---|---|---|
| +200 m | 100 / 50 m | 2.219 m, 5.48 s / 2.231 m, 5.45 s | 2.176 m, 5.60 s / 2.205 m, 5.51 s |
| +300 m | 100 / 50 m | 2.101 m, 5.51 s / 2.109 m, 5.46 s | 2.059 m, 5.61 s / 2.087 m, 5.52 s |
| +400 m | 100 / 50 m | 2.006 m, 5.66 s / 2.017 m, 5.70 s | 1.960 m, 5.63 s / 1.987 m, 5.54 s |
| +500 m | 100 / 50 m | 1.423 m, 7.72 s / 1.407 m, 7.73 s | 1.877 m, 5.99 s / 1.600 m, 7.26 s |
| +700, +1000 m | 100 / 50 m | no jump | no jump |
| -500 m | 100 / 50 m | 1.974 m, 5.85 s / 1.980 m, 5.79 s | 1.958 m, 5.93 s / 1.966 m, 5.83 s |
| -1000 to -2500 m | 100 / 50 m | no jump | no jump |

Correction of the earlier reading: at W = +500 m both schemes jump; the
8 s runs ended just as the delayed first-order jump started (7.7 s), so
"0.23 m, aborted" was an artefact of the window. The schemes agree on jump
or no jump at every width and both resolutions; they differ in the delay
near the threshold, where NL at 100 m triggers 1.7 s early (6.0 against
about 7.7 s) and at 50 m 0.5 s early, while the first-order delay is
already stable at 100 m. Away from the threshold the triggering times
change by 0.03 to 0.10 s from 100 to 50 m in both schemes.

Default (2026-10-25): -fd_nl 1. NL is more accurate for event times, peak
slip rates and arrivals in every benchmark; the only measured
disadvantage is the near-threshold triggering delay at coarse
resolution, which needs a resolution check with either scheme.
test_fd_sequence.sh passes -fd_nl 0 to keep its comparison with the
first-order prototype run; the reference numbers in run_bp1_fd.sh are
first-order values.

### 3-D phases: speed (2026-10-26)

Variable substeps in 3-D (fd3d_step_k, -fd_kmax3 1, experimental): steps of
k = 2..64 fine substeps for both time schemes; known part for a step of k
substeps, operators B_k, C_k (or K_k) in the half spectrum with their self
coefficients, the history receives k slices per step (linear in time for
NL). The long-step operator reaches far beyond the 3 x 3 stencil, so the
implicit solve iterates (damped Jacobi, each sweep applies the operator by
FFT and solves locally with the self coefficient); a step that does not
converge or whose peak slip rate more than doubles is rejected and retried
with half the substeps. The step selector adds two 3-D limits to the 2-D
slip-distance criterion: at most 10 percent relative change of the peak
slip rate per step (from the previous step), and at most a doubling of k
per step. Check: forcing k = 1 through the iterative path reproduces the
stencil path on TPV101 (6 s) to the output precision (1e-5 m).
Result on the BP5-FD first event at 2 km: without the rejection test the
run took 475 instead of 12,607 steps (30 s instead of 360 s) with
identical arrivals, peak slip rates within 1.5 percent and slip at 60 s to
1e-4 m, but one long step in the afterslip produced a spurious solution
(0.46 m of slip at the hypocentral station, negative shear stress); with
the rejection test the iteration fails for k >= 2 near the arrested
rupture edge (cells near x2 = 27-29 km, 5 km depth: the damped iteration
settles on a spurious fast solution even at peak slip rates of 5e-4 m/s),
so the run falls back to single steps. Not usable yet; open: a robust
solver for the long-step system (Newton-Krylov with the FFT operator, or
an implicit near field with an explicit far field), and the coarse
history in 3-D.

Quasi-steady hand-back in 3-D (-fd_back_eps, as in 2-D): BP5-FD first
event at 2 km, -fd_back_eps 0.05 against the full phase (both NL): phase
806 s instead of 3639 s, wall 91 s instead of 399 s; slip at the stations
480 and 640 afterwards (from the QD continuation) 6.8625 / 6.8626,
6.8896 / 6.8898, 6.9173 / 6.9172 m and 6.5957 / 6.5958, 6.6135 / 6.6138,
6.6331 / 6.6333 m at 5000, 10000 and 20000 s. This is the speed-up to use
in 3-D for now.
The 3-D phase files fd_phase_<n>_st<i>.dat now have a fifth column, the
number of substeps of the step, and the phase summary lists how many steps
used each k and how many were retried.

### Free surface for dipping faults (started 2026-10-26)

Literature: Ando (2016, GJI 207, FDP=H) reviews the options (mirror image
for vertical strike-slip faults; numerically integrated half-space Green's
functions, Zhang and Chen 2006; a virtual traction-free fault representing
the ground surface, Ando and Okuyama 2010). Hok and Fukuyama (2011, GJI
184) give the method in detail: surface elements carry three displacement
components, zero traction in all components, the same kernels as the
fault; validated against Okada (static) and a discrete-wavenumber code
(waveforms); surface elements finer than the fault elements near the
fault (0.5 against 1 km in the static test); a surface patch about 2.5
times the fault length, graded; a growing checkerboard oscillation on the
surface elements, which they suppressed with an ad hoc spatial filter.
Plan: static part from interact's exact half-space operator, the virtual
surface for the dynamic correction only; second-order marching (stable in
our traction-free test, cS dt/dx 0.4 to 2) in the hope of avoiding the
filter; first in 2-D in-plane (dipping fault plus surface line), then 3-D.

Step 1 (2026-10-26): opening kernels for 2-D in-plane. gen_inplane_open.py
generates the point opening source from the same Green's function as the
shear source (moment density m_xx = lambda t, m_yy = (lambda + 2 mu) t);
inplane_open.py integrates it over a segment with the complement identity
on the segment (whole-line integral = plane P wave). test_inplane_open.py:
early-time self term equals the plane P wave (sxx = -lambda/(2 alpha),
syy = -rho alpha/2) to 1e-9; static limit against Crouch and Starfield's
constant displacement discontinuity to 2e-5 at four receivers (their
D = u(-) - u(+) is the opposite convention; the existing shear kernel
shows the same overall sign relation to 1e-9).
Step 2 (2026-10-26), static test of the virtual surface in 2-D
(fs_static2d.py): a fault of 10 km (20 elements of 500 m) dipping 30 or 60
degrees, plus a traction-free surface line of displacement discontinuities
(shear and opening) in a full plane, against the exact half-plane solution
(interact's tdd_coeff, Crouch and Starfield, built as a shared library;
the full-plane conventions agree to 1e-16). Relative error of the fault's
static traction operator (shear and normal):

| fault top | surface half-length | h_s = 1000 m | 500 m | 250 m | 125 m |
|---|---|---|---|---|---|
| 1 km | 10 km | 1.6e-3 | 8.6e-4 | 8.7e-4 | |
| 1 km | 20 km | 1.4e-3 | 2.6e-4 | 2.6e-4 | |
| 1 km | 40 km | 1.4e-3 | 6.8e-5 | 6.8e-5 | |
| 0.25 km | 10-40 km | 4.3e-2 | 2.6e-2 | 0.8e-3 to 1.3e-3 | |
| 0 (30 deg) | 20 km | | 1.5e-1 | 4.2e-2 | 6.4e-3 |
| 0 (60 deg) | 20 km | | 3.8e-2 | 5.3e-3 | |

(no surface at all: 1.7e-2, 5.7e-2, 1.3e-1, 9.7e-2 for the four fault
geometries). Rules: surface elements no larger than the depth of the fault
top (else no better than no surface); for faults that reach the surface,
surface elements much finer than the fault elements near the trace (a
quarter of the fault element for below 1 percent); a surface half-length
of two fault lengths gives about 1e-4. One degenerate case (60 degrees,
125 m) evaluates a receiver exactly on an element end and returns NaN: the
junction of fault trace and surface needs staggered element positions.
This matches Hok and Fukuyama's need for fine surface elements near the
fault and suggests a refined strip along the trace with a coarser outer
surface, as separate segments with their own tables.
Next: dense tables for non-parallel segment pairs with shear and opening
sources, a "surface" segment type (zero traction in both components), and
the dynamic test against the exact half-plane static limit and the mirror
image (vertical fault) before a dipping fault.

### Free surface, step 3: dynamics in 2-D (2026-10-27)

densesys.py: a dense fault-plus-surface system for the prototype (no
Toeplitz structure; a few hundred unknowns): fault elements with one slip
component, surface elements with slip and (in-plane) opening and zero
shear and normal traction; tables W[l] = K[l] - Ks dt for every pair
(opening sources by quadrature, cached by relative position), both time
schemes (instantaneous coefficients mu/(2 cS) for shear, rho cP/2 for
opening), the surface eliminated at each step (Schur complement), slip
weakening with normal-stress coupling on the fault, or prescribed fault
slip rates. test_fs_dyn2d.py runs the checks below (quick version about 2
min: python3 test_fs_dyn2d.py).
Fixes found by the tests: the opening kernel cancelled catastrophically
when a front crossed a segment end exactly at a sample time (spikes of
1e13 in the tables); tables now use the mean of the values at t -+ 1e-4 dt
(segment_ramp_stress_open(tshift=...)). The closed-form static opening
field has a removable 0/0 for receivers on the normal through an element
end; fs_static2d.stress_global averages over a tiny offset there.

1. Antiplane, vertical fault reaching the surface, prescribed rupture
   running up from the bottom at 0.8 cS, against the exact image solution:
   maximum fault traction error over 4 s 3.1e-3, 2.1e-3, 8.9e-4 for
   surface elements of 250, 125, 62.5 m (surface +-8 km); 9.3e-3 with
   +-4 km (edge reflections); stable over 8 s.
2. In-plane, buried 30 degree fault (top 500 m), prescribed slip for 1 s:
   before the surface reflection arrives the fault traction equals the
   full-space one to roundoff; at 8 s it is within 3.2e-3 (surface +-6 km)
   or 1.9e-3 (+-12 km) of the exact half-plane static traction of the
   final slip (full space: 7.8e-2). The first-order scheme blows up on the
   surface elements (surface slip rates of 1e4), the instability Hok and
   Fukuyama suppressed with a filter; NL stays stable without one.
3. Spontaneous rupture (slip weakening, normal coupling), 6 km fault
   dipping 30 degrees, top at 400 m:
   - thrust without / with surface: slip at the top 0.42 / 0.92 m, mid
     fault 1.32 / 2.18 m, arrival at the top 3.12 / 2.71 s, peak slip rate
     2.9 / 6.9 m/s; normal sense with surface: 0.42 / 1.57 m, 3.58 s,
     2.2 m/s (the full space is the same for both senses): the expected
     thrust-normal asymmetry of free-surface effects (Oglesby et al. 1998);
   - normal sense, 200 against 100 m elements: final slip within 0.086 m
     of 1.58 m (fine result averaged onto the coarse elements), arrival at
     the top 3.58 against 3.75 s.
4. Thrust reaching the surface (3 km, 200 m fault elements): blew up at
   first, for two reasons now fixed in the test setup: the time step was
   set by the finer surface elements, which put the fault elements at
   cS dt/dx = 0.125 to 0.25, below NL's stability range (0.4 to 2), and a
   surface collocation point sat on the fault tip. With dt from the fault
   elements (surface elements then at 0.5 hf/hs, 1 for hs = hf/2 and 2
   for hf/4, inside the range) and the trace on a surface element
   boundary: stable; slip at the trace 2.38 / 2.25 m for hs = 100 / 50 m;
   with 100 m fault elements (hs 50 m) final slip within 0.089 m of
   2.25 m, arrival at the top 1.27 against 1.33 s, peak slip rate 14 /
   19 m/s.
Rules so far: NL (no filter needed); time step from the fault elements;
surface elements between a quarter and a half of the fault element size
near the trace; the fault trace on a surface element boundary.
Next: the design for the C code and 3-D (a refined strip along the trace
plus a coarser outer surface, cross-plane tables, statics from interact's
exact half-space operator).

### Free surface in 3-D: design (2026-10-27)

Structure. Fault and surface are planes that share the strike direction
(x1), so every coupling is translation invariant along strike: tables are
Toeplitz along strike (1-D FFT, half spectrum) for all pairs, and Toeplitz
in the second direction only within a uniform grid (fault-fault, 2-D FFT as
now). Across strike the surface needs non-uniform rows (a fine strip along
the trace, coarser outside: the 2-D rules, h_s a quarter to a half of h_f
near the trace, a patch of about two fault widths either side), so
surface-surface and fault-surface couplings are dense in (fault row,
surface row) and (surface row, surface row) per along-strike wavenumber.
Surface elements are rectangles (h_f along strike, h_s across), which the
Tada quadrant kernels allow; the along-strike lattice is that of the fault.
Kernels: the full stress tensor at off-plane receivers for slip along x1
and x2 and for opening (Tada 2006, A18-A27; opening, L_ij/3, not yet
ported). Statics: interact's exact Okada half-space operator for the fault,
as with the mirror; the surface supplies only the dynamic correction.
Time step from the fault elements (2-D rule); NL marching (no filter).

Vertical strike-slip faults (BP5): the mirror image already makes both
shear tractions on the surface vanish; what remains is the normal traction.
Opening elements on the surface plane, in a full space, change no shear
traction on that plane and are symmetric under the mirror, so a surface
layer with opening only, added to the mirror, should give the exact free
surface at a third of the surface unknowns. To verify statically against
Okada before any dynamics.

Memory (fs3d_cost.py; single-precision half spectra, the window of the
farthest pair, which ends exactly in 3-D once the S wave has passed):

| case | fault | surface rows | tables |
|---|---|---|---|
| BP5-FD, mirror + opening-only layer | 100 x 40 km, 1 km | 56 (16 at 250 m) | about 8 GB |
| BP5-FD, full virtual surface | same | same | about 29 GB |
| dipping thrust 60 x 30 km, 30 deg | 1 km | 63 (24 at 250 m) | about 11 GB |
| same | 500 m | 127 (48 at 125 m) | about 180 GB |
| dipping thrust 20 x 10 km, 30 deg | 250 m | 85 (32 at 62.5 m) | about 27 GB |

The dense across-strike surface blocks dominate. 1 km problems fit a
workstation; finer dipping-fault problems need compression (candidates:
low-rank or H-matrix blocks per wavenumber and lag, coarser outer rows with
a taper, or shorter windows for far pairs).

Plan:
A. BP5 with mirror plus opening-only layer: port Tada's opening kernels
   (Python first, checked against a late-time slope and the 2-D analogue),
   static check of fault traction against interact's half-space Is (the
   mirror alone deviates 1.8 to 2.5 percent), then the dynamic tables in
   C and BP5-FD against Lambert and against the mirror-only run.
B. Dipping faults with the full three-component surface, at 1 km first,
   then compression if the science needs finer resolution.

### Free surface in 3-D, step A1: opening kernels and the static check (2026-10-27)

tada_quad.L_3: Tada's opening source (A24-A27; L_22/3 and L_32/3 by the
x1 <-> x2 symmetry); rect_ramp_stress(comp=3). Checks: early time at the
centre of a large rectangle gives the plane P wave (s33 = -rho cP/2,
s11 = -lambda/(2 cP)) exactly; against the independent point-source
quadrature (check_tada_quad.py with CHECK_OPENING=1, moment tensor
lambda delta + 2 mu n n) to 1e-8 to 1e-11 for s31, s32, s11, s33 after both
waves and between P and S, off-plane and in-plane. (The check script had
omitted the moment-tensor weights, harmless for the shear source whose
entries are 1; fixed, and the shear check still agrees to 5e-8.)

Static check (fs3d_static.py; all blocks from interact's Okada routine,
dc3dmod.F built as a shared library, half space as the reference): a
vertical strike-slip fault reaching the surface, 4 x 2 km of 1 km
elements, strike traction operator against the exact half space:

| construction | relative error |
|---|---|
| full space | 8.5e-2 |
| mirror image | 2.2e-2 |
| mirror + opening layer, surface 1000 x 250 m | 2.0e-2 |
| mirror + opening layer, surface 500 x 250 m | 4.8e-3 |
| mirror + opening layer, surface 500 x 125 m | 5.2e-3 |
| mirror + opening layer, surface 250 x 250 m | 4.5e-4 |

(surface +-4 km across strike, 2 km beyond the fault ends; doubling the
extent changes nothing at 1000 m along strike.) The mirror plus a layer of
opening-only surface elements converges to the exact free surface, as the
symmetry argument says, but the surface elements must be fine in both
directions near the trace: about a quarter of the fault element, along
strike as well. For the Toeplitz design this means an along-strike lattice
of h_f/4 for the surface (fault columns every fourth lattice point), which
multiplies the surface table memory by about four compared with the
estimate above, or a separate fine strip along the trace.
Next: refine the memory estimate for that lattice, then the dynamic
tables in the prototype (vertical fault, mirror plus opening layer) and a
comparison with the mirror-only BP5-FD first event at 2 km.

### Free surface: literature check (2026-10-27)

What exists, so that we do not reinvent it:
- Virtual traction-free surface elements in a full-space space-time BIEM:
  Ando and Okuyama (2010, GRL 37), Hok and Fukuyama (2011, GJI 184; three
  displacement components on the surface, finer surface elements near the
  fault, a large graded patch, an ad hoc spatial filter against a growing
  checkerboard instability), Ando et al. (2017), Ando (2016, GJI 207; FDP=H
  for the cost of the time convolution in such models).
- Exact half-space Green's functions in the BIEM: Zhang and Chen (2006a,b,
  GJI), Chen and Zhang (2006); for vertical strike-slip fault systems the
  kernel splits into the full-space part and a free-surface part (Chen
  and Zhang 2010, Earthquake Science 23); closed-form Lamb's-problem
  solutions (Feng and Zhang 2018 and later) make image-type methods
  practical for simple geometries.
- Mirror image for vertical strike-slip faults: Tse and Rice (1986), Quin
  (1990), Lapusta et al. (2000), Aochi and Fukuyama (2002), Lapusta and
  Liu (2009); exact in antiplane 2-D, approximate in 3-D (normal traction
  on the surface left over). BICyclE uses it for BP5 (Jiang et al. 2022).
- Hybrid treatments: spectral BIEM for planar self-interactions plus
  H-matrix-compressed space-time kernels for interactions between
  surfaces, with the free surface as an auxiliary planar boundary whose
  self-interaction is spectral and whose coupling to the faults is
  compressed (Ciardo and Romanet 2026, arXiv:2603.00383, 2-D antiplane so
  far; they also use exact causality-based window truncation, which in 3-D
  is the exact end of the kernel once the S wave has passed, as here);
  FDPM combined with H-matrices for log-linear cost (Sato and Ando 2021);
  coupled BIEM-FEM (Ma et al. 2008-2011 style SH/P-SV hybrids) and 3-D
  hybrid FE-spectral BI (Albertini et al. 2021) put the free surface in a
  volume region next to the fault.
What does not seem to be in the literature: completing the mirror for a
vertical strike-slip fault with an opening-only surface layer (step A1
above). It is a small specialisation of the virtual-surface idea, exact by
symmetry, and the static check confirms it; we keep it as stage A.
Consequences for our design:
1. Our Toeplitz/FFT tables for fault-fault and surface-surface play the
   role of the spectral self-interactions in Ciardo and Romanet; the
   fault-surface coupling is where compression belongs. Per lag and per
   along-strike wavenumber the (fault row) x (surface row) blocks are
   small dense matrices of smooth, far-field kernels: low-rank compression
   (truncated SVD or ACA) per block and lag is the natural first step,
   before FDPM.
2. The finding that the surface must be about four times finer than the
   fault near the trace (both directions) is consistent with Hok and
   Fukuyama; a fine strip with its own lattice plus a coarser outer
   surface, coupled through compressed blocks, follows Ciardo and
   Romanet's divide-and-conquer pattern.
3. NL time marching removes the instability that forced Hok and Fukuyama
   to filter; we have not found that combination reported.

### Free surface in 3-D, step A2: dynamic prototype of mirror + opening layer (2026-10-28)

fs3d_dyn.py: vertical strike-slip fault (image tied to the fault slip) plus
a layer of opening-only rectangles on the surface plane, Tada kernels
rotated between element frames, tables cached by relative position (3122
distinct kernels for a 4 x 2 fault of 500 m and a 256-element layer of
250 m instead of 70,000 pairs), marching with densesys.Marcher.
tada_quad.rect_ramp_stress now averages over a tiny symmetric offset when
a receiver lies on the extension of an element edge (removable 0/0 in the
closed forms).
test_fs3d_dyn.py (prescribed uniform slip rate on the fault for 0.4 s):
- static limit of the tables (late-time slopes through the layer) against
  Okada's half space: 1.2e-4 (mirror alone 2.9e-3; top at 500 m);
- causality: with the fault top at 500 m the run equals the mirror-only
  run exactly until 2 top / cP (0.167 s);
- static traction of the final slip, maximum relative error after the
  pulse (exact: Okada half space):

| fault top | layer | time | with layer | mirror only |
|---|---|---|---|---|
| 500 m | 250 m | 3.5 s | 6.1e-4 (NL), 4.2e-4 (first order) | 9.5e-3 |
| 500 m | 250 m | 8 s | 5.5e-4 (both) | 9.5e-3 |
| 0 (reaching the surface) | 250 m | 3.5 s | 1.05e-3 | 2.5e-2 |
| 0 | 125 m | 3.5 s | 7.3e-4 | 2.5e-2 |

- stable over 8 s in both schemes (surface opening rates decay to 2e-4 with
  NL, 1e-3 with first order; no filter).
So the opening layer reduces the free-surface error of the mirror by 15 to
35 times dynamically as well as statically, and is stable.
Cost outlook for BP5 at 1 km (Toeplitz along strike on a 250 m lattice,
fault columns every fourth point; layer rows of 250 m within +-2 km of the
trace and graded to +-20 km beyond): cross tables about 1025 wavenumbers
x 40 fault rows x 40 layer rows x 2 directions per lag, about 26 MB, over
about 400 lags, 10 GB, plus about 5 GB for the layer's self tables, so
about 15 GB before compression. Next: measure the compressibility of the
cross blocks, then the C implementation (the 3-D marcher with a second
plane of unknowns).

### Free surface in 3-D, step A3: compressibility, C kernels (2026-10-28)

Compressibility of the fault-to-layer tables (fs3d_compress.py): strike
slip on a vertical 20 x 10 km fault of 1 km (plus image) to the normal
traction on a layer with a 250 m along-strike lattice and 52 rows (250 m
within +-2 km of the trace, 1 km beyond, +-20 km), 94 lags, FFT along
strike: the (10 fault rows) x (52 layer rows) block of each wavenumber and
lag has numerical rank 5.8 / 7.8 / 8.8 / 9.0 on average (of at most 10) at
relative tolerances 1e-3 / 1e-4 / 1e-5 / 1e-6, i.e. storage ratios of
0.63 / 0.84 / 0.91 / 0.92. Per-block low-rank compression after the FFT
along strike gains little: the blocks are thin (the fault has few rows).
Real-space hierarchical compression per lag (Ciardo and Romanet 2026) or
causal partitioning (Ando 2016; Sato and Ando 2021) would be the
alternatives; for BP5 at 1 km the uncompressed estimate (about 15 GB)
fits a large workstation, so stage A proceeds uncompressed.

C kernels: fd3d_rect_ramp_tensor gives the full stress tensor (11, 22,
33, 12, 31, 32) for slip along x1 or opening on a rectangle a1 x a2 (port
of tada_quad L_1, L_3). fd3d_test kernels compares it with tada_quad at
400 random points (both sources, rectangles of 250 and 500 m, receivers
off and in the source plane, off-plane receivers on edge extensions):
agreement to 4e-11 relative to each point's largest component (in
run_tests.sh).
Conditioning, found while building that test: in the source plane the
quadrant fields are singular along each element edge line and cancel only
between quadrants. Receivers on such a line outside the element are
handled by a symmetric offset of 1e-3 a (1e-7 a off the plane), but
receivers within about 1e-2 a of a line, or within 1e-1 a of the source
plane near an edge extension, lose digits (Python and C, with or without
fused multiply-add, differ by up to 1e-4 there). Grid rule to avoid them:
coplanar elements on a common lattice, with layer row widths odd
multiples of the finest width, so receivers (odd multiples of half the
finest width) never fall on edge lines (multiples of the finest width).
Next: the layer in the C marcher (tables: layer-layer 2-D Toeplitz,
fault-layer Toeplitz along strike with dense rows; the layer's opening
rates solved each step together with the fault; fault statics from the
exact Is, the layer's static coupling to the fault left out to avoid
counting it twice).

### Free surface in 3-D, step A4: the layer in the C marcher, dense version (2026-10-28)

fd3d.c: the single fine step is split into step_begin / step_solve /
step_end (same arithmetic as before: the TPV3, TPV101 and mirror checks
and the BP5-FD 2 km first event are unchanged: 2791 steps over 805.7 s,
peak 3.814 m/s, mean slip 1.9378 m with -fd_back_eps 0.05). A layer
(struct fd3d_layer, fd3d_layer_create) attached to a mirrored 3-D fault
adds opening-only rectangles on the surface plane; each step iterates the
fault solve (with the layer's first-lag traction as an extra known part)
and a direct solve of the layer's own first-lag system (LU), both schemes,
until the rates of both change by less than 1e-12 relative. With the exact
static operator (static_fn) the layer's static coupling to the fault is
left out (it is part of Is). Tables are dense in this first version:
memory L x (layer elements)^2, so only small problems (tests).
fd3d_test layer: a 2 x 1 km vertical fault of 500 m reaching the surface
with a 16 x 16 layer of 250 m, prescribed slip rate 1 for 0.4 s, NL,
against fs3d_dyn.py: fault traction history equal to 8e-5 Pa of 1.6e7
(5e-12 relative), in run_tests.sh. QD bit-identity harness: PASS.
Next: the FFT-structured layer for production sizes (layer-layer 2-D
Toeplitz with an iterative first-lag solve; fault-layer Toeplitz along
strike with dense rows), checked against this dense version, then the
rsf_solve option and BP5-FD at 2 km with and without the layer.

### Free surface in 3-D, step A5: a narrow FFT-structured layer in rsf_solve (2026-10-28)

Shrinking the layer. Static check (fs3d_static.py, 8 x 4 km fault of 1 km
reaching the surface, layer elements of 500 m): a strip of only +-1 / +-2 /
+-4 km across the trace gives 1.7e-3 / 1.0e-3 / 8.1e-4 against Okada's half
space (mirror alone 1.5e-2). The correction lives near the trace, so the
layer is a narrow strip: a few fault elements either side, elements of
dx/2 along and across strike.
FFT structure (fd3d_layer_create_fft): the strip on a lattice of dx/m
along strike; layer-layer tables 2-D Toeplitz; fault-layer tables
Toeplitz along strike (the fault's columns every m-th lattice point, an
offset c0 between the two lattices) with dense (fault row) x (layer row)
blocks per wavenumber; histories as spectra; the layer's first-lag system
solved by Jacobi with its self coefficient inside the outer fault-layer
iteration. Equal to the dense version and to fs3d_dyn.py on the 2 x 1 km
test to 5e-12 (fd3d_test layer with FD3D_LAYER_FFT=1, in run_tests.sh), 11
times faster there.
rsf_solve: -fd_layer n (half-width in fault elements; 0, the default, is
off), -fd_layer_m (refinement, default 2), -fd_layer_margin (fault elements
beyond the ends, default n); only for a mirrored 3-D fault (half space,
vertical strike slip reaching the surface). The layer restarts from rest at
each phase.
Memory: BP5 at 2 km with -fd_layer 2: 108 x 8 layer elements of 1 km, 119
lags, about 90 MB; estimate for BP5 at 1 km: about 0.65 GB (the
fault-layer blocks dominate), instead of tens of GB for a full surface.
BP5-FD first event at 2 km, mirror only against mirror plus layer
(-fd_back_eps 0.05): phase 2791 steps over 805.7 s in both; peak slip rate
3.814 / 3.836 m/s, mean slip 1.9378 / 1.9386 m; stations 480 (x2 = 0,
near the surface), 244 (hypocentre), 640 (x2 = 16 km): arrivals
identical, peak slip rates 2.026 / 2.035, 1.236 / 1.236, 3.693 / 3.686
m/s, slip at 60 s 6.6883 / 6.6891, 6.5504 / 6.5522, 6.5160 / 6.5162 m.
So for BP5 (vertical strike slip, constant normal stress) the mirror's
normal-traction error changes the first event by less than 0.5 percent:
the mirror used by BICyclE (and by default here) is adequate for BP5; the
layer matters where the normal traction acts on friction (dipping faults,
normal-stress coupling) and is the basis for stage B. Wall time with the
layer 253 s against 76 s per phase (the outer iteration repeats FFTs;
not optimised yet). QD bit-identity harness: PASS.

### Free surface in 3-D, step A6: layer speed (2026-10-28)

Profile of the BP5-FD first event at 2 km with -fd_layer 2: 3.6 outer
(fault <-> layer) and 25 inner (layer Jacobi) iterations per step; time in
the known part 62 s, fault solves 160 s, layer solves 8 s, finish 1 s
(mirror only: 76 s in total). The repeated full fault solves dominate.
Changes: the outer iteration stops as soon as the new layer rates would
change the fault's known part by less than 1e-12 of the normal stress
(the fault solve just done is then the converged one), and later fault
solves start from the previous outer iterate. Result: 3.3 outer
iterations, fault solves 101 s, phase wall time 173 s instead of 236 s
(2.3 times the mirror-only run), station values unchanged (arrivals
identical, peak slip rates and slips to the printed digits). The phase
summary now lists the layer's iteration counts and times. (A restricted
re-solve of only the cells near the trace was tried and dropped: with rate
and state the state predictor couples all cells within a step, so it is
not exact.)

### Free surface for dipping faults in 3-D, step B1: prototype (2026-10-29)

fs3d_dip.py: a planar fault with strike along x and dip delta (frame e1 =
strike, e2 = up dip, e3 = normal; dipping towards -y), slip along strike or
dip, and a full virtual surface on z = 0 with three unknowns per element
(slip along x and y, opening) and zero traction (sxz, syz, szz) at the
element centres; fault receivers carry the shear traction along the slip
and the normal traction (normal-stress changes). Tada kernels for all
three source components (L_2 by the x1 <-> x2 symmetry), rotated between
the frames, tables cached by relative position (18,157 distinct kernels for
an 8-element fault and 840 surface elements), marching with
densesys.Marcher (NL), normal traction on the fault tracked.
test_fs3d_dip.py (2 x 1 km fault of 500 m, 30 degrees, top at 500 m, dip
slip, surface elements of 250 m over +-4 km around the fault's projection):
- consistency: the full-space operators agree with Okada's full space to
  1.8e-5;
- static operators through the surface against Okada's half space: shear
  1.5e-4 (full space 2.8e-2), normal 6.2e-3 (the full space has none:
  error 1); with +-2 km the errors are 6.3e-4 and 2.1e-2, with 125 m
  elements at +-2 km 6.3e-4 and 2.0e-2: the surface extent limits the
  normal operator, not the element size (for this buried fault);
- prescribed slip pulse, NL: equal to the full-space run before 2 top / cP;
  at 3.5 s the shear traction of the final slip is within 2.3e-4 and the
  normal traction within 4.8e-3 of Okada's half space (full space 0.12 for
  shear); surface rates decay (stable, no filter).
Next (C, stage B): the surface with three unknowns in the FFT-structured
layer code (coplanar shear-shear 2 x 2 plus opening-normal tables;
fault <-> surface tables for one fault component and two fault tractions),
L_2 in C, normal-stress changes in the 3-D marcher (exact static In plus the
surface's dynamic part), the rsf_solve half-space branch for dipping
faults (statics from interact's Is and In, gated), checks against this
prototype at roundoff, then spontaneous thrust and normal ruptures
(asymmetry, resolution) and a dipping-fault benchmark (SCEC TPV10 if the
station data are available).

### Free surface for dipping faults in 3-D, step B2: C and rsf_solve (2026-10-30)

C (fd3d.c): slip along the second grid axis in the kernels (fd3d_rect_ramp_tensor comp 2;
fd3d_test kernels: 600 points, all three sources, 1.5e-8 relative) and in the
fault-fault tables (fd3d_tab_create_c, dip slip with axis 1 along strike); the
full virtual surface (fd3d_surf_create, fd3d_step_surf): three unknowns per surface
element on a lattice of dx/m, surface-surface tables 2-D Toeplitz (shear-shear 2 x 2
plus opening-normal), fault <-> surface tables Toeplitz along strike with dense
(fault row) x (surface row) blocks for the fault's slip and its shear and normal
traction, the outer fault-surface iteration as for the layer, normal-stress changes
on the fault (sigma = sigma0 - tn; the exact static part from a callback), a sign
for the marcher's slip direction. fd3d_test surf: 2 x 1 km thrust of 500 m dipping
30 degrees, top at 500 m, 840 surface elements, prescribed slip pulse: equal to
fs3d_dip.py to 6e-12 (shear) and 5e-12 (normal traction) over 48 steps.
A latent bug found on the way and fixed (layer and surface): the fault->surface and
surface->fault Toeplitz tables were filled from one loop over the union of both
offset ranges, which can exceed the FFT length and alias; each direction is now
filled over its own range. The earlier layer results are unaffected (their union
fitted: 215 offsets in 256 for BP5 at 2 km; 31 in 32 for the layer test).
Stability (fd3d_test surfstab): the surface alone, fault at rest, random initial
rates, NL, 12 x 6 fault of 1 km dipping 30 degrees: with surface elements of dx/2
(cS dt/hs = 1) the two shear components grow (max rate 0.5 -> 1.2e-2 after 300 steps
here, divergent in a larger patch: a factor 10 per 100 steps); dx/1 (0.5) and dx/4
(2) decay (dx/4: 0.5 -> 1.1e-7), dx/3 (1.5) decays slowly; the first-order scheme
also grows at dx/2. This differs from 2-D, where NL was stable at 1 in the
traction-free test; not understood yet. The surface default is dx/4, which also
meets the static accuracy rule.
rsf_solve: a planar fault in a half space that is not vertical strike slip (or any
fault with -fd_surface 1) uses the full surface: grid axis 1 along strike, rows by
depth, slip along strike or dip, the surface frame from the fault geometry (strike,
up dip, sign of the slip direction relative to interact's t_strike and t_dip), the
surface over the fault's projection plus -fd_surface_ext fault elements (default the
fault width), the fault trace on a surface row boundary; statics from the exact Is,
and with -calc_sigma_dot the exact static normal traction -In delta plus the
surface's dynamic part, the normal stress handed back to QD at the phase end.
Test: 12 x 6 km thrust of 1 km, dipping 30 degrees, top at 500 m, rate and state
(velocity weakening interior, seeded patch), -calc_sigma_dot: with surface elements
of dx/2 the run diverged after about 100 s (slip of kilometres, the instability
above, amplified by the normal-stress coupling); with dx/4 (72 x 45 surface elements,
about 214 MB) the phase runs 731 steps over 105.5 s, peak slip rate 1.5 m/s, mean
slip 0.053 m, minimum normal stress 48.9 MPa, surface rates decaying to 4e-6 m/s.
Without the surface (full space) the same seed gives 1.23 m/s and 0.040 m.
QD bit-identity harness PASS; BP5-FD 2 km (mirror) unchanged.
Next: thrust against normal faulting and a resolution check in rsf_solve, a fault
reaching the surface, the stability question at cS dt/hs = 1, and a dipping-fault
benchmark (TPV10-type).

### Dipping faults in 3-D, step B3: surface stability band, first physics checks (2026-10-30)

Stability band of the surface (fd3d_test-style random test, surface alone, NL, 12 x 6
fault of 1 km, surface elements dx/2, varying the step): cS dt/hs = 0.8 decays (4e-5
after 300 steps), 0.94 grows strongly (rates of order 7 after 300 steps), 1.0 grows,
1.06 decays slowly (4e-4); 0.5 and 2.0 decay strongly, 1.5 slowly. So there is an
unstable band for the surface's shear components at roughly 0.85 to 1.05, a genuine
property of the scheme, not an artefact of wave fronts meeting sample times exactly.
rsf_solve now refines the surface automatically to keep cS dt/hs >= 2 (dx/4 at the
default CFL 0.5, dx/8 at 0.25) unless -fd_surface_m is given, and warns if a chosen
refinement falls in 0.8 to 1.2.
Physics checks with rsf_solve (12 x 6 km fault of 1 km dipping 30 degrees, rate and
state with a seeded patch, -calc_sigma_dot, first dynamic phase):

| case | peak slip rate | mean slip | phase length |
|---|---|---|---|
| full space (either sense) | 1.232 m/s | 0.040 m | 7.1 s |
| half space, thrust, top at 500 m | 1.499 m/s | 0.053 m | 105.5 s |
| half space, normal sense, top at 500 m | 1.254 m/s | 0.040 m | 7.9 s |
| half space, thrust reaching the surface | 1.573 m/s | 0.056 m | 31.5 s |

The free surface promotes thrust slip and hardly changes the normal sense, the
asymmetry of the 2-D prototype and of Oglesby et al. (1998); the thrust reaching the
surface runs stably (trace on a surface row boundary). test_fd3d_dip.sh (8 x 4 km,
about 15 s) checks the branch is chosen, the phase is stable and thrust slip exceeds
the full space (1.612 against 1.232 m/s, 0.1025 against 0.0901 m).
Still to do: matching published numbers (TPV10-type, when the SCEC site is back),
resolution studies, and understanding the band (3-D shear on a plane combines in-plane
and antiplane behaviour; a 2-D antiplane traction-free test would be the next check).

### Dipping faults in 3-D, step B4: why the surface is unstable near cS dt/hs = 1 (2026-10-30)

Literature. Space-time BIEMs are known for "intermittent instabilities" that appear
and disappear as the time step to element size ratio changes (Peirce and Siebrits
1997, IJNME 40, with a z-transform stability analysis of time-stepping schemes for
displacement-discontinuity boundary elements and the epsilon and half-step schemes
designed from it; Siebrits and Peirce 1997; Birgisson, Siebrits and Peirce 1999).
Tada and Madariaga (2001) map the 2-D stability of collocation schemes; Noda, Sato
and Kurihara (2020) give the 2-D ranges of the NL scheme (modes II and III
separately); Hok and Fukuyama (2011) report a growing checkerboard on their 3-D
free-surface elements with the conventional scheme and filter it.
Tests (all with the second-order NL scheme unless stated):
1. 2-D traction-free random tests (stab_random.py, FD_MODE=inplane or antiplane):
   stable at cS dt/dx = 0.5, 0.94, 1.0, 1.06 in both modes.
2. 3-D planar fault alone, one slip component, fd3d tables (3 x 3 first-lag stencil):
   stable at 0.5, 0.94, 1.0, 1.06, 2.0.
3. 3-D surface alone: with the shear cross coupling (x-slip <-> y-slip) switched off,
   a single shear component on the surface still grows at 0.94 (0.5 -> 7.6 in 400
   steps), so the coupling between the two shear components is not the cause.
4. The growing field is a pure checkerboard: sign changes between every neighbour
   along strike and across (dominant wavenumber (pi, pi); fd3d_test surfstab fields).
5. Per-mode analysis (fd3d_test surfsym writes the Fourier symbols Ks dt and W(l) of the
   x-slip -> xz-traction tables on a grid of wavenumbers; fs3d_surf_stability.py
   iterates the traction-free recursion of each mode and reports the growth per step):

| cS dt/hs | worst NL mode, growth per step | checkerboard NL | first-order scheme |
|---|---|---|---|
| 0.5 | (3/8, 0) 1.009 | 0.982 | 1.019 at the checkerboard |
| 0.8 | (3/8, 0) 1.014 | 0.991 | divergent |
| 0.94 | checkerboard 1.049 | 1.049 | divergent |
| 1.0 | checkerboard 1.040 | 1.040 | divergent |
| 1.06 | (1, 3/4) 1.015 | 1.012 | divergent |
| 1.5 | (7/8, 0) 1.031 | 0.926 | 1.050 |
| 2.0 | 0.997 (all decay) | 0.898 | 1.049 |

(periodic-lattice analysis with a 60-lag window: growth factors within about 1 percent
of 1 are not resolved, and a finite patch radiates energy, which is why the mild values
at 0.5 and 0.8 are not seen in the runs.)
Reading: in 2-D each grid-scale mode is purely in-plane (mode II, along the slip) or
purely antiplane (mode III, across it), and NL is stable for both near a ratio of 1.
In 3-D the surface carries the checkerboard mode (pi, pi), which has no 2-D
counterpart: its stress combines the mode II response of the neighbours along the
slip, the mode III response of those across, and the P-wave coupling of the diagonal
neighbours, which enters the first lag once cP dt exceeds about 1.4 hs (ratio about
0.8). In the band 0.85 to 1.05 that combination gives the second-order recursion a
root outside the unit circle; near 1.5 the along-slip sawtooth is marginal, and at 2
every mode decays. The first-order scheme is unstable over most of the range, which
is the instability Hok and Fukuyama filtered. Consequences: the default ratio of 2
(dx/4 at CFL 0.5), the warning near 1, and the two tools for checking other
settings. Possible later improvements, from Peirce and Siebrits: a half-step or
epsilon-type collocation for the surface elements, which they designed to remove such
intermittent instabilities.

### Dipping faults in 3-D, step B5: cross-check of the two free-surface treatments (2026-10-31)

BP5-FD first event, vertical strike-slip fault reaching the surface, the same fault
resolution, three treatments: mirror image, mirror plus opening layer (-fd_layer 2),
full virtual surface (-fd_surface 1, surface elements dx/4, -fd_surface_ext 2):

| | 4 km: hypocentre arrival / peak / slip at 100 s | shallow station slip at 100 s | 2 km: x2 = 0 arrival / peak / slip at 60 s | x2 = 16 km |
|---|---|---|---|---|
| mirror | 2.31 s / 1.511 m/s / 5.42 m | 0.234 m | 15.88 s / 2.03 m/s / 6.69 m | 19.34 s / 3.69 m/s / 6.52 m |
| mirror + layer | 2.31 / 1.510 / 5.43 | 0.225 | 15.88 / 2.04 / 6.69 | 19.34 / 3.69 / 6.52 |
| full surface | 1.73 / 1.503 / 5.51 | 0.407 | 15.30 / 2.23 / 6.52 | 18.48 / 4.13 / 6.39 |

Mirror and mirror plus layer agree (the layer completes the mirror exactly, so the
mirror's normal-traction error is small for BP5). The full surface ruptures faster
near the surface (0.6 to 0.9 s earlier at 2 km), with about 10 percent higher peak
slip rates and about twice the shallow slip at 4 km, and the gap is the same at 4 and
2 km. Tests of the causes (4 km, early part of the phase):
- surface margin 5 instead of 2 fault elements: no change (1.73 s, 1.504 m/s, 5.50 m);
- surface elements dx/8 instead of dx/4: hypocentre unchanged, shallow slip larger
  still (0.43 and 0.82 m against 0.41 and 0.65): not converging towards the mirror;
- the tables' own statics instead of Is (-fd_table_statics 1, a consistent but
  truncated system): the mirror's arrival and peak (2.31 s, 1.513 m/s) but slip badly
  off (5.94 m), so the exact statics are needed and are not the cause;
- cost: 915 s of wall time per 2 km phase against 76 s for the mirror.
Diagnosis: a fault element edge lying in the surface. In the full space that edge
carries the dislocation's singular field, which the piecewise-constant surface elements
must cancel; they converge slowly. Static check (fs3d_dip.py, vertical strike-slip
2 x 1 km fault of 500 m against Okada): reaching the surface, the shear operator error
is 6.4e-3 with 250 m surface elements and 4.0e-3 with 125 m; buried 500 m it is 1.7e-3
with 250 m. The mirror has no such edge (fault plus image is one dislocation through
the surface), and mirror plus layer converged to 4.5e-4 at dx/4. A tied mirror image
of a dipping fault does not help (fs_static2d.py, image=True: 30 degree fault reaching
the surface, 1.3e-2 at 125 m against 6.4e-3 without the image): the image makes a kink
at the surface, which is singular again.
Consequences: for vertical strike-slip faults use the mirror (plus layer if normal
traction matters). The full surface is accurate for buried faults (steps B1, B2: 1e-3
to 1e-4) and converges slowly for faults that reach the surface; its results there
need a resolution study of the surface rows next to the trace, which needs graded
rows (fine next to the trace only; the Toeplitz-along-strike structure allows dense
rows of unequal width). TPV10-type benchmarks (surface-breaking normal faults) will
test exactly this, so that is the next development before matching numbers.

### Dipping faults in 3-D, step B6: independent dynamic check against the 2-D prototype (2026-10-31)

Quasi-2-D comparison: a long thrust dipping 30 degrees (24 km along strike, 6 km down
dip, 1 km squares, top at 500 m), slip weakening (0.677 / 0.525 / 0.40 m), tau0 70 MPa
with 81.6 MPa on the bottom 2 km along the whole strike, sigma 120 MPa, full virtual
surface (elements of 250 m, margin 2 km), NL, 6 s; the central column of the 3-D run
against the 2-D plane-strain prototype (densesys, surface elements 250 m, same
friction and loading), element by element, top to bottom:

| | 3-D central column: slip (m) | 2-D: slip (m) | rupture times (s), identical in both |
|---|---|---|---|
| full space | 1.151 1.519 1.735 1.827 2.064 1.628 | 1.151 1.515 1.724 1.818 2.054 1.621 | 2.454 2.021 1.588 0.866 0.144 0.144 |
| surface, no normal coupling | 2.168 2.481 2.651 2.622 2.667 1.987 | 2.169 2.480 2.642 2.613 2.662 1.983 | 2.454 1.876 1.588 0.866 0.144 0.144 |
| surface, normal coupling, thrust | 2.907 3.104 3.112 2.956 2.891 2.125 | 2.907 3.104 3.108 2.955 2.884 2.122 | 2.165 1.876 1.443 0.866 0.144 0.144 |

Agreement to 0.3 to 0.6 percent in slip (the remainder is the 3-D along-strike edge
effect at 24 km) with identical rupture times, in all three cases: the free surface
doubles the shallow slip, and the normal-stress coupling adds another third for the
thrust. The 2-D prototype was itself checked against exact statics (tdd_coeff), the
image solution (antiplane) and causality, so this is an independent check of the 3-D
dipping-fault machinery (fault tables for dip slip, surface tables for three
components, normal-stress changes) with the free surface active. A first attempt with
the opposite slip sense in 3-D gave less slip with coupling (the normal-faulting
sense is clamped), which is the expected asymmetry, not an error.
fd3d_test q2d (16 km strike, 24 s) is in run_tests.sh: 1.3 percent in slip against the
2-D reference (ref_fd3d_q2d.txt, from test_fs_dyn2d.inplane_rupture), rupture times
equal.
So the 3-D dipping fault with the full surface works for buried faults; the open issue
is the convergence at the trace for faults that reach the surface (step B5), and the
TPV10-type comparison when the data are available.

### Dipping faults in 3-D, step B7: graded surface rows, fault-plane extension (2026-10-25)

Graded rows (fd3d_surf_create_rows): the surface-surface tables are Toeplitz along
strike with dense (row, row) blocks, so rows can have any widths; uniform rows are
detected and their blocks computed once per row offset. rsf_solve builds the rows
(-fd_surface_grade 1, default) with widths of at most half the distance from the surface
point to the nearest part of the fault's cross-section (vertical depth over the
projection, distance to the top or bottom edge line outside it), powers of two times
dx/m between dx/m and dx, at most doubling from row to row. A first version graded by
distance from the trace alone was wrong for dipping faults: on the quasi-2-D buried
thrust it put 1 km rows over a fault 0.5 to 3 km below the surface and the top element's
slip came out 5 percent low (2.763 against 2.906 m) with a shifted rupture time; with
the distance rule the regression thrust (test_fd3d_dip.sh) gives 1.609 m/s and
0.1024 m with 17 graded rows against 1.612 m/s and 0.1025 m with 30 uniform rows.
Extension rows (fd3d_create3, -fd_surface_extend, default 1 when the fault's top edge
lies in the surface): the fault plane continues above the surface by rows whose slip
rate copies the top row, with the mirror image's mechanism (table rows nz + next, the
extension in the first-lag stencil and self coefficient, and as a tied source in the
fault-to-surface tables), so the dislocation crosses the surface without an edge. 2-D
static test (fs_static2d.py, 30 degree fault reaching the surface): error 7.8e-2 /
2.4e-2 / 2.6e-3 for surface elements of 500 / 250 / 125 m against 1.5e-1 / 4.2e-2 /
6.4e-3 without it.
BP5 at 4 km (early phase, hypocentre slip at 100 s / shallow station slip at 100 s):
mirror 5.42 / 0.23 m; uniform surface rows dx/4 5.51 / 0.41; distance-graded rows with
the extension 5.51 / 0.43 (rows of 1 and 2 km, 139 MB instead of 187 MB). The trace
error of a surface-breaking fault is therefore not removed by the extension or by
finer surface rows at the fault's resolution of 4 km; it shrank between 4 and 2 km
(step B5), so it is governed by the fault element size at the trace.
State after this step: buried dipping faults validated; surface-breaking dipping
faults need a fault-resolution study at the trace (and the TPV10 data) before numbers
can be matched. QD harness, run_tests.sh (12 checks), test_fd_sequence.sh,
test_fd3d_gate.sh, test_fd3d_dip.sh: PASS.
Sandbox note: the sandbox was reset on 2026-10-24 and rebuilt from SANDBOX.md (PETSc
3.25.5 from the pip sdist, the sandbox makefile configuration); the graded-row code
written just before the reset was re-implemented.

### Dipping faults in 3-D, step B8: SCEC TPV10, first comparison (2026-10-25)

Reference data (provided by Thor, SCEC site): Kaneko, Lapusta and Ampuero, SPECFEM3D,
100 m elements, on-fault stations st000dp000 (surface, along-strike centre) and
st000dp120 (12 km down dip) plus two off-fault stations; Dunham, WENORUP-2D (a 2-D,
plane-strain version), 18.75 m, on-fault at the surface and 4.5 km down dip, off-fault
at +-0.5 km. fully_dynamic/tpv10_compare.py reads the SCEC HTML files directly.
Code additions (fd3d.c): slip weakening with cohesion (f->coh) and tension treated as
zero normal stress (strength coh + mu max(sigma, 0)); weakening by the accumulated slip
path (f->path, f->dpath; TPV10: backward motion adds to it); a saturated branch of the
local solve for steps that weaken faster than radiation damping can balance (always on,
it only acts where the linearised solve is ill posed) and optionally (f->sw_saturate)
whenever the solution passes d0 within a step (exact for the piecewise-linear
strength; off by default because the prototype references use the linearised solve).
Driver: fd3d_test tpv10 <dx> <strike length> <q2d> <surface margin> <prefix>: the TPV10
geometry and stresses, the full virtual surface (uniform rows, elements of dx: cS dt/hs
= 0.5, stable), the extension row above the trace, normal-stress coupling, window from
the geometry.
Results (centre column; rupture time = slip rate first above 1 mm/s; slip in m):

| station | reference | rupture | peak rate | slip at 5 / 8 / 12 / 15 s |
|---|---|---|---|---|
| surface | Kaneko 3-D, 100 m | 2.320 s | 1.760 m/s | 1.103 / 2.397 / 3.001 / 3.072 |
| | ours 3-D, 1 km | 2.576 | 0.480 | 0.132 / 0.476 / 0.529 / 0.740 |
| | ours 3-D, 500 m | 2.576 | 1.114 | 0.092 / 1.779 / 2.809 / 3.140 |
| 12 km | Kaneko 3-D, 100 m | 0.005 | 6.379 | 3.756 / 4.451 / 4.857 / 4.863 |
| | ours 3-D, 1 km | 0.152 | 6.129 | 3.728 / 3.728 / 3.980 / 4.082 |
| | ours 3-D, 500 m | 0.076 | 5.967 | 3.296 / 3.801 / 4.370 / 4.484 |
| surface | Dunham 2-D, 18.75 m | 2.265 | 6.390 | 3.821 / 5.367 / ... |
| | ours quasi-2-D (nucleation along strike, 30 km), 1 km | 2.273 | 2.918 | 2.767 / 2.999 / ... |
| 4.5 km | Dunham 2-D | 1.901 | 5.184 | 4.666 / 5.955 |
| | ours quasi-2-D, 1 km | 1.818 | 2.712 | 4.993 / 5.160 |

Reading: the machinery runs the full TPV10 problem (60 degree normal fault reaching the
surface, tension at shallow depth, normal-stress changes from the surface) and
converges strongly from 1 km to 500 m: final surface slip 0.74 -> 3.14 m against 3.07,
slip at 12 km 4.08 -> 4.48 against 4.86. At 500 m the surface slip arrives later than
in SPECFEM3D (1.8 m against 2.4 m at 8 s) and the peak slip rate is 37 percent low; the
cohesive zone (about 1 km at mid depth, less near the hypocentre) is resolved by about
two elements at 500 m, against ten at Kaneko's 100 m, so this is the expected
under-resolution, not a sign error. The quasi-2-D runs reproduce Dunham's 2-D rupture
times (2.27 against 2.27 s at the surface, 1.82 against 1.90 s at 4.5 km), but with a
30 km strike the along-strike edges limit the slip after about 5 s, so 2-D final slip
is not comparable; a 16 km strike (q2d16) is worse, as expected.
Cost and limits: 500 m with the full surface is about 2.2 GB of tables and 9 minutes in
the sandbox (7.8 outer and 72 inner iterations per step); 250 m needs a workstation
(about 4 times the elements and twice the steps; tables of order 15 to 20 GB with the
current dense row blocks; single-precision tables or a narrower surface would halve or
quarter that). Next: 250 m (and 100 m if feasible) on a workstation, the off-fault
stations, and the rupture-time contours.

### 3-D, step B9: SCEC TPV101 against Kaneko et al. (2026-10-25)

Reference (provided by Thor, SCEC site): Kaneko, Lapusta and Ampuero, SPECFEM3D, 100 m,
stations st000dp075 (hypocentre), st-090dp075 and st120dp030. (Three further uploads,
meant as Dunham's TPV101 series, were the SCEC login page; no data.)
fully_dynamic/tpv101_compare.py reads the SCEC files; fd3d_test tpv101 now also records
st120dp030 (the first three stations, and the prototype reference test, are unchanged)
and with FD3D_STFILES=1 writes tpv101_<station>.dat. Whole space, FD3D_SMALL geometry,
15 s; strike slip; rupture time at 1 mm/s; slip in m:

| station | run | rupture | peak rate | slip at 3 / 6 / 9 / 15 s |
|---|---|---|---|---|
| st000dp075 | Kaneko 100 m | 0.570 s | 4.347 m/s | 3.674 / 5.504 / 7.312 / 7.419 |
| | ours 250 m, first order | 0.577 | 4.110 | 3.425 / 4.599 / 6.242 / 7.250 |
| | ours 250 m, second order | 0.577 | 4.333 | 3.511 / 4.961 / 6.890 / 7.286 |
| | ours 500 m, second order | 0.650 | 4.558 | 3.227 / 3.774 / 3.989 / 5.248 |
| st090dp075 (vs -090) | Kaneko 100 m | 4.730 | 5.711 | 0 / 2.360 / 4.914 / 4.937 |
| | ours 250 m, first order | 5.810 | 2.720 | 0 / 0.186 / 3.387 / 4.651 |
| | ours 250 m, second order | 5.268 | 3.724 | 0 / 1.427 / 4.106 / 4.747 |
| st120dp030 | Kaneko 100 m | 6.280 | 8.274 | 0 / 0 / 3.712 / 3.736 |
| | ours 250 m, first order | 7.975 | 4.143 | 0 / 0 / 2.076 / 3.534 |
| | ours 250 m, second order | 7.181 | 5.024 | 0 / 0 / 3.017 / 3.605 |

Reading: at 250 m the second-order scheme gives final slip within 1.8 to 4 percent of
SPECFEM3D at all three stations, and arrivals 0.5 s (st090) and 0.9 s (st120) late
against 1.1 and 1.7 s with the first-order scheme; peak slip rates are 35 to 40 percent
low away from the hypocentre. The earlier first-order resolution series (section WP8:
arrival at (9, 7.5) km 6.32, 5.81, 5.51, 5.22, 5.02, 4.94 s from 300 to 75 m,
converging at first order to about 4.74 s) extrapolates to Kaneko's 4.73 s, which
confirms that converged solution independently. At 500 m the rupture does not
propagate properly (the aging-law cohesive zone, a few hundred metres, is not resolved).
Dunham's MDSBI (spectral boundary integral, 100 m) series at the same three stations
agree with SPECFEM3D: rupture 0.570 / 4.715 / 6.275 s against 0.570 / 4.730 / 6.280 s,
final slip 7.400 / 4.939 / 3.733 m against 7.419 / 4.937 / 3.736 m, peak slip rates
4.30 / 5.48 / 7.68 against 4.35 / 5.71 / 8.27 m/s. So the two references agree to 15 ms
in arrival and 0.3 percent in final slip, while peak slip rates still differ by 1 to
7 percent between them at 100 m; our comparison should judge peak rates with that in
mind. MDSBI is the method closest to ours (a boundary integral code), so it is the
natural reference once our resolution approaches 100 m.
Second-order run at 100 m (Thor, 2026-10-25: FD3D_NL=1 FD3D_SMALL=1 FD3D_STFILES=1
bin/fd3d_test tpv101 100 - 15; 390 x 240 elements, 1039 steps):

| station | Kaneko / Dunham (100 m) | ours 100 m | ours 250 m |
|---|---|---|---|
| (0, 7.5): rupture, peak, slip at 15 s | 0.570 / 0.570 s, 4.35 / 4.30 m/s, 7.419 / 7.400 m | 0.577 s, 4.25 m/s, 7.351 m | 0.577, 4.33, 7.286 |
| (9, 7.5) | 4.730 / 4.715 s, 5.71 / 5.48 m/s, 4.937 / 4.939 m | 4.807 s, 5.37 m/s, 4.884 m | 5.268, 3.72, 4.747 |
| (12, 3) | 6.280 / 6.275 s, 8.27 / 7.68 m/s, 3.736 / 3.733 m | 6.409 s, 7.61 m/s, 3.706 m | 7.181, 5.02, 3.605 |

At 100 m: arrivals 0.08 to 0.09 s and 0.13 s late (against 0.55 and 0.90 s at 250 m:
the errors fall by 6 and 7 for a factor 2.5 in element size, i.e. second-order
convergence, which would leave about 0.02 and 0.03 s at 50 m); final slip within 0.3
to 1.1 percent of both references; peak slip rates within 1 to 2 percent of Dunham's
MDSBI and 6 to 8 percent of SPECFEM3D (the references differ by 1 to 7 percent among
themselves). Time series, RMS difference over 0 to 15 s relative to the reference: slip
1.1 / 2.8 / 4.9 percent at the three stations (Dunham against Kaneko: 0.2 percent);
slip rate 3.5 percent at the hypocentre, 57 and 83 percent at the outer stations, where
the sharp rupture-front pulse arrives 0.10 and 0.17 s late (the best-fitting shift), so
that misfit is mostly the arrival delay. The first-order scheme at 100 m (section WP8)
had the (9, 7.5) arrival at 5.02 s; the second-order run's 4.81 s confirms the gain.
The rupture-time grid (tpv101_rt.dat) shows a 43 ms asymmetry between (-9, 7.5) and
(9, 7.5) km, from the half-element offset of the sampling points relative to the
nucleation centre.
Status: TPV101 is reproduced at 100 m to within about 0.1 s in arrival, 1 percent in
slip and a few percent in peak slip rate, converging at second order; a 50 m run would
close the remaining arrival gap. The driver's default is still the first-order scheme so
that the prototype reference test is unchanged; use FD3D_NL=1.

### Speed, step S1: profile of the 3-D step, active-set Jacobi (2026-10-26)

Profile (fd3d_test tpv101 with FD3D_PROF=1, second order, one core): at 500 m over 6 s,
per step 3.1 ms in the known part (history convolution), 56 ms in the local solves,
0.7 ms in finishing; 27.5 Jacobi sweeps per step, each solving every one of the 3744
cells (103,000 local rate-and-state solves of 7.7 Newton iterations per step). So the
local solve, not the convolution, dominated.
Active set: after the first sweep, a cell is recomputed only if its own rate or one of its
3 x 3 stencil neighbours changed by more than 1e-16 relative in the previous sweep (an
unchanged known part gives an unchanged solution; Newton restarted from a nearby guess
changes the last bits even for unchanged input, which must not keep a cell active).
FD3D_NO_ACTIVE=1 switches it off. Results: local solves per step 103,000 -> 16,300 at
500 m (solve 56 -> 7.0 ms per step), 6 times faster per step; at 250 m over 8 s per step
28.7 ms known part, 43 ms solve (28 percent of the cells active on average), 3.9 ms
finishing. The reference tests are unchanged to the printed digits (tpv3, tpv101, mirror
differences identical to before). BP5-FD at 2 km, first event: 21.2 s instead of 70 s of
wall time, 2791 steps and peak 3.814 m/s as before, mean slip 1.9380 against 1.9378 m
(the quasi-steady hand-back test is sensitive at the 1e-4 level).
MPI plan (decided 2026-10-26: MPI only, no OpenMP, to match rsf_solve's
parallelism): the history convolution is distributed by wavenumber slabs (each rank
owns a block of kx rows of the half spectrum: its part of the tables and history rings,
so memory also divides by the number of ranks); the local solves by blocks of fault
columns along strike with a one-column halo exchanged per Jacobi sweep; between the two,
a slab-decomposed 2-D FFT with one all-to-all transpose each way per step. The surface
tables are already per along-strike wavenumber and follow the same slab split. Results
must be bit-identical for any number of ranks (sums over lags per wavenumber in the same
order, local solves identical), which is the test.

### Speed, step S2: MPI in the 3-D marcher and in rsf_solve (2026-10-26)

MPI only (no OpenMP), as rsf_solve. fd3d.c:
- tables and history: the stored half spectra (W_hat, the history ring) are split by
  blocks of kx rows (fd3d_tab: xr0, nxr; rank r keeps its rows), so memory divides by
  the number of ranks; each step sums the history over its rows and one
  MPI_Allgatherv assembles the full half spectrum, after which the inverse FFT is done
  on every rank (cheap against the history sum);
- table construction: lags in blocks over the ranks (W[l] = S(l) - S(l - 1) - Ks dt,
  so each rank also evaluates S(la - 1)), one MPI_Alltoallv delivers every rank its
  rows; the first-lag stencil is broadcast from rank 0;
- local solves: blocks of fault columns (fd3d: c0, nc), the rates gathered after every
  Jacobi sweep (MPI_Allgatherv) and the convergence test reduced (MPI_Allreduce MAX);
  Jacobi updates depend only on the previous sweep, so the result does not depend on the
  partition;
- the opening layer and the full surface run replicated on every rank on top of this
  (correct, no memory saving yet); long steps (-fd_kmax3) are refused with several ranks.
fd3d_set_comm(comm) selects the communicator for the tables created next; without it, or
on one rank, no MPI calls are made.
rsf_fd.c: the one-rank restriction is lifted for 3-D faults (2-D stays on one rank); the
state and the slip-rate record are copied to every rank for a 3-D phase (VecScatter to
all) and written back afterwards; the exact-statics callbacks (Is, In) fill their own
rows and gather the result; the static gate sums over the own rows of Is; station files
are written by rank 0. On one rank read-only access is used where the QD vectors are
only read, so the QD integrator sees exactly what it saw before.
Checks: fd3d_test tpv101 (500 m) on 1, 2, 3 and 4 ranks gives bit-identical rupture-time
grids; tpv3, mirror, layer, surf and q2d pass on 3 ranks; BP5-FD at 2 km in rsf_solve on
3 ranks gives station files bit-identical to 1 rank. run_tests.sh now includes the
1-against-3-rank bit-identity check (skipped without mpirun). QD bit-identity harness,
run_tests.sh, test_fd_sequence.sh, test_fd3d_gate.sh, test_fd3d_dip.sh: PASS.
On one rank the results equal those of the previous code to roundoff: fd3d_test tpv101
and mirror are bit-identical, while BP5-FD at 2 km first differs at step 59 by 7e-11
relative, which the nearly arrested tail amplifies to 2789 instead of 2791 steps and a
mean slip of 1.9376 instead of 1.9380 m (peak and arrivals unchanged). A hunk-by-hunk
bisection places it in the history-sum block, and it persists with the old loop text
restored, so it comes from code generation (fused multiply-add contraction in the
complex products), not from a change in the arithmetic.
Speed-up measurements need a multi-core machine (the sandbox has one core).

### 3-D stepovers, step P1: two parallel planes in the marcher (2026-10-26)

fd3d.c, struct fd3d_pair: two marchers on the same table (one lattice; elements outside a
segment locked), plane 1 at normal offset W from plane 0. Cross tables (shear along the
slip and normal traction, both directions, built like the self tables: split by kx rows
and by lags over the MPI ranks) from fd3d_rect_ramp_tensor at x3 = +-W. The cross
interaction enters the known part (lags >= 2 of the other plane's history plus the
static part of its slip); within one step the planes do not interact, which holds when W
exceeds the P-wave reach of a step (the cross first lag is checked at creation and must
vanish). Normal-stress coupling as for the surface: sigma = sig0 - tn. Without exact
statics the cross statics come from the tables (a version with interact's Is and In for
both planes is needed for rsf_solve).
Checks:
- fd3d_test pair: plane 0 slips at a prescribed rate for 4 steps, plane 1 at rest,
  first-order scheme (exact for a piecewise-constant rate): shear and normal traction on
  plane 1 equal the direct sum of exact ramp responses to 7e-14 relative over 40 steps
  (W = 1000 m, 500 m elements); the same on 3 MPI ranks.
- fd3d_test stepover <W> <dx> <tend> <d0> [mu_s]: two vertical strike-slip segments of 28
  x 12 km, overlap 5 km, whole space, slip weakening (mu_d 0.51, sigma 33.3 MPa, tau0 20
  MPa, slip path), normal-stress coupling, nucleation by an overstressed 6 x 6 km patch.
  Case-D strength (S = 1.65, d0 = 0.25 m, 500 m): no jump for W = +-500 to +-4000 m.
  Case-B strength (mu_s 0.645, S = 0.49):

| W | 500 m elements | 250 m |
|---|---|---|
| +500 | jump at 4.40 s, 26.0 km of segment 1 ruptured | |
| -500 | jump at 4.84 s, 26.5 km | |
| +1000 | triggered at 5.63 s, no propagation | |
| -1000 | triggered at 4.98 s, 0.5 km | triggered at 4.84 s, no propagation |
| +2000 | not triggered | |
| -2000 | triggered at 6.06 s, no propagation | |
| +-3000 | not triggered | |

  Negative W unclamps segment 1 in the overlap (sigma down to 29.6 to 30.7 MPa against
  up to 37 MPa for positive W), i.e. it is the dilational step, and it triggers earlier
  and at larger widths, as in Harris and Day. Jump widths are smaller than in their 2-D
  results: finite depth (12 km), whole space, and 2 to 3 elements per cohesive zone at 500
  m; a resolution and depth study is next. The 3-rank run is identical.
Next: two-plane faults in rsf_solve (setup from the geometry, exact Is and In for both
planes, the hand-over), then QD against FD stepover sequences in 3-D.

### 3-D stepovers, step P2: two planes in rsf_solve; the side convention (2026-10-27)

rsf_fd.c, fd3d_setup_pair: a geometry whose 3-D squares lie on two parallel planes (strike
slip) is put on one lattice along strike and by depth; cells of a plane without a patch are
locked. Whole space, or half space by the mirror image on both planes (vertical planes
reaching the surface; fd3d_pair now accepts mirrored marchers, receivers at the mirrored row
offset; fd3d_test pair 1 checks it exactly, 4e-13). Exact statics for both planes:
fd3d_pair->static_fn (interact's Is over both planes' slips, once per step; each marcher's
static part is taken from it and the cross tables' static part is skipped) and, with
-calc_sigma_dot, static_n_fn (-In, tension positive). fd3d_run_phase_pair steps both
marchers (fixed fine steps, quasi-steady hand-back over both planes), combined element
index p N + i for the record, stations and hand-back; the one-plane phase is unchanged.
Static gates (whole space, 16 x 8 squares of 1 km per plane, 2 km apart, 4 km overlap):
tables against Is within planes 3.4e-10, across 1.1e-11; cross normal traction against -In
4.7e-12; with the mirror 3.8, 3.0 and 5.2 percent (the mirror's static error).
The side convention, found by the normal gate: the kernels take slip as the motion of the
+x3 side, interact as that of the side its normal points to. Shear checks cannot see a
mismatch (the slip and the traction both change sign), the normal traction can: the first
gate came out at exactly 2. An Okada-against-Tada check (fs3d_static.okada_stress) confirmed
the kernels; x3 is now measured along interact's normal. The virtual surface for dipping
faults (step B2) uses the same rule: fsign now includes the side sign, computed in the
surface code's own frame (a message is printed when it is -1); the dipping test geometry
already had +1, its results are unchanged.
test_fd3d_pair.sh (about 30 s): the whole-space gates at 1e-8 and a half-space phase on 1
and 3 MPI ranks with identical station series.
First sequences (two segments of 30 x 15 km, 1 km squares, 2 km apart, 5 km overlap, half
space, a = 0.006 / b = 0.016 velocity weakening between 2 and 12 km depth, dc 0.06 m, sigma
50 MPa, Vpl 1e-9 m/s):
- FD with -calc_sigma_dot: 21.64 yr segment 1 alone (mean slip 1.34 m), segment 2 23 days
  later (1.36 m); 131.56 yr segment 2 alone (1.35 m), segment 1 6 days later (1.40 m): no
  dynamic jump at 2 km, delayed triggering instead. 5 to 8 minutes per event (2000 to 15000
  fine steps per phase, mostly the slow tail).
- QD with -calc_sigma_dot stops at 118 yr in the QD integrator (rsf_domain_check:
  rejection storm), with or without -limit_sigma: a QD-side issue, not touched here.
- QD without normal-stress evolution: pairs of events 21.75 / 21.98 yr, 118.54 / 118.82 yr,
  215.16 / 215.39 yr (each about 0.5 m of system-mean slip, one segment at a time, 85 to 100
  days apart).
A like-for-like FD run without normal-stress evolution follows (step P3).

### 3-D stepovers, step P3: QD against FD on the same stepover (2026-10-27)

The P2 model without normal-stress evolution in both runs (-calc_sigma_dot off), stations
at the centre of each segment (patches 231 and 681, 7.5 km down, mid strike); event times
and coseismic slip at the stations:

| | segment 1 | segment 2 | delay | recurrence |
|---|---|---|---|---|
| QD, cycle 1 | 21.748 yr, 2.49 m | 21.983 yr, 2.77 m | 86 days | |
| QD, cycle 2 | 118.541 yr, 2.74 m | 118.817 yr, 3.02 m | 100 days | 96.8 yr |
| FD, cycle 1 | 21.748 yr, 2.92 m | 21.900 yr, 3.23 m | 56 days | |
| FD, cycle 2 | 132.581 yr, 3.19 m | 132.664 yr, 3.47 m | 29 days | 110.8 yr |

(QD cycle 3: 215.155 / 215.386 yr.) In both, a 2 km stepover stops every rupture and the
second segment fails weeks to months later by delayed triggering. Fully dynamic ruptures
have 15 to 17 percent more slip, which lengthens the recurrence by 14 percent and shortens
the delay before the second segment fails (56 and 29 days against 86 and 100). The FD run
costs 70 to 220 s of wall time per dynamic phase; most of each phase is the slow tail, as
the hand-back waits for the peak rate to fall below -fd_back_vmax (0.5 vsw) and quasi-steady
behaviour (-fd_back_eps): the long-step solver (item 2) is the next speed item.
Next: narrower steps (1 km and below, with 500 m elements) and the jump statistics over
longer sequences; Newton-Krylov long steps in 3-D.

### Speed, steps L1 and L2: long steps by Newton-Krylov; hand-back by traction difference (2026-10-27)

L1. fd3d_step_k (k = 2 .. 64 fine steps per step, rate and state) can now solve each long
step by Newton-Krylov instead of the damped Jacobi iteration (f->nk, -fd_nk 1, FD3D_NK=1 in
tests): F(V) = Hc + B_k V - S(V) = 0, Newton with backtracking on |F|_2, GMRES(40) with up to
4 restarts, right-preconditioned by the local Jacobian diag(kd - S'). It converges, but on
the BP5-FD tail at 2 km it lands, like the Jacobi iteration, on solutions whose peak rate
jumps by more than a factor of two from a two-step start (e.g. 0.03 to 0.13 m/s at an
arrest edge), which the step check rejects: 2661 retries in 2790 steps, the same station
results as fixed steps (peak rates within 1 percent, slip within 1e-4 m) but 110 s instead
of 28 s. So the obstacle to long steps in 3-D is not the linear solver: at arrest edges the
long-step equations themselves have only the fast root (the step is longer than the local
time scale of the velocity-weakening cells). Long steps stay off by default; -fd_nk is kept
for experiments.
L2. A hand-back that measures what matters (-fd_back_dyn <Pa>, -fd_back_nwin, default off):
once the peak rate is below vsw, the fully dynamic traction is compared with the
quasi-dynamic one, tau0 + Is delta + load - eta V (exact statics, the radiation-damping
term of the QD formulation), and the phase ends after back_nwin steps (default 10) with
the largest difference below back_dyn everywhere. From then on the QD integrator
reproduces the phase. BP5-FD at 2 km, first event: with 10 kPa the phase ends at 336 s
instead of 805 s (wall 11 s instead of 29 s), and the afterslip that follows in QD matches
the reference at three stations to 1e-4 m (6.9335 against 6.9336 m at 3e4 s; 6.6442
against 6.6453 m). With 1 kPa the criterion is not met before the quasi-steady test ends
the phase (same as before). Two planes (stepover sequence of P2): with 10 kPa the dynamic
phases take 27 to 60 s of wall time instead of 70 to 220 s; the afterslip then exceeds
vsw again and opens short slow phases, so the total gain is about 3; the second segment
again fails at 21.901 yr (as with the default), the second cycle starts at 132.31 instead
of 132.58 yr (the sequence is sensitive at that level). Requiring the peak rate below
back_vmax (0.5 vsw) as well removes the gain (504 s instead of 539 s for the first
phase), so the criterion uses vsw.
Recommendation for 3-D sequences: -fd_back_eps 0.05 -fd_back_dyn 1e4 (about 1 percent of
the stress drop in these models).

### Speed, step L3: re-entry hysteresis and new 3-D defaults (2026-10-27)

After a hand-back the afterslip can exceed vsw again and open slow dynamic phases (peak
rates near 1e-3 m/s), which QD reproduces equally well. Now, after a phase the QD-to-FD
switching threshold is raised to -fd_reentry times vsw (fd->vsw_eff, used by the event
indicator in rsf_solve.c) until the peak rate has fallen below vback, then it returns to
vsw. A first version reset at back_vmax (0.5 vsw) too early: the rate had dipped below it
at the hand-back and the next phase opened anyway.
New defaults for 3-D (2-D unchanged; each can be overridden): -fd_back_eps 0.05,
-fd_back_dyn 1e4, -fd_reentry 10.
Stepover sequence of P2 (no normal-stress evolution), with the new defaults against the
previous ones (fixed quasi-steady hand-back only):

| | old defaults | new defaults |
|---|---|---|
| phases per two-segment cycle | 3 to 4 (re-entries) | 2 |
| wall time per dynamic phase | 70 to 220 s | 34 to 40 s |
| cycle 1: segment 1 / segment 2 | 21.748 yr 2.92 m / 21.900 yr 3.23 m | 21.748 yr 2.92 m / 21.900 yr 3.22 m |
| cycle 2: segment 1 / segment 2 | 132.581 yr 3.19 m / 132.664 yr 3.47 m | 132.268 yr 3.14 m / 132.268 yr 3.46 m (station window; the dynamic phases at 132.272 and 132.363 yr) |

(slip at the segment-centre stations). The first cycle is the same to the printed digits;
the second starts 0.3 yr (0.3 percent of the recurrence) earlier, within the sensitivity
seen between equivalent runs (e.g. 132.31 yr with the traction criterion alone), and the
event slips agree to 2 percent. Overall about 5 times less wall time per cycle.
On BP5-FD at 2 km the first event with the new defaults (no flags) gives the run of L2:
phase 336 s instead of 805 s, afterslip at the stations within 1.1 mm of the old defaults
over the following 3e4 s.
A stall found by test_fd3d_pair.sh: two planes in a half space with -calc_sigma_dot; after
a phase ended early by the traction criterion, the QD integrator resumed with the event
handler's own step (15 s, the pre-event step) instead of -fd_dt_restart, the trial state
overflowed, the error estimate became NaN and the integration never advanced. The FD
post-event hook now also sets TSSetPostEventStep(dt_restart) (3-D only, so 2-D runs are
untouched); with -fd_back_dyn 0 the stall did not occur, and the 2-D sequence test is
unchanged either way. All regressions and the QD bit-identity harness pass.

### 3-D stepovers, step P4: 500 m elements, steps of 1 km and 500 m; slow phases (2026-10-28)

Model: two segments of 30 x 15 km in 500 m squares (1800 each, one lattice of 110 x 30),
5 km overlap, half space, a = 0.006 / b = 0.016 between 2 and 12 km depth and 2 km from the
ends (a = 0.025 elsewhere), dc 0.06 m, sigma 50 MPa, Vpl 1e-9 m/s, steady state at the plate
rate with mild noise; stations at the segment centres; -ts_rk_type 3bs (the default RK
scheme stopped in the first coseismic QD phase with a rejection storm at this resolution;
the QD side, untouched here).
QD, 320 yr (slip at the stations; segment 1 always first):

| step | cycle 1 | cycle 2 | cycle 3 | cycle 4 |
|---|---|---|---|---|
| 1 km: delay of segment 2 | 21.4 days | 11.0 days | 11.3 days | 11.3 days |
| 500 m: delay of segment 2 | 1.12 days | 0.57 days | 0.60 days | 0.60 days |

(onsets from stepover_events.py; an earlier reading with a 0.01 yr slip window reported
the 500 m step's cycle 2 as one event: the onsets are 13.7 h apart)

(segment 1 2.3 to 2.6 m, segment 2 2.8 to 3.0 m; recurrence about 94.5 yr for both).
FD, first cycle (dynamic phases with the end times of the hand-back):

| step | segment 1 | segment 2 | delay | QD delay |
|---|---|---|---|---|
| 1 km | 20.77988 yr, 1.23 m mean slip, 2.3 m/s | 20.80232 yr, 1.30 m, 3.4 m/s | 8.2 days | 22 days |
| 500 m | 21.45260 yr, 1.23 m, 2.4 m/s | 21.45301 yr, 1.38 m, 3.7 m/s | 3.6 hours | 2 days |

No dynamic jump in either: each FD rupture stops at the step and the other segment
fails later, but much sooner than in QD (8 days against 22 at 1 km, hours against days at
500 m); at the 1 km step the coseismic slip at the stations is 2.83 and 3.21 m in FD against
2.34 and 2.83 m in QD.
Slow phases. At 500 m the first FD runs stalled: after segment 1 the run re-entered the
dynamic mode for segment 2's slow nucleation, with rates just above vsw for days, and the
traction criterion (L2) applied only below vsw. It now applies below the re-entry threshold
(reentry vsw, 1e-2 m/s by default): whenever the FD and QD tractions agree to back_dyn, QD
carries the phase, and the next dynamic phase opens above 1e-2 m/s. The runs then show a
10-step probe phase at each nucleation (handed back at once), then the dynamic rupture
(880 to 1211 steps, 100 to 160 s of wall time at 500 m on one core, instead of 3185 steps and
415 s for the first rupture before). BP5-FD at 2 km with this: phase 150 s (13 s of wall
time), afterslip over the next 3e4 s within 0.8 mm of the original defaults.

### 3-D stepovers, step P5: compressional against dilational (2026-10-28)

Same model as P4, step 500 m on either side (segment 2 at x = +500 m or -500 m).
- Without normal-stress evolution the two senses are identical to all printed digits (the
  shear interaction of parallel planes is even in the offset).
- Which sense is which, measured: a station in the overlap on segment 2 (patch 1960, 2.5 km
  into the overlap, 5.25 km deep) in QD with -calc_sigma_dot: for x = -500 m the normal
  stress drops from 50.04 to 49.60 MPa with segment 1's event (unclamping): -500 m is the
  dilational (releasing) step, +500 m the compressional one, as inferred from the kernel
  frame (P1).
- With normal-stress evolution (-calc_sigma_dot 1; QD needs -ts_rk_type 3bs here):

| 500 m step: delay of segment 2 | QD cycle 1 | QD cycle 2 | QD cycle 3 | FD cycle 1 |
|---|---|---|---|---|
| compressional (+500 m) | 11.1 h | 5.8 h | (stopped at 210 yr) | 1.0 h |
| dilational (-500 m) | 26.0 h | 15.1 h | 15.7 h | 3.1 h |
| no normal-stress evolution | 26.8 h | 13.7 h | 14.5 h | 3.6 h |

  (onsets from stepover_events.py: QD from the station series, FD from the phases; FD
  segment 1 at 21.55277 and 21.42881 yr, mean slip 1.24 and 1.23 m, peak 2.4 m/s; segment 2
  1.38 and 1.39 m, peak 3.7 m/s.)
Reading: no rupture jumps the 500 m step, in QD or FD, in either sense. The second segment
fails sooner after a compressional step than after a dilational one, in QD (6 to 11 h
against 15 to 26 h) and in FD (1.0 against 3.1 h), and the dilational case is close to the
case without normal-stress evolution. So in these rate-and-state sequences the clamped
side fails sooner, opposite to the usual intuition for dynamic jumps: unclamping lowers the
frictional strength, but it also lowers the strength rate and lengthens the nucleation,
which governs delayed triggering. FD shortens all delays by a factor of 4 to 11. (An
earlier reading with a 0.01 yr slip window had reported the dilational QD cycle 2 as one
event; the onsets are 15.1 h apart.) Full FD sequences for both senses (about an hour each on one
core at 500 m) are workstation runs; with -calc_sigma_dot the QD part is also about 1.5
times slower than without.

### Speed, step S3: the virtual surface under MPI (2026-10-28)

The full virtual surface (dipping faults, B2 to B8) ran replicated on every rank. Now:
- its tables (surface-surface T2, fault-surface Tfs and Tsf: W lags, statics, first lag) are
  kept for each rank's block of along-strike wavenumbers only (ly->k0, ly->nk), so their
  memory divides by the number of ranks (they dominate: 2.2 GB for TPV10 at 500 m);
- the products with them (lxp_apply, surf_apply_rows) run over the own wavenumbers, and the
  partial spectra are summed over the ranks (MPI_Allreduce) before each inverse FFT along
  strike (known parts, the fault's view of the surface in each outer iteration, the
  surface's right-hand side, each inner Jacobi sweep of the surface, the finish);
- the tables are built one row pair at a time, so the temporary memory is O(L Mx) instead
  of a real-valued copy of all tables (which had been as large as the tables).
The kernel evaluations of the build are still done on every rank (each needs all offsets
of its pairs for the FFT along strike); splitting them needs an all-to-all of the tables
and is left for when build time matters. The history rings stay full (small).
Checks: fd3d_test surf and q2d unchanged; TPV10 at 1 km bit-identical to the previous
code and between 1 and 3 ranks (now in run_tests.sh, with mpirun); all regressions and
the QD bit-identity harness pass.

### QD side: the rejection storm (2026-10-28)

The storm with the default Runge-Kutta scheme (P4) is not a step-size problem: the
step-size controller halves dt down to 1e-323 s and every trial stage still fails, because
the right-hand side at the accepted state is already NaN. The previous step had accepted a
state whose slip rate, 2 v0 exp(-psi/a) sinh(tau/(a sigma)), was absurd but whose arguments
were inside the domain check's overflow bounds (|tau/(a sigma)| and |psi/a| below 600); the
elastic interaction of that rate then overflows (patch 2261 of the 1 km step model, tau
NaN in every stage). The domain check is applied to the stages, not to the accepted
combination, so nothing caught it.
New option -domain_check_vmax <m/s> (rsf_engine.c, rsf_domain_check; default 0, off, so
the QD path is unchanged): trial states whose slip rate (computed in logs) exceeds the
bound are out of domain. With -domain_check_vmax 100 the default scheme runs the 1 km
stepover model through the first events (onsets 20.7792 and 20.8384 yr, as with 3bs:
20.7799 and 20.8384). RSF_DEBUG_DOMAIN=1 prints why a state is rejected (diagnosis only).
QD bit-identity harness: PASS (the option is off by default). Suggestion for Thor: a
default of a few hundred m/s would be physically safe.

### 2-D non-parallel segments, step N1 (2026-10-28)

fd_tables.c: pairs that are not parallel with equal elements (bends, branches, the mirror
image of a dipping segment) get dense tables (fd_pair_build_dense, also selectable with
FD_FORCE_DENSE=1 for tests): for every (receiver, source) element pair the same columns
as the Toeplitz tables (closed form, then the large-time series), receiver centre in the
source element's frame, traction projected on the receiver; the window rule is the same.
fd_pair_W_dense and fd_pair_static_dense return them directly, so the cumulative kernels
and the static operators need no change. fd_march.c: with dense pairs a real-space ring of
the source slices is kept (fd_sys: histr, ndense) and fd_sys_history sums dense pairs
directly over the lags; coarse history skips dense pairs (they use the fine ring), the
partitioned convolution is switched off when any pair is dense. rsf_fd.c: the
non-parallel check is gone; antiplane half-plane images are built generally (mirrored
segment in reversed order, tangent (-s_x, s_y), as before for vertical segments), so
dipping segments in a half plane are allowed; the setup prints which pairs are dense.
Checks:
- test_fd_dense (C) against test_fd_dense.py (prototype inplane.W_table and
  antiplane.W_table_ap), kinks of 30 and -45 degrees, in-plane and antiplane, static
  blocks and lags 1, 2, 5, 20, 60: 2e-10 relative (in run_tests.sh).
- Harris-Day stepover (fd_dynamic hd 500 200 10) with all pairs dense against the Toeplitz
  pairs: traces equal to 2.6e-11 relative, final slip 1.593414 m in both; 18 times slower.
- rsf_solve, 2-D in-plane single fault (200 m, rate and state), bent at its centre:
  no bend: first event 24.861 yr, 900 steps, peak 1.028 m/s, mean slip 0.8465 m;
  1e-4 degree bend (dense cross pairs): 24.861 yr, 897 steps, 1.027 m/s, 0.8441 m (the
  0.3 percent difference is the window tolerance 1e-2 truncating the pairs differently);
  10 degree bend: 23.802 yr, 855 steps, 1.000 m/s, 0.7880 m.
Costs: a dense pair costs L nr ns per step and to build; fine for bends and branches of
up to about a hundred elements per segment at the default tolerance, slow with -fd_tol
1e-4. Truncating each pair's tail separately to save build time changed the Harris-Day
result (1.46 against 1.59 m final slip) and was not kept. Segment detection split a
1e-4 degree kinked half into 71 + 3 elements (harmless, one more pair).

### 3-D faults of any orientation, step G1: several planes in the marcher (2026-10-28)

fd3d.c, struct fd3d_multi (up to 8 planes, whole space): each plane p is an fd3d marcher
on its own table, cells (i, j) with centre O_p + (i + 1/2) dx e1 - (j + 1/2) dx e2 (frame
rows e1, e2, e3 = e1 x e2 of any orientation; slip of the +e3 side along e1 or e2, shear
traction d . sigma . e3, normal traction e3 . sigma . e3, tension positive). Cross
interactions are dense tables (receiver cell x source cell x lag) from
fd3d_rect_ramp_tensor in the source cell's frame, rotated to global and projected on the
receiver; window past the S arrival from the farthest cell (W vanishes in 3-D). Unlike
the stepover pair, the current-step cross term K1 = S(dt) is kept (it is not small where
planes meet: bends, branches): it is solved by a fixed point between the planes around
the planes' own local solves (7 iterations at a seam, 1 to 2 when the planes are apart).
History of each plane in a real-space ring (the pushed slices: the step's midpoint rate
with the second-order scheme). Optional exact statics over all planes (static_fn,
static_n_fn) as for the pair. Receivers within 1e-9 dx of a source plane are put in it
(rotation round-off).
Checks (fd3d_test multi, multipair; in run_tests.sh):
- a slip-weakening fault of 24 x 12 cells split into two planes of 12 x 12 reproduces the
  single plane: strike slip 2.7e-11 relative in V over 55 steps (cross first lag kept,
  7 iterations), dip slip 5.4e-12; rigidly rotated (strike turned 35 degrees, dip 30 or 60
  degrees): 1.5e-8 (strike slip; round-off of the rotations amplified by the rupture) and
  3.9e-11 (dip slip);
- parallel planes 1 km apart, prescribed slip: tractions equal to the Toeplitz pair (P1,
  checked against interact) to 5e-14 (shear) and 1e-13 (normal; the pair's frame has the
  opposite e3, hence the opposite normal sign, as expected);
- bends: turning the second half by 10 and 30 degrees about the vertical lowers the mean
  slip from 1.0345 m to 1.0266 and 0.9511 m; a dipping second half that meets the first
  only at the surface point is not ruptured (geometrically disconnected), as expected.
Cost: a dense pair costs L nr ns per step and to build (fine for faults of up to about a
thousand cells each). One MPI rank for now; no free surface yet (whole space). Next:
rsf_solve integration (planes from the geometry, exact Is and In, the phase), then the
free surface for non-vertical planes (the virtual surface with several faults).

### 3-D faults of any orientation, steps G2 and G3a: rsf_solve, half space (2026-10-28)

G2, rsf_fd.c (fd3d_setup_multi, fd3d_run_phase_multi): a geometry whose squares lie on
several planes is split into planes (parallel normal and zero offset); two parallel planes
with strike slip still go to the Toeplitz pair (P2: half space, MPI), everything else to
fd3d_multi. Frame per plane: e1 = interact's strike vector, e3 = interact's normal,
e2 = e3 x e1, so the kernels' +e3 side is interact's positive side (the P2 lesson); slip
along e1 (strike slip) or e2 (dip slip, sign sgn3 = sign(e2 . t_dip)); the marcher's slip,
rate and shear traction are sgn3 times interact's. Each plane gets its own lattice (rows
along -e2) and table, cells without a patch are locked. Exact statics from Is (all planes'
slips) and, with -calc_sigma_dot, -In. Static gate: self tables against Is, the dense
cross statics against Is and the cross normal statics against -In. One MPI rank for this
path.
A bug found on the way: the planes' fixed point repeats each plane's local solve, which
advances the rate-and-state variable to the end of the step; repeats must start from the
state at the beginning of the step (fixed in fd3d_multi_step; slip-weakening tests could
not see it).
G3a, half space for vertical strike-slip planes reaching the surface: each plane carries
the free-surface image (fd3d mirror, table of 2 nz rows), and the dense cross tables add
each source cell's image (mirrored centre, same frame and slip), the same approximation as
the one-plane mirror (static deviations of a few percent from Okada's half space; the
static part itself is exact through Is). Dipping planes in a half space need the virtual
surface for several faults (G3b, not done).
Checks:
- fd3d_test multi with images (fd3d_create2 mirror): split fault against one plane
  1.4e-11 relative in V, rigidly turned 35 degrees 9.5e-9;
- test_fd3d_multi.sh: a vertical strike-slip fault of two 12 x 8 segments of 1 km, the
  second turned by 30 degrees: gates 3.4e-9 (within planes), 6.1e-10 (across), 3.0e-9
  (normal across, -In); turned by 0.001 degree (two planes, junction coupling kept) the
  stations equal the straight one-plane run to 1e-10 m/s (printed precision) in a whole
  and a half space; the 30 degree bend runs (half-space gates 3.8, 2.0 and 4.3 percent,
  the images' static error).
Not yet: MPI for several planes; dipping planes in a half space (G3b); a more efficient
cross coupling for planes with a common strike (Toeplitz along strike, dense down dip,
as the surface tables).

### 3-D faults of any orientation, step G3b: dipping faults in a half space (2026-10-28)

fd3d.c, struct fd3d_msurf: several faults sharing the strike direction x and one
along-strike lattice (same nx and origin; each with its own dip, top line, rows and slip
sign) with one virtual surface. The surface (graded-row machinery of B2 to B7: tables,
state, rings) lives in the first fault's layer; each further fault gets only its
fault <-> surface tables (fd3d_surf_create_rows with the surface-surface block skipped).
Fault <-> fault: the dense whole-space tables of fd3d_multi (the virtual surface provides
the free surface for them as well), including the current-step term at a junction.
fd3d_msurf_step generalises fd3d_step_surf: known parts from the surface, all faults and
the fault-fault tables; then the outer iteration over all faults' local solves (state
variables kept at the start of the step through thnew) and the surface's zero-traction
Jacobi solve with all faults as sources; then the rings.
rsf_fd.c, fd3d_setup_msurf: in a half space, several planes with dip slip or any dipping
plane go this way: local frame x' = strike of patch 0, y' = z x x'; each plane's up-dip
direction u in (y', z), dip angle atan2(u_z, u_y) (0 to 180 degrees), down-dip rows from its
top line; slip sign = sign of interact's normal times sign of its slip direction in the
kernel frame, so that the marcher's slip is interact's (sgn3 = 1); surface rows of dx/m
(-fd_surface_m, stability band of B5) on the lattice through plane 0's top line, margins
-fd_surface_ext (default the largest nz). Exact shear statics from Is over all faults,
normal statics from -In (-calc_sigma_dot).
Checks:
- fd3d_test msurf (run_tests.sh): a buried fault dipping 60 degrees (16 x 8 cells of 500 m,
  slip weakening) split along dip into two faults on one surface reproduces the one-fault
  surface code: 1.5e-12 (dip slip), 1.2e-12 (strike slip) relative in V; the same single
  fault through fd3d_msurf: 3.7e-15; lower half dipping 45 or 30 degrees runs (listric).
- test_fd3d_msurf.sh: rsf_solve, a buried thrust (dip 30, 8 x 8 cells of 1 km, rate and
  state), straight (one-fault surface path) against a 0.001 degree kink at mid depth (two
  faults, several-fault path): stations agree to 4.7e-7 of 0.034 m/s (1.4e-5, the kink's
  own effect; tau to 2e-6); lower half dipping 50 degrees with -calc_sigma_dot runs.
Limits: faults must share the strike direction and the along-strike lattice; uniform
surface rows (no grading yet); no extension rows above the surface in the cross tables
(surface-breaking faults: -fd_surface_extend 0, the edge error of B7 applies); one MPI
rank. Two bugs on the way: the test's reference fault had no surface attached
(fd3d_surf_create_rows does not attach the layer; rsf_fd.c and the other tests do), and a
missing plane index in the grouping of fd3d_setup_msurf.

### 3-D faults in a half space, step G4: whole-space dynamics with exact statics (2026-10-28)

The exact free-surface methods cover vertical strike-slip planes (images, G3a) and faults
sharing a strike direction (one virtual surface, G3b). For any other fault system in a
half space, -fd_hs_static 1 runs the several-plane path (G2) without images or virtual
surface: the elastodynamic transients are those of a whole space (no free-surface
reflections), the static part is exact through interact's half-space Is (and In with
-calc_sigma_dot), so the long-term stress transfer that controls nucleation and triggering
is the half space's. It can also be forced for geometries the exact methods cover, which
gives its error (first dynamic phase, seeded rate-and-state rupture, 8 x 4 squares of
1 km; the virtual surface as reference):

| fault | virtual surface: peak, mean slip | -fd_hs_static | whole space |
|---|---|---|---|
| thrust 30 degrees, top 500 m | 1.608 m/s, 0.1024 m | 1.583 (-1.6 %), 0.0988 (-3.5 %) | 1.232, 0.0901 |
| thrust 30 degrees, top 2 km | 1.390, 0.0919 | 1.356 (-2.4 %), 0.0917 (-0.2 %) | 1.232, 0.0901 |
| thrust 30 degrees, reaching the surface | 1.928, 0.1211 | 1.709 (-11 %), 0.1089 (-10 %) | 1.232, 0.0901 |
| vertical strike slip, reaching the surface | 1.318, 0.0913 | 1.313 (-0.4 %), 0.0913 | 1.232, 0.0902 |
| vertical strike slip, top 2 km | 1.227, 0.0903 | 1.227, 0.0903 | 1.232, 0.0902 |

So the exact statics recover most of the half-space effect: within a few percent for
buried faults and vertical strike slip, about 10 percent low for a thrust that reaches
the surface (missing the dynamic reflections near the trace; the reference itself carries
the trace edge error of B7). These are small ruptures (mean slip 0.1 m). A large
surface-breaking rupture (thrust 30 degrees, 16 x 8 squares of 1 km reaching the surface,
a = 0.008 / b = 0.016, seeded over 6 x 4 cells): the virtual surface gives peak 13.4 m/s
and mean slip 3.90 m (218 steps, 138 s of wall time, tables 1.4 GB), -fd_hs_static 4.89 m/s
and 3.30 m (-15 percent), the whole space 4.36 m/s and 1.49 m. At three stations on the top
row: final slip 6.08 / 6.27 / 5.86 m (virtual surface), 5.29 / 6.05 / 4.85 m (-3 to -17
percent, -fd_hs_static), 1.24 / 1.37 / 1.21 m (whole space); peak slip rates 10.2 to
11.6 m/s against 4.5 to 4.7 m/s. So for large ruptures that break the surface the exact
statics still give most of the slip, but the slip rate near the trace, which the free
surface amplifies dynamically, is low by a factor of 2 to 2.5: -fd_hs_static is suitable
for buried faults and for sequences and slip budgets, not for near-trace rupture dynamics
(peak rates, possibly jumps of ruptures that reach the surface). test_fd3d_dip.sh now
also requires -fd_hs_static within 5 percent of the virtual surface for its buried thrust.
A bug found on the way: the several-plane window (history seeding, the quiet hand-back
window) counted only the cross tables, not the planes' own; with one plane it was zero
and the phase ended after one step. It now takes the largest of all windows (G2 runs
seeded from a QD history were affected; the checks started from rest).

### General surface-breaking fault systems, gate 1: how much virtual surface is needed (2026-10-29)

Strategy (A + B, see the discussion of Ando 2016, GJI 207, 833-847): keep the structured
parts (Toeplitz/FFT self tables of planar segments, a structured surface), use Ando's
domain partitioning (F: wavefront strips; I: between the fronts, factorised in space and
time; S: static) only for the dense couplings, possibly with low-rank compression. Gates:
(1) surface extent and resolution, (2) FDPM factors for our kernels, (3) compressibility.
Gate 1, with the existing one-fault virtual surface (B2/B7), the large surface-breaking
thrust of G4 (30 degrees, 16 x 8 squares of 1 km, depth extent 4 km, mean slip 3.9 m):
slip at the end of the phase and peak slip rate at three trace stations, relative to the
default surface (graded rows of 250 m to 1 km, footprint plus 8 km, 1.4 GB):

| surface | stations: slip, peak rate | mean slip, peak | tables |
|---|---|---|---|
| footprint + 4 km | within 0.1 % | 3.911 m, 13.42 m/s | 651 MB |
| footprint + 2 km | +0.1 to +0.9 %, +0.0 to +0.1 % | 3.923, 13.49 | 409 MB |
| footprint + 1 km | +2.3 to +2.8 %, +0.8 to +1.7 % | 4.016, 13.87 | 287 MB |
| 500 m cells at the trace (dx/2), + 8 km (unstable: see H2) | +5.6 to +20 %, +11 to +15 % | 4.173, 14.95 | 502 MB |
| 125 m cells (dx/8), + 2 km | -0.7 to -2.5 %, -2.8 to +0.9 % (against + 2 km at 250 m) | 3.879, 13.42 | 1.2 GB |
| band of +-4 km around the trace only | -1.1 to -3.9 %, -0.1 to -1.0 % | 3.764, 13.11 | 299 MB |
| band of +-2 km | -1.3 to +2.7 %, -9 to -13 % | 3.691, 11.88 | |
| band of +-1 km | -4 to +2 %, -17 to -23 % | 3.698, 10.49 | |

(correction, H2: cells of dx/2 put the surface step ratio cS dt/hs at 1.0, inside the
unstable band 0.85 to 1.05 of B6; that row's errors may be instability, not resolution)
(the reference default is 6.08 / 6.27 / 5.86 m and 10.2 / 10.8 / 11.6 m/s at the stations,
3.901 m and 13.41 m/s overall). So: cells of dx/4 at the trace are needed and enough
(dx/2: errors of 6 to 20 percent; dx/8: within 3 percent); the surface may stop half a
fault depth beyond the footprint (within 1 percent); a band around the trace about one
fault depth wide on each side gives 1 to 4 percent, narrower bands lose the peak slip
rates quickly. FD_SURF_BAND=<m> (environment, experiment only) restricts the surface to
such a band. Not yet tested: deeper faults (the band may scale with depth or with the
rupture's wavelengths), 2-D grading along strike (the columns are uniform at dx/4 here,
which makes the surface cells 14 times the fault cells).
Consequence for 4 to 5 faults (about 20 000 fault cells of 500 m): fine surface cells only
in strips along each trace (Toeplitz along that trace, as now), graded coarser cells
elsewhere; per-fault strips keep the large fault-to-own-surface couplings structured (FFT
along strike), the dense remainder is fault-to-other-faults' strips and the background.
Next: gate 2 (domain partitioning for our rectangular kernels) and gate 3 (compression).

### General surface-breaking fault systems, gates 2 and 3: domain partitioning and compression (2026-10-29)

Scripts in fully_dynamic/h_gates (Python, tada_quad.rect_ramp_stress, 500 m squares, the
time step of the code at CFL 0.5).
Gate 2 (gate2_domain_I.py, gate2_strips.py): for our square sources Ando's partition holds
exactly. With strips bounded by the nearest and farthest point of the source square, the
P strip takes 3 to 4 steps and the S strip 3 to 5 steps; between the strips the ramp
response is a cubic polynomial in t to 1e-13 (relative; degree 2 leaves 2e-4 to 4e-4);
after the S strip it is linear in t (static) to 1e-12. So per source-receiver pair and
component about 15 numbers (two strips of at most 5, four cubic coefficients, the static
slope) replace the present dense window (all lags up to the S passage from the farthest
cell, 46 to 93 lags in the gate-3 blocks, 240 for 60 km): 3 to 6 times less storage in
these blocks and growing linearly with the span. The history sum between the strips can
use running moment sums of each source cell's slip-rate history (O(1) per pair and step),
as Ando's factorised Domain I.
Gate 3 (gate3_ranks.py): fault (16 x 8 squares of 500 m, thrust 30 degrees) to surface
(32 x 32 cells of 250 m) blocks, above the fault's top and 10 km away. Singular-value
ranks at 1e-3 and 1e-5 (relative Frobenius): the wavefront strips (values per step after
the strip start) are full rank (120 to 128 of 128) near and far; the static slope is rank
92 / 120 near and 8 / 14 far; the even cubic coefficients are low rank far (6 to 15), the
odd ones full rank (probably round-off in the monomial basis; not pursued). So low-rank
compression helps the static and between-front parts of well separated blocks, as for the
quasi-dynamic H-matrices, but not the wavefront strips, which set the floor.
Gate 3c (gate3_coarse.py): replacing a 1 km group of 250 m squares by one square with the
mean slip rate is exact for uniform slip (linearity) but, with slip varying by +-50 percent
within the group, the traction history differs by 13 to 31 percent of its maximum at 2 to
20 km (the wavefront shape carries the slip variation); coarse-graining distant sources
in time-domain kernels is not accurate in this simple form.
Consequence for 4 to 5 faults (about 20 000 fault cells of 500 m, graded surface strips of
about 8 000 cells per trace, cells of 125 m at the trace): the couplings of each fault with
its own strip stay Toeplitz along that strike (FFT, as now); the dense cross couplings
(faults with the other faults' strips, strips with strips, faults with faults) at about 15
numbers per pair and component give of the order of 1 to 5 TB, the range of Ando's runs,
3 to 6 times less than dense windows. Without an accurate coarse-graining or a compressible
wavefront representation this stays a distributed-memory (cluster) problem.

### General surface-breaking fault systems, H2: local exact surface, far approximate (2026-10-29)

Question: is it enough that each fault interacts dynamically with the virtual surface near
its own trace, the statics staying exact through Is? Experiment switches in
fd3d_msurf_create (environment, off by default): FD_MSURF_CUT=<m> keeps, for each fault,
only the surface rows within that horizontal distance of its trace (fault-to-surface tables
in all parts, surface-to-fault tables in their dynamic parts), FD_MSURF_TAPER=<m> a cosine
taper beyond the cutoff instead of a hard cut; FD_DEBUG_ITERS prints the outer and inner
iteration counts of fd3d_msurf_step.
Case: two surface-breaking thrusts sharing a strike (G3b), 8 x 4 squares of 1 km, dips 30
and 60 degrees (depth extents 2.0 and 3.5 km), both dipping the same way, the 60-degree
fault's trace 4 or 8 km behind the 30-degree fault's, rate and state (a = 0.008, b = 0.016),
a seed on the 30-degree fault, -calc_sigma_dot; surface cells of 250 m (dx/4).
A first attempt with 500 m surface cells was discarded: cS dt/hs = 1.0 is in the unstable
band; the exact run for 8 km blew up (slip -15 m, 150 m/s).
Traces 4 km apart, slip at four stations (two per fault) at the end of the event, against
the exact several-fault surface (4.018 / 4.441 m on the 30-degree fault, 3.823 / 4.057 m on
the 60-degree fault, peak 8.79 m/s, both faults rupture):

| variant | rows seen (of 46) | 30-degree fault | 60-degree fault | peak | jump |
|---|---|---|---|---|---|
| hard cut 4 km | 32 / 24 | +0.3, +1.2 % | +6.6, +6.4 % | +0.2 % | yes |
| cut 2 km + taper 2 km | | +2.2, +3.2 % | +6.1, +7.8 % | +1.6 % | yes |
| cut 1 km + taper 2 km | 24 / 20 | +3.5, +4.1 % | +3.9, +8.3 % | +1.3 % | yes |
| hard cut 2 km, 1 km | 16 / 16 | not finished in 280 s | | | |
| whole-space dynamics (-fd_hs_static) | none | -42, -44 % | 0 (no slip) | -61 % | no |

Traces 8 km apart: exact 1.719 m mean slip on the 30-degree fault, no jump; hard cut 4 km
1.735 m (+0.9 %), no jump; whole-space dynamics 1.109 m (-35 %), no jump.
Iterations per step (outer, inner Jacobi sweeps; inner capped at 500): exact 6.5 / 150,
hard cut 4 km 12 / 360 to 410, hard cut 2 km 17 to 21 / 430 to 550, cut 1 km + taper 2 km
10 / 250: hard cuts make the surface-fault fixed point converge slowly (the truncated
coupling is no longer consistent), a taper helps.
Reading: without a dynamic free surface the jump outcome changes (at 4 km the second
fault ruptures in the exact run and stays locked with whole-space dynamics), so the free
surface is required for jump questions near the surface; a surface restricted to about one
fault depth around each trace keeps slips within 1 to 8 percent, peak rates within 2
percent and the jump outcome, in this geometry. One geometry, small faults; the tapered,
local surface is the candidate for an efficient method (H3), to be checked on more
geometries (different strikes need the 2-D surface grid).

### General surface-breaking fault systems, H3: validating the local surface (2026-10-29)

The table truncation of H2 (FD_MSURF_CUT) leaves an inconsistent system and slowed the
surface-fault iteration by large factors (a 45/75-degree pair with cut 2 km + taper 2 km did
not finish in 290 s against 82 s exact), so it is not a way to save time. A consistent local
surface instead removes surface rows: FD_SURF_BAND=<m> in fd3d_setup_msurf (environment,
experiment) keeps only the rows within that horizontal distance of any fault's trace; all
couplings among the remaining rows are kept.
Cases (two surface-breaking thrusts sharing a strike, 8 x 4 squares of 1 km, the second
fault's trace 4 km behind the first's, dips as listed, seed on fault 1 unless marked, surface
cells 250 m; band 3 km keeps 36 to 37 of 45 to 47 rows; mean slip at the end of the first
dynamic phase, fault 1 / fault 2):

| dips, seed | exact | band 3 km | jump |
|---|---|---|---|
| 30 / 60 | 1.704 / 2.022 m, 8.79 m/s | 1.848 / 2.174 m (+8.4, +7.5 %), 8.94 m/s | yes / yes |
| 30 / 60, seed on fault 2 | 0.000 / 2.026, 7.47 | 0.000 / 2.028 (+0.1 %), 7.47 | no / no |
| 60 / 30 | 2.030 / 0.000, 7.47 | 2.029 / 0.000 (-0.05 %), 7.46 | no / no |
| 30 / 30 | 1.720 / 0.000, 8.80 | 1.887 / 0.000 (+9.7 %), 8.94 | no / no |
| 45 / 75 | 1.957 / 2.429, 8.38 | not finished in 290 s | |

So the local surface reproduced the jump outcome in all completed cases (and in H2), with
slips within 0 to 10 percent. Its cost is not reliably lower: wall times 55 to 149 s against
70 to 190 s exact; the phase can last longer (the traction-difference hand-back sees the
missing far surface), and for the 45 / 75-degree pair the surface iteration converged badly:
15 to 21 outer iterations per step and 330 to 760 inner Jacobi sweeps on average (inner cap
500 per outer iteration), against about 6.5 / 150 for the exact runs measured in H2. The
damped Jacobi solve of the surface's zero-traction condition is the weak point whenever the
surface edge is close to the faults; a better surface solver (a preconditioned Krylov method
or a direct factorisation of the surface's first-lag operator, which is fixed in time) is a
prerequisite for any production method built on a local or general surface, and would help
the exact surface as well.

### General surface-breaking fault systems, H4: solvers for the surface (2026-10-29)

1. The surface's zero-traction solve (fd3d.c, surf_solve, used by the one-fault and the
   several-fault surface steps) is now GMRES(40), right-preconditioned by the circulant
   approximation of the surface's first-lag operator (the along-strike convolution taken
   periodic on the FFT length): its 3 nys x 3 nys blocks, one per along-strike wavenumber,
   are LU-factorised once (zgetrf; each rank its own wavenumbers) and applied with one FFT
   pair. Tolerance 1e-13 of the right-hand side. FD_SURF_JACOBI=1 restores the damped
   Jacobi sweeps. fd3d_test now links LAPACK ($(MATHLIBS)).
2. The several-fault surface step's outer fixed point (faults' local solves, then the
   surface) is Anderson-accelerated (depth 5) on the surface rates; FD_SURF_NOAA=1 turns it
   off. The fixed point itself is unchanged.
Checks: fd3d_test surf against the prototype unchanged (9.6e-5 of 1.6e7 Pa); the large
surface-breaking thrust (G4, footprint + 2 km): station rates equal to the Jacobi run to
1e-12 m/s, inner iterations per step 17 instead of 187, wall 21.6 s instead of 30.2 s; the
45 / 75-degree pair of H3: exact run identical (1.9566 / 2.4288 m, 8.379 m/s) in 62 s
instead of 82 s (5 outer, 11 inner iterations per step); with the 3 km band, which had not
finished in 290 s, now 100 s: 2.015 / 2.513 m (+3.0, +3.5 % against exact), 8.44 m/s
(+0.7 %), both faults rupture as in the exact run. With GMRES alone that case still hit the
cap of 200 outer iterations; the acceleration brought it to 17 on average.
So in H3's validation set the local surface now reproduces the jump outcome in all five
dip combinations, with slips within 0 to 10 percent.

### General surface-breaking fault systems, H5: surface layouts for different strikes (2026-10-30)

fully_dynamic/h_gates/strips.py: a small dense time-domain integral solver in Python (first
order, piecewise-constant rates, squares, tada_quad.rect_ramp_stress) with two thrusts
dipping 60 degrees (4 x 2 squares of 2 km, prescribed slip rate 1 m/s for 5 steps, the second
fault's strike turned by an angle, its trace 3 km from the first at one end) and a virtual
surface of 500 m cells (three slip components, zero traction solved at every step; cT dt/hs
= 2) within 2.5 km of the traces. Layouts, compared by the traction histories on the faults
(largest difference as a fraction of the reference's largest traction):

| layout | 0 degrees | 30 degrees | 60 degrees |
|---|---|---|---|
| per-fault strips aligned with each trace, each cell kept for the nearest trace | 0.000 | 0.44 | 0.45 |
| the same strips overlapping (surface counted twice) | unstable (nan) | 3.7 | unstable (1e15) |
| no surface | 0.55 | 0.65 | 0.48 |

(reference: one uniform x-y grid over the union of the bands). For one fault alone, turned
30 degrees (SINGLE=1), the trace-aligned strip and the x-y grid differ by 0.47: since a rigid
rotation does not change the physics, the aligned strip is the configuration validated
before (trace on a cell boundary), so the error is the x-y grid's, whose cells straddle the
oblique trace. The 0.44 to 0.45 of the two-fault cases are therefore mostly the reference's
own error, not the partition's. Conclusions: (i) the surface must follow each trace (a
uniform 2-D surface grid, option B, is poor for surface-breaking faults of varying strike
unless refined far beyond the strips); (ii) overlapping strips are wrong or unstable; (iii)
the partitioned strips are exact when the strikes agree (identical cells); their error
where strips of different strikes meet (rotated cells, small gaps and overlaps along the
boundary) is not yet measured: it needs a convergence study, too slow in the dense Python
prototype (3 to 5 minutes per layout at 500 m), planned in C (H6: per-fault strips with
their own strike in the several-fault surface, partitioned by the nearest trace, with dense
coupling across the partition boundary).

### General surface-breaking fault systems, H6: per-fault strips of their own strike (plan and step 1, 2026-10-30)

Design (from H2 to H5): each fault k gets a surface strip aligned with its own strike, about
one fault depth wide around its trace (uniform cells of dx/m, the trace on a cell
boundary), built as the one-fault surface layer in the fault's local frame (Toeplitz along
strike, dense across rows). A strip cell is active only where its own trace is the nearest
(masked cells: zero slip, no equation). Couplings: fault k with its own strip (existing
Toeplitz tables), fault with fault (dense, G1), fault q with strip k (q != k) and strip j with
strip k (j != k) dense; one coupled step: known parts from all, then the faults' local
solves and one joint GMRES solve of all strips' zero-traction conditions (block
preconditioner from H4), in the Anderson-accelerated outer loop. Checks planned: (1) shared
strike: equal to the several-fault surface (G3b); (2) one fault turned by any angle: equal
to the aligned result; (3) two faults at 30 and 60 degrees: resolution study (500 against
333 m cells) for the error where strips meet; (4) jump outcomes.
Step 1 (done): fd3d_elem_resp, the response of a receiver (any normal, any projection
directions) to a source rectangle with any frame, in global coordinates (step increments
and static slope, as surf_resp), the building block of the dense couplings between
differently oriented strips and faults. fd3d_test h6frames (in run_tests.sh) checks it
against the one-fault surface code's surf_resp with everything rotated about the vertical
and shifted, for fault-to-surface, surface-to-fault and surface-to-surface pairs, dips 30
to 90 degrees, strike and dip slip, both slip signs, rotations of -71 to 200 degrees:
largest relative difference 5.6e-11. (A first version of the test multiplied the fault
source by the slip sign; surf_resp applies none to sources, the tables do it afterwards.)
Step 2 (done): struct fd3d_strips (fd3d_strips_create): fault k in its local frame (x along
strike, y horizontal towards the up-dip side, z up), mapped to global by a rotation th[k]
about z and a shift O[k]; its strip is the one-fault surface layer (fd3d_surf_create_rows)
in that frame, which supplies the Toeplitz tables fault k <-> strip k and strip k <-> strip
k; global centres of all strip and fault cells; masks from the nearest trace (horizontal
distance to the trace segments, ties to the lower index); dense tables (fd3d_dtab: lags of
increments minus the static slope times dt, static slope, first lag S(dt)) fault q -> strip
k, strip q -> fault k, strip q -> strip k for q != k, from fd3d_elem_resp, strip components
in their own frame (x, y, opening), the fault source with its slip sign.
fd3d_test h6strips (in run_tests.sh): two faults (4 x 2 squares of 1 km, dips 60 and 75
degrees, slip signs +1 and -1, traces 3 km apart) with strips of 250 m on a common lattice:
(a) every lattice position is active in exactly one strip (384 of 384); (b) shared strike:
dense strip-to-strip and fault-to-strip entries equal surf_resp in the common frame to
5.8e-11 relative; (c) a rigid rotation of everything by 37 degrees and a shift changes the
dense tables and masks by 1.3e-9 relative (rotation round-off near the trace; tolerance
1e-8).
Step 3 (done): fd3d_strips_step. Known parts: each strip from its own Toeplitz tables (its
history and its fault's), the other faults and strips through the dense tables (real-space
rings of the pushed slices per fault and strip); each fault from its own strip (Toeplitz),
the other strips (dense) and the other faults (the G1 tables, created in global frames in
fd3d_strips_create); then the faults' local solves and one joint GMRES solve of all strips'
zero traction (masked cells held at zero), preconditioned per strip with the H4 circulant
blocks, in an Anderson-accelerated outer loop; exact statics as in G3b when given.
Check (1) (fd3d_test h6step [steps] [case]; a short version in run_tests.sh): two faults
sharing a strike (4 x 2 squares of 1 km, dips 60 and 75 degrees, slip signs +1 and -1, traces
3 km apart), partitioned strips of 250 m on the common lattice (24 x 16 cells each) against
the several-fault surface of G3b on the same cells, 12 steps: prescribed slip 6.3e-8 Pa of
1.7e7 Pa (3.6e-15 relative) in the fault tractions, rates identical; prescribed for 5 steps
then slip weakening (the rupture runs at up to 20 m/s): 2.9e-5 Pa of 1.0e8 Pa (2.8e-13), rates
to 1.2e-11 m/s; the same configuration rigidly rotated by 37 degrees (strips in rotated
frames, G3b unrotated): the same agreement. Iterations per step: 2 outer, 18 GMRES
(prescribed); 21 outer, 163 GMRES (slip weakening). The dense strip tables scale as
(3 ns)^2 L, so this check uses small strips (an earlier version with 28 rows and 30 lags
did not finish in 250 s).
Step 4 (in progress): two faults of different strikes, fd3d_test h6strike <angle> <steps>
(fd3d_h6_strike_run): faults of 4 x 2 squares of 1 km, dips 60 and 75 degrees, the second
starting 3 km away and turned by the angle; strips of +-2.5 km around each trace, margins
multiples of the cell size so that the traces and fault ends lie on cell boundaries at any
resolution (a first version did not, and differed by 175 percent between resolutions for
that reason alone); both faults slip at 1 m/s for 5 steps; fault tractions compared between
strip cells of dx/3 and dx/4 over 15 steps.
Two findings on the way. (i) With turned strips the per-strip GMRES preconditioner degraded
(355 iterations per step at 30 degrees against 15 with a shared strike); the joint strip
system's first-lag operator over the active cells is now assembled once and LU-factorised
(strips_direct, dgetrf), an exact solve per step (FD_STRIPS_GMRES=1 keeps GMRES); dense, so
for test sizes only. (ii) With the exact solve the turned cases blew up (tractions of 1e10 Pa
at 30 degrees and 1e31 Pa at 60 degrees): cells of the two strips overlapped along the oblique
partition boundary (partition by cell centre), counting part of the surface twice, as the
overlapping layout of H5. Now, where two turned cells of different strips overlap (separating
axes, squares shrunk by 1e-6), the one whose centre lies closer to the partition boundary is
masked (FD_STRIPS_NOTRIM=1 turns this off); this leaves gaps smaller than a cell. A rule that
masked every cell crossing the boundary also removed cells at a shared strike and was
dropped. With a shared strike nothing is trimmed and checks (a) to (c) and (1) are unchanged.
Results (dx/3 against dx/4; largest difference as a fraction of the largest change of the
traction over the run):

| strike difference | shear | normal |
|---|---|---|
| 0 degrees | 6.5 % | 15 % |
| 30 degrees | 11.6 % | 27 % |
| 60 degrees | 27 % | 23 % |

So the turned strips are stable and their resolution sensitivity grows with the angle, from
6.5 to 27 percent in shear between 333 and 250 m cells; whether this converges needs a third
resolution (dx/6), whose dense strip tables (about 2.3 GB per pair here) exceed the sandbox.
Third resolution (dx/6, run on a larger machine) and a correction: the turns +30 and +60
degrees bring the second fault towards the first; at +60 its trace crosses the first fault's
(smallest distance between cell centres 328 m, at +30 893 m), so those numbers measure faults
touching, not strips meeting (the largest differences sit in the top-row cells at the
crossing). fd3d_h6_strike_run now reports the smallest distance between the two faults' cells
and refuses set-ups closer than 1.5 cells; fd3d_test h6strike prints where (fault, cell, step)
the largest differences are. Turns away from the first fault (smallest distance 2.7 to 2.9 km):

| turn | dx/3 vs dx/4, shear | dx/4 vs dx/6, shear | dx/3 vs dx/4, normal | dx/4 vs dx/6, normal |
|---|---|---|---|---|
| 0 degrees | 6.5 % | 2.8 % | 15 % | 4.8 % |
| -30 degrees | 4.3 % | 1.5 % | 21 % | 4.0 % |
| -60 degrees | 5.4 % | 1.4 % | 26 % | 3.6 % |
| +30 (893 m apart) | 11.6 % | 8.9 % | 27 % | 19 % |
| +60 (crossing) | 27 % | 10.5 % | 23 % | 33 % |

So strips of different strikes, partitioned by the nearest trace with overlapping cells
trimmed, converge as well as strips of a shared strike (the differences fall by 3 to 4 in
shear and 4 to 7 in normal traction from dx/3-dx/4 to dx/4-dx/6), and at dx/4 are within a few
percent. Faults that come within a cell of each other, or meet (branches), need their own
treatment of the shared edge (as the junction in TPV14).
Step 5, rsf_solve integration (first version): in a half space, planes that need a surface
(dipping, or dip slip) and do not share one strike now go to the strips (fd3d_setup_strips in
rsf_fd.c; -fd_strips 1 forces the strips also for a shared strike, which otherwise keeps the
several-fault surface of G3b). Each plane's strip is built in its own frame (x along its
strike, y = z x x, origin above the corner of its cell (0, 0); the marcher frame is kept, the
dip from its up-dip vector between 0 and 180 degrees, slip sign +1), half width
-fd_surface_band (m; default the plane's depth extent), cells dx/m (-fd_surface_m), margins
multiples of the cell size; the window covers the strips' bounding box. Statics exact (Is,
and In with -calc_sigma_dot) as in G3b; the static gate is skipped (whole-space tables).
Tests (sandbox, cells of dx/3, half width 2 km): the shared-strike thrust pair of H3 (30 and
60 degrees, 4 km apart): several-fault surface 1.715 / 1.978 m, 8.52 m/s, both rupture;
strips 1.551 / 1.441 m, 8.12 m/s, both rupture: the 2 km strips cover less surface than G3b's
(H2/H3: bands narrower than about one fault depth lose a few to 25 percent); the second fault
turned 30 degrees away (strike 120 against 90 degrees, picked automatically): fault 1 1.556 m,
fault 2 does not rupture. Memory: the dense strip-to-strip tables are stored for all strip
cells, masked or not, and for all lags: 6.5 GB for this small pair at dx/4 with the default
half widths (the run did not fit in the sandbox). Storing active cells only, and the domain
partitioning of gate 2, are needed before production use.

### TPV14 / TPV15 branched-fault benchmarks, first runs with images (2026-10-29)

fd3d_test tpv14 <dx> [14|15] [t_end] [gap] (run_tpv14): SCEC TPV14/15 (Barall, SCEC workshop
2011): vertical strike-slip main fault from -16 to +12 km along strike, 15 km deep; vertical
branch from the junction at x = 0, 12 km long, turned 30 degrees to the "near side" (-y); half
space by free-surface images (G3a, both faults vertical); linear slip weakening (mu_s 0.677,
mu_d 0.525, d0 0.4 m), normal stress 120 MPa with normal-stress changes; 3 x 3 km nucleation
at x = -8 km, 7.5 km depth (81.6 MPa). TPV14: right-lateral, 70 MPa on both faults; TPV15:
left-lateral, 70 MPa on the main fault, 78 MPa on the branch. In the marcher frames right-lateral
is negative slip; the sign is confirmed by the branch being unclamped (by 3.6 to 5.6 MPa near
the junction before it slips) in TPV14, as expected on the extensional side, and hardly
(0.4 to 0.6 MPa) in TPV15. gap = 1 starts the branch one cell from the junction (the
benchmark's rule: zero branch slip at the junction). Outputs tpv1x_rt_main.dat and
tpv1x_rt_branch.dat (along strike, depth, rupture time at 1 mm/s, final slip).
Expected outcomes (Barall): TPV14 the main fault ruptures completely, the branch partially;
TPV15 the main-fault rupture stops past the junction, the branch ruptures completely.
Results (the benchmark asks for 100 m; the dense cross tables limit the sandbox to 750 m):

| case | dx | main fault ruptured (beyond junction) | branch ruptured |
|---|---|---|---|
| TPV14 | 1 km | 100 % (100 %) | 100 % |
| TPV14, gap | 1 km | 100 % (100 %) | 0 % |
| TPV14 | 750 m, 18 s | 100 % (100 %) | 100 % |
| TPV15 | 1 km | 57 % (0 %) | 100 % |
| TPV15 | 750 m | 59 % (5 %) | 100 % |

At 500 m (run on a larger machine): TPV14 with the branch touching the junction: main 100 %,
branch 100 %; with the branch starting one cell (500 m) away: main 100 %, branch 0 % (largest
unclamping of its first column 6.9 MPa). gap is now given in metres (the benchmark's split-node
rule corresponds to about 100 m) instead of cells.
TPV15 reproduces the expected outcome at both resolutions. In TPV14 the main fault completes,
as expected, but the branch ruptures completely (partially expected), and the outcome at 1 km
depends on the junction treatment (gap 0 or 1): at 7 to 10 cells per process zone short of the
benchmark's resolution this is not yet a test. Finer runs are limited by memory: the dense
main-branch cross tables (receiver x source x lags, shear and normal, both directions) need
about 10 GB at 500 m and of the order of 100 GB at 250 m; the domain partitioning of gate 2
(about 15 numbers per pair and component instead of 130 to 540 lags) is needed before a
benchmark-resolution comparison, and is next on the list for that reason.

### H6 step 6: compressed dense couplings (active cells, nonzero lags), plan for MPI (2026-10-30)

struct fd3d_dtab now stores a dense coupling only between active cells (masked strip cells
are neither sources nor receivers), with index maps to the full vectors (ridx, cidx), and for
each entry only the lags from the first to the last nonzero increment (exactly zero before the
first arrival), packed (lo, hi, woff, W); dtab_mv (static slope, first lag) and dtab_lag (one
lag of the history) keep the order of the former full products, so results are unchanged:
h6step (shared strike, prescribed slip) 5.588e-8 as before; the rotated slip-weakening case
2.847e-5 against 2.842e-5 Pa (of 8.1e7; round-off level, as in the restyle). h6strips checks
(a) to (c) pass on the compressed tables (dtab_value). fd3d_strips_memory and rsf_solve report
the stored size. In the sandbox the full-width shared-strike pair at dx/4 still did not finish
its table build within 290 s (2 GB resident at 200 s); building the tables (fd3d_elem_resp per
pair and lag) is now the slow part, which the MPI distribution below also addresses.
Plan for the remaining scaling work, with accuracy kept:
1. MPI, dense couplings: each rank owns a contiguous block of receiver rows of every dense
   coupling (fd3d_dtab, and the several-plane cross tables of G1), builds only those rows and
   applies them with the full source histories (replicated rings, O(N L) per rank); the results
   are gathered (MPI_Allgatherv) into the full vectors each step. Every row is computed whole on
   one rank in a fixed order, so results are bit-identical for any number of ranks; checks: the
   h6step and multi checks and TPV14 at 1 km on 1, 2 and 4 ranks, byte-for-byte.
2. MPI, the strip solve: the factorised first-lag operator is small (3 x active cells); it is
   assembled from the distributed rows, gathered and factorised on every rank (identical), so
   the solve stays exact and identical across ranks; GMRES with a per-strip preconditioner and
   a boundary block is the route once it no longer fits.
3. Domain partitioning (gate 2): the history between the P and S strips by four cubic
   coefficients per entry with running moment sums of each source's history; exact to 1e-13;
   checked against the windowed tables (step 6) on the same cases.
4. TPV14/15 at 250 m with 1 to 8 ranks; then TPV14 at 100 m on a cluster.

### H7: MPI for the dense couplings and the strip solve (2026-10-29)

Steps 1 and 2 of the plan in H6 step 6, with all dense blocks distributed (decided 2026-10-29:
also the static and first-lag blocks, not only the lag tables).
- fd3d_multi (G1 tables, also inside msurf and strips): the planes' tables may now be split
  over the ranks (one communicator for all planes). The receiver rows of plane p are split in
  blocks (rcnt, rdsp); each rank builds and stores only its own rows of Ws, Wn, Ks, Kn, K1s, K1n
  (c->r0, c->nrl), so memory and build time divide by the number of ranks; has_k1 is reduced
  over the ranks. In fd3d_multi_step, fd3d_msurf_step and fd3d_strips_step the known cross
  part, the junction term of the fixed point and the finishing term are computed for the own
  rows only, in the order of the one-rank code, and the finished vectors are gathered
  (MPI_Allgatherv), so every row is computed whole on one rank.
- fd3d_dtab (strips): rows owned per receiver cell, fault cells in the blocks of fd3d_multi,
  active strip cells in blocks of equal count with a cell's three components together
  (strips_owners: fown, sown, gather lists sg_*). The kernel evaluations of a row are done on
  its owner only; Ks, K1 and the packed lags are stored for the own rows (lrow). dtab_mv and
  dtab_lag act on the own rows; the known parts, the outer iteration's terms, the strips'
  right-hand side and the finish are gathered once each.
- strip solve: the direct solve assembles the strips' first-lag operator column by column with
  the dense parts on the own rows (strips_A_g with gather 0), keeps the own rows, and one
  MPI_Allgatherv gives every rank the whole operator entry for entry as on one rank; dgetrf is
  then repeated on every rank. The GMRES path (FD_STRIPS_GMRES=1) gathers inside each product.
- rsf_fd.c: fd3d_set_comm for the several-plane, several-fault and strip paths; the static
  gate of the several-plane path reads each rank's own rows of Is and In through
  MatCreateSubMatrices and reduces the sums; the strips report the memory of the dense
  couplings in total and the largest share of one rank.
- tests: FD3D_DUMP=<file> writes the final state (V, slip, tau, sigma, and the normal traction,
  rupture times or surface rates) in hexadecimal for the fd3d_test cases multi, msurf, tpv14
  and h6step; run_tests.sh compares these dumps on 1, 2 and 4 ranks; test_fd3d_mpi.sh runs
  rsf_solve on 1, 2 and 4 ranks for the three paths (a 30 degree bend with images and
  -calc_sigma_dot, a thrust with a 50 degree lower half on one virtual surface, two
  surface-breaking faults of strikes 90 and 120 degrees with strips) and compares the station
  files byte for byte.
Checks (sandbox, one core, ranks oversubscribed):
- fd3d_test on 1, 2 and 4 ranks, dumps identical byte for byte: multi (0 degree split with the
  junction first lag, rigidly rotated 35/30 degrees with dip slip, 30 degree bend with images),
  msurf 1 and 2, h6step cases 0, 1 and 2 (shared strike, slip weakening, strips rotated by
  37 degrees: the distributed dense tables and the gathered LU), tpv14 at 1 km for 4 s.
- One rank against the previous code: identical for the multi cases and tpv14; msurf and h6step
  differ at round-off (2.034e-11 against 2.033e-11, 2.845e-5 against 2.848e-5) with the default
  flags, and are identical byte for byte when both versions are built with -ffp-contract=off,
  so the difference comes from fused multiply-add code generation, not from the arithmetic.
- rsf_solve (test_fd3d_mpi.sh): station files identical on 1, 2 and 4 ranks for the three
  paths, and the one-rank files identical to those of the previous binary; the static gate
  prints the same deviations on every rank count; the strips' dense couplings take 193 MB on
  one rank and at most 96 and 48 MB per rank on 2 and 4.
Limits: the strip LU needs the dense operator twice during assembly (na^2 doubles each), and
the gather counts are int (na below about 46,000); the surface part of each column is still
evaluated on every rank, so the assembly does not get faster with more ranks; the strip
layers' own Toeplitz tables follow the wavenumber split of S3. Speed-ups need a multi-core
machine. Next: gate 2 (domain partitioning of the dense histories), then TPV14/15 at 250 m.

### D1: domain partitioning of the dense lag tables (gate 2 in the code, 2026-10-29)

What changed (fd3d.c):
- The several-plane cross tables (fd3d_mpair) now use the compressed table structure of the
  strips (fd3d_dtab), one for shear and one for normal traction; Ks, Kn, K1s, K1n point into
  them, so the H7 row ownership and the static gate are unchanged.
- Per entry the increments minus the static slope (W) are trimmed at both ends where they fall
  below FD3D_DP_TOL of the entry's largest value (after the S strip they are round-off of a
  vanishing difference; before this change every window ran to the full L for that reason).
- Runs of at least 6 lags whose third differences vanish (to FD3D_DP_TOL) lie on one quadratic:
  the constant -ks dt before the first arrival and the stretch between the P and the S strip
  of each source and of its image. Up to 8 runs per entry are fitted (least squares in a local
  basis, converted to y = l/1024), each verified point by point against W to FD3D_DP_TOL of the
  entry's largest value, and kept as three coefficients; the other lags stay explicit.
- The history of a run uses prefix moments of the source's slip-rate history (sums of y^k v,
  k = 0, 1, 2, one pass over L lags per source vector and step; dpref_build), so its cost per
  entry does not depend on its length (dtab_hist). Each row is still computed whole on its
  owner (H7).
- FD3D_DP=0 keeps all lags (the windows, trimmed only at exact zeros); FD3D_DP_TOL (default
  1e-10); FD3D_DP_DIAG=1 prints the statistics per pair.
Checks (same code, partitioned against FD3D_DP=0, exact dumps compared):
- TPV14 at 1 km, 10 s: largest relative difference 1.7e-9 (slip rate), rupture times identical,
  main fault 97 % and branch 97 % ruptured in both; TPV15: 1.2e-11, outcome identical (57 % /
  100 %); several planes (bend with images, split, rotated dip slip), one surface, strips
  (h6step): 1e-14 to 1e-11.
- 1, 2 and 4 ranks identical byte for byte: several planes with images, one surface, strips
  (h6step), TPV14 at 1 km.
Memory of the TPV14 cross tables (both directions, shear and normal):

| dx | all L lags (before) | windows trimmed | partitioned | lags kept |
|---|---|---|---|---|
| 1 km | 337 MB | 129 MB | 93 MB | 46 % |
| 750 m | about 1.3 GB | 554 MB | 342 MB | 39 % |

The fraction of lags kept falls with the cell size, as gate 2 predicts (the strips keep 3 to 5
lags each, the runs between them grow as 1/dx); with images an entry has four strips (P and S
of the source and of the image), which sets the floor at coarse resolution. The fixed cost per
entry (static and first lag, offsets) is about 40 bytes. Not yet measured: 500 m and 250 m.

### H8: band block-Jacobi preconditioner for the strip solve (2026-10-29)

The first-lag operator of a strip couples only cells within reach of one step (3 cells at
dx/3), so a strip's own operator over its active cells, masks included, is a band matrix with
the unknowns ordered along strike, across, component. strips_bj_setup probes it with
3 (2R + 1)^2 applications of surf_A (unit vectors on cells 2R + 1 apart; R from one probe at
the strip's centre) and factorises it with dgbtrf; GMRES (the existing solver) handles the
coupling between strips with this block-Jacobi preconditioner. Choice: dense LU up to 6000
active unknowns, above that the band preconditioner; FD_STRIPS_SOLVER=lu|circ|bj overrides
(circ: the circulant preconditioner, as FD_STRIPS_GMRES=1 before); FD_STRIPS_DIAG=1 prints the
band sizes and iterations. All ranks probe and factorise identically.
Checks: h6step with the strips rotated by 37 degrees, slip weakening, 12 steps: LU, circulant
and band preconditioners agree to 1e-13 in V and strip rates; 7.4 GMRES iterations per solve
(band) against 7.9 (circulant); h6strike at -30 degrees (strips of different strikes, cells
dx/3): 5.1 against 5.4 iterations. The 355 iterations per step reported in H6 for oblique
cuts did not recur with the present masks, so this test set does not separate the two
preconditioners; the band version is kept because its cost is known (memory 8 (3 kl + 1) n,
kl about 3 (R + 1) nys) and it represents the masks exactly. Not yet run: a strip set above
6000 unknowns in the sandbox.

### H9: faults that meet in a half space, first tests with strips (2026-10-30)

fd3d_test h6strike with FD3D_H6_JUNCTION=1 starts fault 1 at the end of fault 0's trace (a
corner, a bend in map view), =2 at the middle of fault 0's trace (a branch); the refusal of
faults closer than 1.5 cells is lifted for these runs. Faults of 4 x 2 cells of 1 km, dips 60
and 75 degrees, prescribed slip for 5 steps, 12 steps; the numbers are the largest differences
of the fault tractions between strip resolutions, relative to the largest change of the
traction (H6 step 4 measure), with the separated faults of H6 (3 km apart) for comparison:

| geometry, turn | dx/3 against dx/4: shear, normal | dx/4 against dx/6: shear, normal |
|---|---|---|
| separated, -30 (H6) | 4.3 %, 21 % | 1.5 %, 4.0 % |
| corner, -30 | 5.3 %, 27 % | 3.2 %, 5.5 % |
| corner, +30 | 5.0 %, 23 % | |
| corner, 0 (dip change only) | 4.8 %, 20 % | |
| branch, +30 | 9.6 %, 15 % | 7.8 %, 6.3 % |
| branch, -30 (cells 180 m apart at depth) | 12 %, 23 % | |

Corners run stably and converge, a little more slowly than separated faults, with the largest
differences in the two cells at the corner. Branches converge in normal traction but hardly in
shear; the largest difference is always the branch's first cell at the junction, so refining
the surface strips alone does not resolve it (the fault cells stay 1 km). The -30 degree branch
puts the two planes within 180 m of each other at depth, close to intersecting faults. With
the partitioned tables (D1) the dx/6 runs need 2.1 GB (before D1 they did not fit in 4 GB).
Gap rule (FD3D_H6_GAP=<m>: the branch starts that far along its strike from the junction),
branch +30 degrees:

| gap | dx/3 against dx/4: shear, normal | dx/4 against dx/6: shear, normal |
|---|---|---|
| 0 | 9.6 %, 15 % | 7.8 %, 6.3 % |
| 500 m | 15 %, 18 % | 4.5 %, 8.5 % |
| 1000 m | 9.9 %, 25 % | |

With a gap of half a cell the coarse pair differs more, but the differences then fall by 3.4
in shear (against 1.2 without a gap), so the touching junction cell, not the strips near the
branch's trace, is what stops convergence; the largest differences remain in the branch's
first cells. Next: a TPV14-like dipping branch in rsf_solve with the gap rule, and a third
strip resolution for the gapped branch (dx/8 needs a larger machine).

### H10: surface strips and images for a 15 km deep vertical fault (TPV14), 2026-10-30

fd3d_test tpv14s dx [14|15] [tend] [gap] [m] [branch dip] [band] runs TPV14/15 with both faults
in a whole space and the free surface as surface strips (cells dx/m, rows +-band about each
trace, graded by FD3D_TPV14S_GRADE, 1.5 km beyond the fault ends); fd3d_test tpv14one dx [tend]
[m] [band] runs the main fault alone three ways: mirror image alone (the G3a treatment),
virtual surface (one strip, as above), and as reference the mirror plus an opening layer of 1 km
cells over +-20 km (the exact free-surface treatment for vertical strike slip, step A2; its
normal coupling is not implemented, the others couple the normal traction).

Correction to the first reading of these runs: the mirror image is not exact in 3-D (it leaves
the normal traction on the surface; fd_plan.md, free surface in 3-D), so it is not a reference.
Main fault alone, 1 km, 10 s, against the mirror plus opening layer (top-row mean slip 3.94 m):

| treatment | rupture time rms | top 3 km mean offset | top-row mean slip |
|---|---|---|---|
| mirror alone (G3a) | 0.28 s | +0.49 s (late) | 3.89 m |
| virtual surface dx/1, +-2.5 km | 0.33 s | +0.61 s | 3.00 m |
| dx/1, +-5 km | 0.18 s | +0.20 s | 3.47 m |
| dx/1, +-7.5 km | 0.07 s | +0.09 s | 3.67 m |
| dx/1, +-15 km, rows graded 1.3 | 0.08 s | -0.01 s | 3.71 m |
| dx/2, +-15 km, graded 1.3 | 0.08 s | -0.02 s | 3.78 m |
| dx/1, +-20 km, graded 1.2 | 0.07 s | +0.03 s | 3.74 m |

Findings: (1) the virtual surface converges to the reference as the band reaches the fault's
depth; with rows graded away from the trace a +-15 to 20 km band costs 14 to 18 rows; the
remaining 4 to 6 % in top-row slip falls with finer cells (dx/2). (2) The mirror alone makes
the rupture reach the top 3 km about 0.5 s late at 1 km (3.5 steps), with nearly the right
slip; this affects the TPV14/15 runs of G2, G3a and H7 to H9 near the surface, which used the
mirror. (3) Bands of +-2 to 2.5 km, adequate for the 2 km deep faults of H2 to H9, are far too
narrow for seismogenic depths. TPV14 with two strips (graded +-15 km at dx/1, 258 MB dense
couplings at 1 km) ruptures 98 / 96 / 98 % (main, beyond the junction, branch), the mirror
97 / 93 / 97 %; the difference of the rupture times to the mirror (rms 0.28 s, near surface
0.6 s earlier) is the mirror's error measured above.
Further checks (1 km, 10 s, graded +-15 km, grade 1.3):
- Normal coupling: the virtual surface without normal coupling (as the reference) gives the
  same numbers to the printed digits (rms 0.080 s, offset -0.014 s, slip 3.707 m), so the
  reference's missing normal coupling does not matter for this vertical fault.
- TPV14, strips dx/2 (1084 MB dense couplings) against dx/1 (258 MB): 99 / 97 / 98 % against
  98 / 96 / 98 %; rupture time rms 0.09 s on both faults, largest 0.43 s; slip within 1.3 m of
  4.9 m at the worst cell.
- TPV14 with the branch dipping 60 degrees away from the main fault (cell centres 509 m apart
  at the junction): main fault 100 % (beyond the junction 100 %), branch 4 % at dx/1 and 2 % at
  dx/2 (rupture time rms 0.08 s on the main fault between the two), unclamping of the branch's
  first column 7.4 MPa. With the benchmark's prestress on the branch (prescribed per fault, not
  resolved from a stress tensor), rupture does not take the dipping branch within 10 s.
Next: a finer fault (750 m, 500 m) on a larger machine; one shared graded surface patch
against one strip per fault for several faults. For a system of 4 to 5 faults, bands of the seismogenic depth cover most of the region
around the faults, so one shared graded surface patch may cost less than one strip per fault
(the dense strip to strip couplings grow with the square of the strip cells).

### H11: measurements on a multi-core machine (to be run)

fully_dynamic/run_h11_measurements.sh [parts] [max ranks] [mpirun command] [output dir] runs,
from the repository root: t, run_tests.sh; m, the partitioned TPV14 cross tables at 1000, 750,
500 and 250 m (lag data, lags kept, peak memory); s, TPV14 at 500 m for 2 s on 1, 2, 4, ...
ranks (wall time, final states compared byte for byte); g, TPV14 with graded strips (+-15 km,
1.3) at 750 and 500 m against the mirror, and the main fault alone at 500 m against the mirror
plus opening layer; b, the band preconditioned strip solve against the dense LU (TPV14 at 1 km,
strips dx/3). Each part appends to summary.txt in the output directory.

### H12: TPV14 against the SCEC stations (first look, 2026-10-30)

SCEC files from one group (Barall, FaultMod, 100 m elements; on-fault stations at 2 km along
strike on the surface of the main fault, beyond the junction, and of the branch). fd3d_test
tpv14 and tpv14s write station series with FD3D_TPV14_STATIONS="k:s:z,..." (fault k, s metres
along strike from the junction, z metres deep; linear between cell centres, the top row for
the surface); src/testing/rsf_solve/tpv14_stcmp.py compares them (it reads the saved HTML).

| run | main, 2 km: rupture, peak rate, slip at 12 s | branch, 2 km: rupture, peak rate, slip at 12 s |
|---|---|---|
| SCEC (FaultMod, 100 m) | 4.72 s, 5.8 m/s, 4.69 m | 4.99 s, 4.9 m/s, 0.62 m |
| mirror, 1 km | 6.50 s, 6.7 m/s, 4.39 m | 6.64 s, 7.6 m/s, 2.25 m |
| strips +-15 km graded, 1 km | 5.92 s, 5.3 m/s, 3.30 m | 6.35 s, 4.4 m/s, 1.69 m |
| mirror, 750 m | 7.90 s, 2.4 m/s, 2.02 m | 7.36 s, 4.0 m/s, 2.31 m |

These cell sizes do not resolve the slip-weakening zone: with mu (0.677 - 0.525) 120 MPa =
18.2 MPa strength drop, Dc 0.4 m and mu = 32 GPa the static process zone is about
0.88 mu Dc / 18.2 MPa = 620 m and shrinks as the rupture speeds up, so 1 km and 750 m cells
put less than one cell into it. The rupture is then too slow and depends erratically on the
cell size (1 km arrives earlier than 750 m), and the branch keeps slipping where the reference
arrests after 0.62 m. The comparison becomes meaningful from about 250 m (2.5 cells in the
static zone) and needs 100 to 200 m for agreement; that is part r of
run_h11_measurements.sh (ladder 1000 to 250 m by default) on a larger machine, with the
transient unclamping of the branch (3.6 MPa in the reference) as an additional check.

### Stock-taking (2026-10-30)

TPV15 against the SCEC station (Barall, FaultMod 100 m; main fault 2 km before the junction,
surface): reference rupture 3.98 s, peak slip rate 10.0 m/s, slip -5.84 m at 12 s; mirror at
1 km: 5.92 s, 13.7 m/s, -7.08 m. As for TPV14 (H12) the 1 km cells do not resolve the
slip-weakening zone; the comparison waits for part r of run_h11_measurements.sh. (The station
signs of fd3d_test were fixed for TPV15: right-lateral positive as in the SCEC files.)

3-D half space, what exists and what it costs:
- planar faults: self tables Toeplitz (FFT), cheap; cross tables dense, O(N_r N_s L), divided
  by 3 to 4 by D1 at 750 m to 1 km (more at finer cells, not yet measured) and by the number of
  ranks (H7);
- free surface: mirror (vertical strike slip; the near-surface rupture about 0.5 s late at 1 km,
  H10); mirror plus opening layer (vertical strike slip, one plane, exact); virtual surface
  (one fault or faults sharing a strike); strips (any strike), which need bands of the order of
  the fault depth (H10), so for several faults the strip-to-strip dense couplings, O((N_strip)^2
  L), dominate;
- benchmarks: TPV14/15 need cells of 100 to 250 m (process zone about 600 m at rest); at 250 m
  the dense parts of TPV14 with graded strips are estimated at tens of GB, to be measured (H11).
The open question for 4 to 5 faults of variable strike and dip is the cost of the dense
surface couplings, not their accuracy. Options: (a) one shared graded surface patch with the
dense blocks compressed (low rank in space, D1 in time); (b) keep the BIE for the faults and
use a volume method for the near-surface region (the hybrid option considered on 2026-10-28);
(c) whole-space dynamics with exact half-space statics (-fd_hs_static) for buried faults,
where G4 measured a few percent. The H11 numbers (memory against cell size, speed-up) decide
between (a) and (b).

2-D in-plane (mode II) with a free surface, for megathrust cycles (test_twod/cascadia):
- QD: works (rsf_solve on PD06_nosigma, 3588 elements of 100 m, plane strain half plane,
  checked over 5 years here without the H-matrix);
- FD: refused, "-fd_mode: in-plane half-plane geometries are not supported (M7)". What exists:
  in-plane whole plane in C (Toeplitz for parallel pairs, dense tables for other pairs, N1);
  the free surface in 2-D in-plane only in the Python prototype (opening kernels,
  inplane_open.py; dense fault-plus-surface system with the surface eliminated per step,
  densesys.py; checks in test_fs_dyn2d.py, free surface steps 1 to 3 above);
- cost: the Cascadia sections are curved (every pair dense) and 2-D kernels have tails (no
  lacuna, so D1's zero after the S strip does not apply and the history must cover the whole
  phase). Dense tables over a 60 s phase for PD06 (about 360 km of fault, shear and normal):
  860 GB at 100 m, 55 GB at 250 m, 7 GB at 500 m, 0.9 GB at 1 km, plus the surface elements.
  FD at the QD resolution of 100 m therefore needs a compressed history for dense pairs (the
  exact coarse history of the parallel pairs, extended to dense pairs) or a coarser dynamic
  mesh.
Plan for 2-D in-plane with a free surface (M7, in this order):
1. port the in-plane opening kernel to C, checked against inplane_open.py and against Crouch
   and Starfield's static solution (interact's tdd);
2. a surface segment type in the 2-D FD (shear and opening unknowns, zero traction, refined
   near traces: h_s a quarter to a half of h_f, traces on element boundaries, half-length about
   two fault lengths, graded outwards), dense tables fault-surface and surface-surface, the
   surface eliminated per step (direct factorisation), statics of the fault from interact's
   exact half-plane operator;
3. the checks of test_fs_dyn2d.py in C (antiplane against images; buried 30 degree fault
   against the half-plane static limit; spontaneous thrust and normal sense; a thrust reaching
   the surface), then a small megathrust (one curved fault, one splay) QD against QD plus FD
   events;
4. the coarse history for dense pairs, then one Cascadia event (PD13, the smallest section)
   at 500 m and 250 m.

### D2: compressed dense tables for 2-D non-parallel pairs (2026-10-31)

Correction to the stock-taking estimate: the 2-D windows are not the whole phase. The window
criterion (-fd_tol, default 1e-2 of the static envelope per lag) ends them a little after the
S arrival from the farthest element: on a curved fault of 300 elements of 200 m (57 km) the
pair windows are 208 lags median, 664 at most (about 1.2 S transit times). For Cascadia PD06 at
100 m the full windows are then of the order of 400 GB rather than 860 GB (to be measured).

What changed (fd_tables.c, fd_march.c, rsf_fd.c):
- The dense tables of non-parallel pairs (and of pairs forced dense with FD_FORCE_DENSE) are
  compressed per entry: the window is trimmed at the last lag above the compression tolerance;
  runs of lags that lie on one quadratic within the tolerance (the constant -Ks dt before the
  P arrival, the smooth stretches between and after the fronts) are found greedily (longest run
  by doubling and bisection of a least-squares fit, verified at every lag) and kept as three
  coefficients; the other lags stay explicit (struct fd_ctab).
- The history of a run uses prefix moments of the source's history ring (fd_ctab_prefix, one
  pass over the window per source and step), so a run costs the same at any length
  (fd_ctab_hist); the cumulative kernels of the substeps read single lags (fd_ctab_value).
- Tolerance: -fd_ctol, relative to the window envelope of each entry, default 1e-5 fd_tol
  (1e-7); 0 keeps the full windows. FD_CT_OFF=1 in the environment does the same, for tests;
  FD_CT_EXPLICIT=n keeps lags 1..n explicit (default 1).
Checks (2-D in-plane, rate and state, 10 km fault of 200 m, two events; the self pair forced
dense, which with full windows reproduces the Toeplitz run exactly):

| -fd_ctol | lag data (full 4.7 MB) | second event | peak slip rate, events 1 and 2 |
|---|---|---|---|
| 0 (full windows) | 4.7 MB | 43.23214171 yr | 0.619, 0.679 m/s |
| 1e-8 | 2.1 MB | 43.23214165 yr | same |
| 1e-7 (default) | 1.5 MB | 43.23214490 yr | 0.619, 0.679 m/s |
| 1e-6 | 1.2 MB | 43.21534208 yr | 0.620, 0.676 m/s |
| 1e-5 | 1.6 MB (64 lags explicit) | 42.99 yr | |
| 1e-4 | 1.4 MB (64 lags explicit) | 42.03 yr | 0.505, 0.560 m/s |

The quadratic runs have zero mean residual, but their errors are coherent over many entries,
so the tolerance has to sit far below the window criterion (which only removes values that
are small and of one sign at the end of the tail). Keeping the first 64 lags explicit did not
change the results, so only lag 1 stays explicit. Curved fault (300 elements, windows of 231
lags on average): 333 MB full, 112 MB at 1e-6; the fronts of the 2-D in-plane kernels are
square-root singular, so a band of lags around each front stays explicit; the fraction kept
falls as the windows lengthen (the constant before the P arrival is about 40 percent of a
far pair's window and costs one run).
Not yet done: the spectral ring of the Toeplitz pairs is still allocated when all pairs are
dense (N pairs of one element each for a curved fault: about 16 N L M bytes), and the pair
structures are per segment pair (N^2 of them when every element is its own segment); both
matter for Cascadia and come with the free-surface work (grouping elements into polyline
segments with dense blocks).

### M7 step 1: the in-plane opening kernel in C (2026-10-31)

fd_kernels_open.c ports inplane_open.py: Gauss-Legendre quadrature (12 points, cubic map
against the endpoint singularities) of the generated point field between the P and S front
crossings, refined around receivers near the source line, and the complement identity (whole
line = plane P wave) for receivers on the segment; tshift > 0 averages t -+ tshift as the
prototype's tables do. The point field is generated as C by gen_inplane_open_c.py (same sympy
expressions as gen_inplane_open.py) into fd_kernels_open_gen.c. The static field of an opening
element will come from interact's tdd_coeff (full plane), already checked against the
prototype's closed form to 1e-16 (free surface step 2).
Check: bin/test_fd_open and test_fd_open.py, 200 random receivers (far, on the segment, near
the source line), times 0.01 to 2 s: largest difference to the prototype 6e-10 of the
largest value (run_tests.sh).
Next (step 2): the surface segment type in the 2-D marcher (shear and opening unknowns, zero
traction), with elements grouped into polyline segments with dense blocks (so that a curved
fault is not N^2 pair structures, and no spectral ring is kept when all pairs are dense).

### M7 step 2a: tables with virtual free-surface elements (2026-10-31)

Segment kinds (fd_tables.h): FD_SEG_FAULT (slip, friction on the shear traction),
FD_SEG_SURF_SLIP (slip, zero shear traction) and FD_SEG_SURF_OPEN (opening, zero normal
traction); a surface element in-plane is two segments of the same geometry. Pairs involving a
surface segment are dense; for an opening source the static block comes from Crouch and
Starfield's full-plane solution (generated into fd_kernels_open_gen.c, with the removable 0/0
on the normals through the element ends averaged; equal to the prototype's sympy form, and
to the large-time slope of the dynamic kernel to 1e-5) and the history from the quadrature
kernel, cached by the receiver's position in the source frame and evaluated only until the
window criterion has held for 32 lags after the far S arrival; the primary row of an opening
receiver is its normal traction.
Kernel conditioning found on the way: with surface elements of a whole number of S steps (here
250 m, beta dt = 125 m) fronts cross element ends, or touch the source line, exactly at sample
times, and the quadrature loses digits within beta tshift of such a coincidence. The
prototype's symmetric average over t -+ 1e-4 dt was 2 percent off for a front tangent to the
source line (and depended on floating-point contraction), 1e-3 met a coincidence that gave a
spike of 1e12 Pa; values are stable to 3e-4 for shifts of 7e-4 to 5e-3, and the C tables use
1.7e-3. The prototype's static opening field also used fixed MU = 3.2e10, NU = 0.25 instead
of the material's (1.2e-3 different here).
Check (bin/test_fd_surf, fully_dynamic/test_fd_surf.py, run_tests.sh; needs the prototype's
tdd library): a fault of 4 elements of 500 m dipping 30 degrees, top 500 m deep, under a
surface line of 8 elements of 250 m; all nine blocks (fault, surface slip, surface opening as
sources and receivers), 30 lags, static and normal rows: tables within 1.0e-1 of 3.7e6, static
within 2.9e-8 of 1.1e8 of densesys.py (with the same time average and material constants).
Next (step 2b): the marcher, with the surface unknowns eliminated in every operator K_k
(Schur complement; the fault solvers then see the eliminated operator and known part), and
the setup in rsf_fd.c (a surface line refined near traces, graded outwards; the element
grouping for curved faults).

### M7 step 2b: the virtual free surface in the 2-D marcher (2026-10-31)

fd_march.c: surface segments (kinds FD_SEG_SURF_*) follow the fault segments (fd_sys Nf, Nu);
every operator K_k (first and second order) is built over all unknowns as before and then
the surface unknowns are eliminated: B_ss factorised (LAPACK), P = B_ss^-1 B_sf, and the fault
operators B_ff - B_fs P (shear, with its band) and Kn_ff - Kn_fs P (normal) kept in op->el; per
step q = B_ss^-1 H_s, the friction solvers (slip weakening, rate and state, unchanged) work on
the fault with H_f - B_fs q and Hn_f - Kn_fs q, and the surface rates follow as -(q + P V_f).
The second-order scheme's instantaneous coefficient is rho alpha/2 for opening unknowns (mu/(2
beta) otherwise, per unknown, etai). The spectral ring of the Toeplitz pairs is now kept only
for sources that have a Toeplitz pair (a surface segment, or one element of a curved fault, has
dense pairs only); before, a surface segment longer than the FFT length of the fault overran
the push buffer. The LAPACK calls with a character argument (dgetrs, dgbtrs, also in fd3d.c)
now pass the hidden string length of the gfortran ABI.
Check (fd_dynamic fsrup, run_tests.sh): the prototype's spontaneous rupture of
test_fs_dyn2d.inplane_rupture (slip weakening, normal-stress coupling, NL, 3 km fault of 200 m
dipping 30 degrees, top 400 m deep, surface +-4 km of 200 m, 3 s; full windows):

| case | prototype: |slip| top / middle / bottom, arrival at the top, peak rate | C |
|---|---|---|
| thrust, no surface | 0.249 / 0.819 / 0.520 m, 1.617 s, 2.01 m/s | 0.248 / 0.819 / 0.520 m, 1.617 s, 1.88 m/s |
| thrust, surface | 0.672 / 1.318 / 0.650 m, 1.357 s, 4.50 m/s | 0.671 / 1.317 / 0.650 m, 1.386 s, 4.38 m/s |
| normal, surface | 0.194 / 0.859 / 0.541 m, 1.934 s, 2.01 m/s | 0.193 / 0.859 / 0.541 m, 1.934 s, 1.88 m/s |

The surface tractions stay below 3e-10 Pa. Final slip agrees to 1 mm; the peak slip rate is
6 percent lower in C with or without the surface and the thrust's arrival one step later
(the slip-weakening solvers differ: the prototype's damped Jacobi against C's active set;
not yet traced). A thrust is the prototype's fault mirrored at x = 0 with positive slip
(C's slip weakening slips in the positive direction only, and flipping the tangent alone
leaves the dislocation unchanged, since the normal turns with it). With D2 compression the
results are unchanged at the printed digits; with the rsf_solve window tolerance of 1e-2
instead of full windows the thrust's slip changes by up to 2 percent (0.667 / 1.305 /
0.637 m).
Next (step 2c): the setup in rsf_fd.c (surface line refined near traces, graded outwards; the
element grouping of curved faults), then the prototype's other checks in C (step 3).

### M7 step 2c: the virtual free surface in rsf_solve (2026-11-01)

rsf_fd.c: an in-plane geometry of half-plane elements (interact's plane strain half plane) no
longer stops with "not supported (M7)"; it gets a virtual free surface (fd_surface_2d,
fd_seglist_add_surface): the line y = 0 over the faults' x extent -+ a margin (default twice
the deepest fault depth, -fd_surf_margin), in straight runs of equal elements, each run a slip
and an opening segment after the faults; fault ends within 1 percent of an element of y = 0
are traces and fall on element boundaries; elements of about hf/2 within 4 hf of a trace or of
a top shallower than 2 hf, hf elsewhere (-fd_surf_h_near, -fd_surf_w_near, -fd_surf_h_far; a
warning outside hf/4 .. 1.25 hf, the range in which the second-order marching was stable in
the prototype). The static gate compares the fault's operators with the surface in static
equilibrium (Schur complement of the static tables) with interact's exact half-plane Is and
In. In a phase the surface unknowns start at rest and traction free, the step choice and the
end of the phase use the fault rates only, and only the fault is handed back; the element map
and the slip-rate record include the surface unknowns (global index -1, rate 0 before the
switch: the quasi-static surface response to the slip before the switch is left out of the
seeded history).
Checks (a 30 degree thrust of 8 km, elements of 200 m, -calc_sigma_dot 1):

| fault | surface near the trace | gate Is (shear) | gate In (normal) |
|---|---|---|---|
| top 1 km deep | 100 m, margin 2 km | 1.0e-3 | 2.0e-2 (normal norm 4 % of shear) |
| reaching the surface | 100 m | 2.7e-2 | 1.2e-1 (warning) |
| reaching the surface | 50 m (hf/4) | 8.2e-3 | 6.7e-2 (warning) |

As in the prototype, a trace needs surface elements of about hf/4 and the normal operator
converges more slowly. Earthquake sequence, top 1 km deep, velocity weakening in the middle
70 percent, 80 years: quasi-dynamic events at 10.42 and 40.51 yr (slip of the first 0.30 m);
with the dynamic phases (surface of 135 elements per component) events at 10.42 and 44.61 yr,
mean slip 0.40 and 0.54 m, peak slip rates 0.61 and 0.86 m/s, about 10 s of wall time per
phase, stable. Table building with opening sources is the cost: a +-16 km surface with 50 m
elements near the trace took more than 8 minutes (quadrature of the opening kernel for every
fault receiver); a parallel build and better reuse are needed before Cascadia-size problems.
Check script: src/testing/rsf_solve/test_fd_halfplane.sh (the buried case above: gate below
5e-3 and two dynamic phases in 80 years; about 4 minutes).
Next: step 3 (the remaining prototype checks in C, a small megathrust with a splay), the
table-building cost.

### M7 step 2c: the virtual free surface in rsf_solve (2026-11-01)

rsf_fd.c: an in-plane geometry in a half plane (interact's plane-strain half-plane elements) no
longer stops with "not supported (M7)"; the marcher gets a virtual free surface instead of image
sources (fd_surface_2d, fd_seglist_add_surface in fd_segments.c). The line y = 0 covers the
faults' x extent plus -fd_surf_margin (default twice the deepest fault depth); a fault end within
1 percent of an element of the surface is a trace and lies on an element boundary; elements of
-fd_surf_h_near (default hf/2) within -fd_surf_w_near (default 4 hf) of a trace or of a fault top
shallower than 2 hf, -fd_surf_h_far (default hf) elsewhere, each run of equal elements a pair of
segments (slip and opening, global index -1) after the faults; a warning for elements outside hf/4
to 1.25 hf (NL stability range). The static gate compares the fault operators with the surface in
static equilibrium (Schur complement of the tables' statics) with interact's exact half-plane Is
and In. The dynamic phase starts the surface at rest and traction free, decides step lengths and
the end of the phase on the fault slip rates only and hands back the fault's values; the
element map and the slip-rate record carry the surface unknowns (zero before the switch: the
pre-switch history of the surface is neglected, as the slow pre-switch rates contribute little).
Checks (rsf_solve, 30 degree thrust of 8 km, elements of 200 m):

| fault top | surface elements | gate shear (Is) | gate normal (In) |
|---|---|---|---|
| 1 km | 200 m, x -10 to 17 km | 1.0e-3 | 2.0e-2 (normal norm 4 percent of shear) |
| 0 (trace) | 100 m within 800 m of the trace | 2.7e-2 | 1.2e-1 |
| 0 (trace) | 50 m within 800 m of the trace | 8.2e-3 | 6.7e-2 |

As in the prototype, a fault reaching the surface needs surface elements of about hf/4 at the
trace; the normal operator converges more slowly than the shear operator.
Sequence (top 1 km, rate and state, VW patch over the middle 70 percent, -calc_sigma_dot 1,
80 yr): QD alone has events at 10.42, 40.51, 70.71 yr; QD with FD phases (surface of 135
elements) at 10.42 (phase of 615 steps, 743 s, peak 0.61 m/s, 0.40 m mean slip) and 44.61 yr
(peak 0.86 m/s, 0.54 m), stable; the surface is traction free to round-off in the marcher.
Table building is the cost to watch: a surface of +-16 km (beyond 8 km) took more than 8
minutes (quadrature kernel of the opening sources and slip-source windows evaluated to the
generous bound before the window criterion trims them).
Next: the cost of building the tables; step 3 (the prototype's checks in C, a small megathrust
with a splay, QD against QD plus FD events).

### H11 results (64-core machine, run_h11_measurements.sh "t m s g b", 2026-10-30/31)

Run with the code of 2026-10-30 (before D2 and M7). run_tests.sh: 41 PASS, 7 FAIL there (all
pass in the sandbox; the failing items are to be identified from h11_out/t.log).

Memory of the partitioned TPV14 cross tables (D1, FD3D_DP_TOL 1e-10, one rank):

| dx | lag data | trimmed windows | lags kept | explicit lags per entry (window) | table build |
|---|---|---|---|---|---|
| 1000 m | 93 MB | 129 MB | 46 % | 25 (55) | 52 s |
| 750 m | 342 MB | 554 MB | 39 % | 30 (75) | 210 s |
| 500 m | 2.3 GB | 4.4 GB | 35 % | 41 (118) | 26 min |
| 250 m | 69 GB | 157 GB | 36 % | 93 (259) | 13.6 h |

Gate 2 expected the explicit lags per entry (the strips) to stay at a few, so that the fraction
kept falls as 1/dx; it does not: the explicit lags grow about as fast as the windows, and the
fraction kept settles near 35 percent (2.3 times less than the trimmed windows, about 4.6 times
less than all L lags). The fronts of a square source are not sharp at the 1e-10 tolerance:
the response leaves a quadratic over a width that grows with the number of lags per front
crossing. Looser tolerances help little (1 km: 71 MB at 1e-8 with dumps within 7e-9 of all
lags, 69 MB at 1e-6 within 1.3e-5; 750 m: 226 MB at 1e-6). Since the entries grow as dx^-4 and
the windows as dx^-1, TPV14 at 100 m would need about 100 times the 250 m tables (several TB):
the cross tables need compression in space (low rank between distant blocks) for 100 m.
MPI (TPV14, 500 m, 2 s, mostly table build): 1570, 795, 400, 203, 102 s on 1, 2, 4, 8, 16
ranks (15.4 times on 16), final states identical byte for byte on all rank counts. The stepping
alone was not separated; with 2 s of simulated time the build dominates.
Free surface (H10), at 500 m: the mirror against the mirror plus opening layer (main fault
alone): rupture time rms 0.029 s, top 3 km +0.020 s, top-row slip 3.768 against 3.775 m; the
graded strips (+-15 km): rms 0.022 s, top 3 km -0.001 s, top-row slip 3.503 m (7 percent low).
So the mirror's late near-surface rupture of 0.5 s at 1 km (H10) was mostly under-resolution,
and for vertical strike slip the mirror is the better choice (slip within 0.2 percent); the
strips keep a top-row slip deficit of 6 to 7 percent at 1 km and 500 m, which finer strip cells
reduced at 1 km (H10). TPV14 with strips against the mirror: 750 m rms 0.17 s (main), 500 m
0.044 s (main) and 0.028 s (branch); at 750 m only 70 percent of the main fault ruptures (100
percent at 500 m), the cell size still decides the outcome there.
Strip solve (b; TPV14 at 1 km, strips of 333 m): band preconditioner 3.5 GMRES iterations per
solve, wall 1596 s and 4577 MB against 1757 s and 4894 MB with the dense LU.
Next: the r ladder (stations against SCEC) to 250 m on 16 ranks with the mirror (69 GB of cross
tables, about 4.3 GB per rank); the 7 failing tests; for 100 m, low-rank compression of the
cross tables in space.

### L1: scoping the compression of the dense couplings beyond D1/D2 (2026-11-01)

Where the memory is (diagnostic at 1 km, TPV14 cross tables, typical far entries of 37 to 55
lags): the increments are exactly cubic between the wavefronts (third differences 1e-14 of the
entry's largest value), so the runs of D1 hold them in three coefficients; the stored lags are
those at and right after the four fronts (P and S of the source and of its image), about 4 to 6
per front, because the third differences need 3 lags to restart after a jump. At 250 m the H11
runs stored 93 lags per entry of 259; whether these are still only the fronts, or entries that
used all 8 runs (FD3D_DP_MAXMID) or runs shorter than 6 lags, is the first thing to measure
(measured, H13: up to 70 percent of the entries used all 8; now 32)
(FD3D_DP_DIAG now also prints the entries that used all runs).
Options, in order of effort:
1. Raise FD3D_DP_MAXMID and lower the run threshold if the 250 m diagnostic shows saturation
   (hours; a factor of up to 2 if so, nothing otherwise).
2. Low rank in space for the smooth parts: for a pair of clusters (receivers R, sources S, sizes
   d_R, d_S, distance D > eta max(d_R, d_S)) the cubic coefficients between the fronts and the
   static slope are smooth in (i, j), so they compress by adaptive cross approximation (ACA).
   It removes the per-entry coefficients but not the front lags, which dominate; on its own the
   gain is small.
3. Front-aligned (retarded) low rank: in a far pair of clusters the delays are separable to
   first order, r_ij ~ D + a_i - b_j (plane-wave approximation), so W_ij(l) ~ sum_k U_ik V_jk
   g_k(l - a_i + b_j). The history becomes a source-side aggregation z_k(t) = sum_j V_jk v_j(t +
   b_j), a convolution with g_k, and a receiver-side spread, O(rank (|R| + |S|) window) instead of
   |R| |S| window. The delay error d^2/(2 D) must stay well below c dt, so the admissibility is
   D > d^2/(c dt) (at 250 m, clusters of 2.5 km would need D > 50 km): a single level does not
   cover the near and middle field, and a multilevel version (as in plane-wave time-domain
   methods) is a project of months.
4. A volume method near the faults and the surface (the hybrid option): the BIE keeps the
   planar Toeplitz self terms; the cross couplings and the free surface go to a volume solver.
For the 2-D in-plane Cascadia case the same structure holds (fronts, smooth between them, a
smooth tail instead of zero after S, measured 3x by D2); the immediate needs there are
engineering: polyline segments with dense blocks instead of one pair structure per element pair,
and the table-building cost of the surface (opening kernel evaluations).
Recommendation: measure (1) at 250 m; do the 2-D grouping and table cost now (needed in any case);
decide between (3) and (4) for 4 to 5 faults at 100 m after the TPV14/15 ladder shows how fine
the cells must be.

### M7 step 2d: polyline segments for curved faults, streaming and threaded table builds (2026-11-01)

- fd_segments.c: fault segments that join end to start (within 1 percent of an element) are
  merged into one polyline segment per chain (per element centre, tangent and half-length; the
  element keeps its own tangent, so the slip sign is interact's), when the chain contains a run
  of fewer than 4 equal collinear elements (curved faults); bends between long straight runs
  keep their Toeplitz self tables. Not for the antiplane half plane (images need straight
  vertical segments); FD_NO_POLY=1 switches it off. Element sizes may differ by up to 25
  percent (dt from the smallest; NL range 0.4 to 2 of beta dt / h).
- fd_tables.c: dense pairs are built entry by entry and compressed at once (D2) whenever the
  compression is on (polylines always); the full-window builder, which holds np x lmax values
  (lmax the generous bound), remains for FD_CT_OFF and the table tests. Each entry keeps at least
  its first lag (the instantaneous self term of an element is below the window criterion of
  the far field; dropping it doubled the peak slip rate in the first test). Receiver rows are
  built in 64 chunks with OpenMP threads (fd_tables.o compiled with OPENMP_FLAGS), each chunk
  compressed into its own table and appended in row order, so the tables do not depend on the
  number of threads (station series identical on 1 and 4 threads); the cache of the opening
  kernel is shared under a critical section.
- The history products of the compressed dense tables run on OpenMP threads as well (receiver
  rows in fd_ctab_hist, source elements in fd_ctab_prefix; each row's sum in the same order, so
  the results do not depend on the thread count); rsf_fd.c reports the thread count at setup.
  Before, only the table build was threaded and the dynamic phases (the history products are
  most of their cost) ran on one core.
- coarsen_2d.py resamples each group's polyline into nb = round(S/h) equal pieces (S its arc
  length, h the target length) with the rate-and-state inputs averaged by overlap along the arc,
  for dynamic tests of the Cascadia sections at coarser elements (PD13 at 500 m: 453 elements of
  490 to 519 m; joining whole blocks of 5 elements gave 398 to 594 m, beyond the 25 percent
  that the second-order marching allows).
Instability found with PD13 at about 1 km: the first dynamic phase diverged about 200 s in
(slip rate growing by a factor of 400 every 26 s at k = 1), with surface elements of 1250 m
and of 900 m alike, with and without the splays; the same run in a full space (no surface) is
stable (three events, phases of about 12,000 s). With -fd_tol 1e-3 the megathrust alone with
the surface is stable (event at 21.3 yr, peak 0.77 m/s, mean slip 10.5 m). The window
truncation at 1e-2 of the envelope cuts the tails of the surface couplings, and the surface,
which has no friction, does not damp the error; pairs with a virtual surface segment now use
-fd_tol_surf (default 1e-3). Surface elements outside 0.4 to 2 of beta dt / h are now refused
(the NL stability range).
PD13 at about 1 km with the four splays and the surface (default -fd_tol_surf 1e-3), 700 yr:
dynamic events at 15.83 yr (QD alone: 15.83) and 568.6 yr (QD alone: 606.3), phases of 14,904 s
(peak 0.65 m/s, 9.1 m mean slip, 743 s wall) and 5,003 s (peak 1.13 m/s, 11.2 m, 487 s wall) on
one core, stable; the dynamic first event slips more and the second comes 38 yr earlier.
Checks: a curved fault of 104 elements of 200 m (arc of 30 km radius): one polyline, results
identical to the per-element segments (phase of 1006 steps, peak 0.511 m/s, mean slip 0.7951
m), setup 3 s against 13 s, phase 1.7 s against 3.3 s. Cascadia PD13 coarsened to 225 elements
of 0.9 to 1.1 km: 5 polylines (megathrust and four splays), virtual surface of 208 elements
(refined near the six shallow splay tops), dense tables 306 MB compressed against 2.4 GB of
full windows, static gate against interact's exact half plane 2.0e-2, setup 265 s on one
core; QD alone has events at 15.8, 606 and 1206 yr.

### H13: TPV14/15 resolution ladder against SCEC (FaultMod, 100 m), mirror path, 16 ranks (2026-10-31)

Stations at the surface; rupture time (slip rate above 1 mm/s), slip at 12 s:

| dx | TPV14 main +2 km | TPV14 branch +2 km | TPV15 main -2 km | outcome main (beyond junction) / branch |
|---|---|---|---|---|
| SCEC | 4.72 s, 4.69 m | 4.99 s, 0.62 m | 3.98 s, -5.84 m | |
| 1000 m | 6.50 s, 4.39 m | 6.64 s, 2.25 m | 5.92 s, -7.08 m | TPV14 100 (100) / 100 %, TPV15 57 (0) / 100 % |
| 750 m | 7.90 s, 2.02 m | 7.36 s, 2.31 m | 6.60 s, -4.93 m | 87 (70) / 100, 59 (5) / 100 |
| 500 m | 5.63 s, 4.31 m | 5.85 s, 1.66 m | 4.84 s, -6.53 m | 100 (100) / 100, 57 (0) / 100 |
| 375 m | 5.20 s, 4.77 m | 5.52 s, 0.17 m | 4.44 s, -7.52 m | 100 (100) / 12, 100 (100) / 100 |
| 250 m | 4.94 s, 4.47 m | 5.12 s, 1.63 m | 4.19 s, -6.40 m | 100 (100) / 100, 59 (3) / 100 |

The rupture times converge to the reference (0.22, 0.13 and 0.21 s late at 250 m), the main
fault's slip to within 5 percent (TPV14) and 10 percent (TPV15). The branch does not: at 250 m
it slips 1.63 m where the reference arrests after 0.62 m, and the outcomes jump between cell
sizes (TPV14 branch 12 percent at 375 m, TPV15 main fault beyond the junction 100 percent at
375 m and about 0 otherwise). The junction is where the cells matter: the branch's first
column lies dx/2 from the main fault, so its coupling to the main fault changes with dx. More
reference stations beyond the junction and on the branch are needed to tell which outcome is
right; and the junction treatment (gap rule, first cross lag) has to be checked at 250 m.
Cost at 250 m: 3741 s on 16 ranks (tables and 12 s of rupture).
D1 at 250 m (FD3D_DP_DIAG per rank): up to 70 percent of a rank's entries used all 8 runs, the
saturation that kept the stored fraction near 35 percent; FD3D_DP_MAXMID is now 32 (no
change at 750 m, where no entry used all 8).

### M8: MPI for the 2-D path (2026-11-01)

OpenMP (M7 step 2d) is a stop-gap; MPI is the intended parallelisation, as in 3-D (H7).
- rsf_fd.c: 2-D faults may now run on several ranks. The unknowns of the marcher (segments in
  order: faults, then surface) are split in row blocks, rank r owning rows N r/P to N (r+1)/P - 1.
  Before each pair is built, fd_tables_set_rows passes the rank's rows of the receiver segment;
  the compressed dense builder (fd_pair_build_poly) fills only those rows (the others empty);
  fd_pair_share then gathers the static values (Kd) and takes the largest window over the ranks.
  The Toeplitz pairs of straight parallel segments are small and built in full on every rank.
- fd_march.c: a gather hook (fd_sys->gather) replaces the other ranks' rows by the owners'
  values: of the operators K_k (shear, normal, and the NL C_k) right after assembly, before the
  pruning of round-off, and of the history after the products. The surface elimination, the
  friction solves and the step control then run identically on every rank.
- The phase driver gathers the whole state at the switch and scatters it back at the end
  (fd_full_get / fd_full_put, as in 3-D); station and slip files are written by rank 0; the static
  gate takes each rank's rows of Is and In and reduces the sums.
- Rank independence: every row is computed whole on its owner in the one-rank order. One source
  of rank dependence had to be removed: the cached opening-kernel histories (surface) were
  computed at the first entry's exact position, and entries at the same rounded relative position
  differ in the last bits, so the cached values depended on which entry (and with split rows,
  which rank) came first (1806 of 94,500 dumped table entries differed at 1e-11). An opening
  source's entry is now evaluated at its position rounded to 1 micrometre (the cache key), and
  the length of a cached
  history depends on the position only (not on the receiver or the pair). The half-length of
  the source is rounded the same way: in a coarsened Cascadia section (PD13 at 2 km, surface
  runs of different element sizes) elements of different runs share a key but differ in the
  last bits of their half-length, which again made 115 of 26,523 cached histories depend on
  the rank that computed them; with the half-length rounded, serial, 2 MPI ranks and 2 OpenMP
  threads give identical station series (run_2d_cascadia.sh, part c, compares MPI and OpenMP). FD_MPI_ALLROWS=1 builds
  all rows on every rank (a check that isolates the row split).
- Check: src/testing/rsf_solve/test_fd_mpi2d.sh (also in run_tests.sh): a curved fault of 60
  elements in a full plane (event at 11 yr) and a 30 degree thrust in a half plane with the
  virtual surface (event at 24 yr): station series identical byte for byte on 1, 2 and 4 ranks.

### M9: before a 2-D QD and FD comparison of Cascadia sections (2026-11-01)

Tools:
- run_2d_cascadia.sh: a section resampled to elements of h (coarsen_2d.py); QD alone, setup
  times with MPI and with OpenMP, QD with dynamic phases on MPI and on OpenMP, and a comparison
  (events; MPI against OpenMP station files, which must be identical).
- check_2d_resolution.py: per element Lb = mu' Dc / (b sigma) (mu' = mu / (1 - nu)), the
  process zone at rest Lambda0 = (9 pi / 32) Lb and, for velocity-weakening elements,
  h* = (2 / pi) mu' Dc / ((b - a) sigma); per group the smallest Lambda0 / h and h* / h against
  thresholds (3 and 20 by default, cautious lower bounds of the order of the SEAS benchmark
  recommendations rather than convergence criteria) and the largest element size meeting both.
  PD13 as in the repository at 100 m (Dc 5 cm): min Lambda0/h 23.6, min h*/h 72.8; resampled to
  500 m: 4.7 and 14.6 (199 velocity-weakening elements below 20); both met everywhere for
  elements up to 364 m. The PD13 inputs differ between copies (9,047 elements and Dc of 8 mm in
  one run log): the check has to be run on the inputs used.
- run_2d_sensitivity.sh: one section up to a given time with a base run and variants
  (-fd_tol_surf 1e-4, -fd_tol 1e-3, -fd_vsw 1e-4, -fd_vback 1e-5, -fd_surf_h_near h/4); per run the
  event onsets, phases, mean slip at the end and, where the phase boundaries are the same, the
  per-element phase slip against the base.
Findings so far:
- Normal-stress coupling (-calc_sigma_dot 1, which QD and FD must share in a comparison) needs
  the normal operator of the virtual surface: for PD13 at 1 km its static gate is 1.6e-2 (shear
  2.0e-2), at 2 km 0.51 (refused: the fault tops at 0.3 to 1.2 km depth lie within one element of
  the surface). Sections with normal coupling therefore need elements of about 1 km or less
  near shallow tops.
- -ts_rk_type 3bs is needed for the QD integration after a dynamic phase (the default RK scheme
  ran into a rejection storm after the first PD13 event).
- Sensitivity at 2 km (PD13 resampled, 2 ranks, no normal coupling, one event at 15.56 yr; the
  section is under-resolved there, Lambda0/h about 1.2 and h*/h about 3.6, so the numbers show
  which parameters matter, not their size at a usable resolution):

| variant | mean slip at 17 yr against base | phase slip against base (largest / rms of the largest slip) |
|---|---|---|
| -fd_tol_surf 1e-4 | -1.5 % | 2.1 % / 1.2 % |
| -fd_tol 1e-3 (fault pairs) | +2.7 % | 5.4 % / 2.3 % |
| -fd_vsw 1e-4 -fd_vback 1e-5 (earlier switch) | -0.05 % | (other phase boundaries) |
| -fd_vback 1e-5 (later hand-back) | -0.005 % | (other phase boundaries) |
| -fd_surf_h_near h/4 | +0.6 % | 1.3 % / 0.7 % |

  The switch and hand-back thresholds hardly matter (neglecting the surface's history before
  the switch, and the QD restart, are fine); the window tolerance of the fault pairs matters most
  (the phase took about the same wall time with 1e-3), then the surface's window tolerance and
  refinement. The base run reproduced itself exactly when repeated. To be repeated at a resolved
  element size with normal coupling (run_2d_sensitivity.sh, default calc_sigma_dot 1) before
  choosing defaults; -fd_tol 1e-3 for 2-D in-plane runs is the candidate change.
- PD13 at 500 m with the virtual surface DIVERGES in the first dynamic phase (64-core runs,
  2026-11-01: with and without normal coupling, -fd_tol_surf 1e-3 and 1e-4, MPI and OpenMP alike;
  the phase stays at k = 1 for 5,365 s and the slip rate grows to 5e21 m/s, after which the QD
  integration stops). The same section in a full space is stable (peak 0.37 m/s, k up to 64 after
  2,000 s; sandbox). PD13 at 1 km and 2 km with the surface was stable. Still open: where the
  growth starts and which setting stabilises it; run_2d_sensitivity.sh now reports the first time
  a station passes 20 m/s, takes variants as name=options (commas for spaces) and runs on OpenMP
  threads with the last argument omp (setup about ten times faster than MPI at present).
- Growth of the 500 m instability (station 40, OpenMP run): the rupture peaks at 0.43 m/s
  at 219 s and decays to 0.30 m/s at 255 s; then 1.3 m/s at 290 s, 940 at 325 s, 7.8e4 at 361 s,
  1.2e7 at 396 s (a factor of about 100 per 35 s, e-folding time about 7 s or 100 steps), all at
  k = 1; the 1 km instability with -fd_tol_surf 1e-2 grew in the same way from about 200 s. Space-
  time BIEMs have such instabilities that appear and disappear with the ratio of the time step to
  the element size (Peirce and Siebrits 1997; B4 above for the 3-D surface, unstable for cS dt/hs
  of about 0.85 to 1.05). The surface elements near the shallow tops (hf/2) have cS dt/h = 1.0 at
  every element size here, which makes them the first suspect.
- The growing mode (1 km, -fd_tol_surf 1e-2, slip rates of all unknowns dumped when one passed
  20 m/s at 217 s): a grid-scale checkerboard in the surface's slip unknowns, signs alternating
  element to element, largest in the middle of a long far-field surface run (x 99 to 112 km,
  900 m elements); the shear traction there stays zero, the opening unknowns (0.24 m/s) and the
  fault (1.7 m/s) much smaller.
- Reproduced in fd_dynamic fsrup with a long surface: 5 km thrust of 500 m elements, top 1 km,
  surface +-30 km (or +-60 km) of 500 m elements (cS dt/h 0.5), 400 s:
  windows cut at 1e-2: diverges (1e36 m/s); 1e-3 (+-60 km, 300 s): diverging (3.6e5 m/s);
  full windows (no cut, 300 s): stable (surface 1.6e-7 m/s, fault locked);
  surface elements of h/4 (cS dt/h 2) with 1e-2: surface still at 4 m/s at 400 s;
  collocation offset et 1.5 and 2: much worse (1e97, 1e148);
  surface +-4 km: stable at every ratio (300 s).
  So the cut windows of the surface pairs drive it: the 2-D tails after the cut are not small in
  sum (increments of order 1/t^2, the dropped sum of order the window length times the
  criterion) and the frictionless surface integrates the error. Putting the extrapolated rest of
  the tail on the lag after the cut (tail correction) made it worse (51 m/s at 155 s in the 1 km
  case) and was taken out. Options: windows of the surface pairs to the end of the phase with
  the tails compressed (cost: the opening kernel's quadrature over many lags; an asymptotic
  series for the opening source, as fd_series_inplane for slip, would remove that), or a cut
  late enough to be stable (tolerance study under way).
- The five sensitivity variants at 500 m on 64 cores (2026-11-03: -fd_tol_surf 1e-4, -fd_tol 1e-3,
  -fd_vsw 1e-4 with -fd_vback 1e-5, -fd_vback 1e-5, -fd_surf_h_near 123 m) all diverged in the
  first phase like the base run; none of these settings is the cause.
- The growing mode (dump at |V| = 20 m/s, PD13 at 1 km, -fd_tol_surf 1e-2): a grid-scale pattern
  of the surface SLIP rates, alternating in sign from element to element with an amplitude
  rising towards the middle of a long far-field surface run (x 99 to 112 km), the shear traction
  zero at every collocation point; the opening rates (0.24 m/s) and the fault (1.7 m/s) much
  smaller. Reproduced in fd_dynamic fsrup with a long surface: 5 km thrust of 500 m, surface
  +-30 km or +-60 km; surface elements of beta dt / h = 0.5 diverge within 300 s (also with
  windows of 1e-3), of beta dt / h = 2 grow more slowly (0.02 m/s at 150 s, 1 m/s at 300 s).
  A +-4 km surface was stable for 300 s. A correction of the truncated tails (the rest of each
  window's tail put on the lag after it) made the divergence earlier and was dropped.
- Remedy: the surface rates are filtered after each solve along each surface segment
  (-fd_surf_filter: 0 off, 1 (1 2 1)/4, 2 (-1 4 10 4 -1)/16, the default, which removes the
  alternating pattern and changes smooth rates only at fourth order), except within
  -fd_surf_filter_w (default w_near) of fault traces and shallow tops, where the surface slip
  jumps. The fault rates are not filtered. fd_dynamic fsrup (FD_SURF_FILTER, FD_SURF_FILTER_W):
  the long surface is stable (1.5e-7 m/s at 300 s, with a trace 1e-8 m/s); against the prototype
  (unfiltered there): buried thrust 0.670 / 1.315 / 0.648 m (prototype 0.672 / 1.318 / 0.650),
  buried normal 0.193 / 0.859 / 0.541, thrust reaching the surface 2.180 / 2.052 / 0.864 (2.184 /
  2.057 / 0.867), normal reaching the surface 1.485 / 1.496 / 0.749 (1.486 / 1.496 / 0.750). An
  unmasked filter at the trace cost 6 percent (five-point) to 10 percent (three-point) of the
  thrust's slip at the top.
  rsf_solve, PD13 at 1 km with -fd_tol_surf 1e-2 (which diverged at about 230 s without the
  filter): stable, the phase ends after 13,345 s (peak 0.79 m/s, mean slip 9.31 m; 404 of 470
  surface unknowns filtered). test_fd_mpi2d (1, 2, 4 ranks identical) and test_fd_halfplane pass
  with the filter on; run_tests.sh checks the long surface (fsrup, filter on, 300 s).
- PD13 at 500 m with the filter, shallow tops excluded (64-core machine, 32 threads, 2026-11-03):
  still diverged, but later (phase of 9,064 s against 5,365 s, 124,353 steps). The refined surface
  near the four shallow tops (245 m, beta dt / h = 1) was left unfiltered (+-1,960 m). Since the
  surface slip above a buried top is smooth (the fsrup buried thrust, top 400 m with 200 m
  elements, filtered everywhere: 0.670 / 1.315 / 0.648 m against 0.672 / 1.318 / 0.650 m), the
  shallow tops are now filtered by default and only traces are excluded (-fd_surf_filter_tops 1
  restores the exclusion). PD13 at 1 km, -fd_tol_surf 1e-2, refined surface near the tops, all 530
  surface unknowns filtered: stable (0.54 m/s peak at 207 s, k = 64 by 3,767 s).
- -fd_dump_mode v writes all rates with positions to fd_mode_dump.dat the first time any rate
  exceeds v (the shape of a growing mode, if any).
- PD13 at 500 m with all 920 surface unknowns filtered (2026-11-04, 32 threads): still diverges,
  later and more slowly (the station rate 0.34 m/s at 318 s, 10 m/s at 375 s, 3e3 at 460 s: a
  factor of about 7 per 28 s, e-folding about 14 s, against 7 s unfiltered). The mode (dump at
  20 m/s, 332 s into the phase) is now in the surface OPENING rates of the long far-field run
  (339 elements of 490 m from x = 14.8 km), localised around x = 32.4 km (7 km above the
  megathrust), symmetric, with a wavelength of about 6 elements (3 km): not the grid-scale
  pattern, so the five-point filter (response 0.94 at that wavelength) leaves it nearly intact.
  The surface opening rates there reach 21 m/s while the fault's largest rate is 0.53 m/s and the
  surface slip rates 0.2 m/s. The filtered long surface with a locked fault (fsrup, 5 km thrust,
  +-30 km of 500 m, windows 1e-2) decays (1.5e-7, 4e-8, 1e-8 m/s at 300, 600, 900 s), so the
  surface alone is stable with the filter; the remaining growth needs the fault-surface coupling
  during sustained slip (rate and state, the phase still at k = 1).
  Next: a small reproducer with sustained fault slip, and the spectral radius of the coupled
  step operator (fault plus surface, companion matrix of the windows) against beta dt / h, et
  and the windows, before any further filtering; and, as the robust alternative for 2-D in-plane
  half planes, exact half-plane elastodynamic kernels (Lamb's problem for a line source, by the
  Cagniard-de Hoop method, tabulated per pair), which remove the surface unknowns altogether.
  Until then PD13 runs with the surface are reliable at 1 km (stable over 700 yr) but not at 500 m.
- First-order marching (-fd_nl 0) with the surface diverges already at 2 km (309 s into the phase,
  k = 1), where the second-order scheme is stable: the surface coupling is closer to the stability
  limit than the fault alone.
- MPI against OpenMP at 500 m: the setup took 5,538 s on 16 ranks against 558 s on 16 threads.
  The cached opening histories are shared by the threads but computed separately on each rank,
  and the fault rows (whose surface entries are all different and so are not cached) sit on the
  first ranks only. The row split needs balancing by cost and the cache sharing over ranks.
  The two diverged runs also differed in the 7th digit, which the identity checks at 2 km did
  not show; to be looked at once the runs are stable.

### M7 step 3 (part): a fault reaching the surface, C against the prototype (2026-11-01)

fd_dynamic fsrup with the fault top at 0 puts the trace on a boundary between two surface
elements (as test_fs_dyn2d.inplane_rupture with stagger). 3 km fault of 200 m dipping 30 degrees,
surface +-4 km of 200 m, slip weakening with normal coupling, NL, 3 s, full windows:

| case | prototype: slip top / middle / bottom, arrival at the top, peak rate | C |
|---|---|---|
| thrust | 2.184 / 2.057 / 0.867 m, 1.241 s, 12.41 m/s | 2.181 / 2.052 / 0.864 m, 1.241 s, 12.44 m/s |
| normal | 1.486 / 1.496 / 0.750 m, 1.703 s, 4.44 m/s | 1.485 / 1.496 / 0.750 m, 1.703 s, 4.43 m/s |

Slip within 5 mm, the arrival at the trace in the same step and the peak slip rate within 0.3
percent (for the buried fault, top 400 m, the peak was 3 to 6 percent lower in C, see step 2b).
Both cases are in run_tests.sh (within 1 cm). Remaining from step 3: an antiplane surface
against images, and a megathrust with a splay (QD against QD with dynamic phases), now covered
in practice by the PD13 runs (run_2d_cascadia.sh).

### M10: exact half-plane kernels for 2-D in-plane instead of the virtual surface (2026-11-04)

Decision (with Thor, 2026-11-04): the surface filters are a kludge; the virtual surface is to be
replaced by exact half-plane elastodynamic kernels for 2-D in-plane faults, which leave the
fault slip as the only unknowns (no surface unknowns, no surface instability, smaller systems,
simpler MPI), after a short look at the coupled instability.
Route 1 (short look): a cheap reproducer of the coupled fault-surface growth was not found (a
12 km thrust of 500 m elements with a surface of +-40 km, unfiltered, -fd_tol_surf 1e-3: stable,
its phase short, 592 s, the slip decaying quickly; the PD13 phases stay at k = 1 for hundreds of
seconds with the fault still slipping). Not pursued further for now.
Route 2, method: the discrete wavenumber method (DWN; plane-wave expansion in the horizontal
wavenumber k at complex frequency omega), in preference to Cagniard-de Hoop, because the
free-surface reflection is solved numerically per k (2 x 2 system for the reflected P and S
potentials) rather than through ray-by-ray contour mappings with head waves and quartic roots,
and because the segment integral is analytic per k (a dipping segment adds the factor
2 sinh(c a) / c, c = -i k s_x + nu s_z). Formulation (fully_dynamic/halfplane_dwn.py, x horizontal,
z depth): the 2-D full-plane Green's tensor G_ij = [k_b^2 delta_ij g_b + d_i d_j (g_b - g_a)] /
(rho omega^2), g_c = (i/4) H_0(k_c r) = (1/2 pi) int exp(i k x - nu_c |z|) / (2 nu_c) dk; the line
moment of unit slip mu (s n + n s); the upgoing part's traction at z = 0 cancelled by reflected
P and S waves; stresses at the receiver from the derivatives (i k, -nu). Time domain: the ramp
(unit slip rate) has the transform -1 / omega^2; complex frequency omega_I = 18 / T against the
wrap-around of the growing ramp; sources repeated every L >= 2 alpha T.
Checks:
- full plane (DWN against the closed form, inplane.segment_ramp_stress): 3e-4 relative after the
  first arrivals at N = 2048 frequencies (1.8e-3 at t = 0.2 s, at the S front); errors of a few
  percent with omega_I T = 6 came from the wrap-around of the growing ramp, not resolution;
- static (check_halfplane_dwn_static.py): the transfer function at a small frequency against
  Crouch and Starfield's half-plane solution (tdd_coeff) for horizontal and dipping (30, -50
  degree) segments at 0.8 to 5 km depth: within 4e-7;
- dynamic (check_halfplane_dwn.py): unit slip rate on one element of a 30 degree fault (top 750 m,
  elements of 250 m), traction on an element 500 m further down dip, against the virtual-surface
  prototype (densesys, kinematic, surface +-10 km of 125 m): the totals agree to 0.5 percent
  after the reflected arrivals and to 1.4 percent at most (at the reflected P arrival, 0.37 s, where
  the virtual surface smears the front; doubling the DWN frequencies to 8192 changed nothing,
  so the remaining difference at the front is the virtual surface's).
Plan for the C implementation:
1. Tables: half-plane pair table = the existing exact full-plane table + a reflected part from
   DWN. Per complex frequency the reflected parts of all pairs are matrix products,
   P_rows (Nr x Nk) A_cols (Nk x Ns) for the P and the S waves and for the shear and normal
   traction rows; then one FFT per pair to the lags, the static rate subtracted (Crouch and
   Starfield, ihalf = 1) and the windows compressed (D2). Cost for PD13 at 1 km (225 elements,
   windows of about 70 s, Nk about 7,000, 700 frequencies) about 1e12 floating-point operations,
   split by receiver rows over MPI ranks like the dense tables (M8).
2. rsf_fd.c: in-plane half planes use these tables (no surface segments); the virtual surface
   stays available (-fd_halfplane_method surface) for comparisons.
3. Checks in C: against halfplane_dwn.py per pair; static gate against Is (exact now up to the
   DWN parameters); the fsrup ruptures and PD13 at 1 km against the virtual surface where both
   are stable; PD13 at 500 m (which diverged with the surface).
Open: the DWN parameters (T, omega_I, L, Nk) per pair window; accuracy at reflected fronts for
shallow elements (a Cagniard-de Hoop evaluation would be exact there if needed).
Step 1 done (2026-11-04): src/rsf_solve/fd_hpdwn.c, the reflected part in C (fd_hpdwn_reflected:
sources, receivers, times; port of halfplane_dwn.py, part "refl"), equal to the prototype to
1e-13 (bin/test_fd_hpdwn, fully_dynamic/test_fd_hpdwn.py, in run_tests.sh). This first version
loops over frequencies, wavenumbers, sources, receivers and times (cost Nw Nk Ns Nr nt), for the
checks only. Next: per frequency the matrix products over k (BLAS) with the projected tractions
of each receiver, the spectra of all pairs kept for one inverse FFT per pair on the lag grid
(T = N dt), the static rate from interact's exact Is and In, then rsf_fd.c.
Step 2 done (2026-11-04): fd_hpdwn_batch, the reflected shear and normal tractions (fd_project's
convention) of all (receiver, source) element pairs at the lags: per complex frequency the
wavenumber sums are one zgemm, (2 Nr x 2 Nk)(2 Nk x Ns), with the source amplitudes of the
reflected P and S waves and the receivers' projected tractions per unit amplitude; the spectra of
all pairs are kept and one FFT per pair gives the lags. The static reflected tractions come
from the same sums at a small frequency (period 4,000 km). The lag grid alone is not enough:
band-limited at the lags' Nyquist frequency the reflected fronts ring (6.5 percent against the
prototype for a 30 degree fault of 250 m with its top at 500 m); the time grid is refined q
times (FD_HPDWN_Q, default 8): 1.4 percent at q = 4, 0.7 percent at 8, 0.4 percent at 16. Static
reflected tractions against Crouch and Starfield (half minus full plane): 1.2e-5.
(bin/test_fd_hpdwn_batch, fully_dynamic/test_fd_hpdwn_batch.py, in run_tests.sh.)
Cost: frequencies (N / 2, N = 2.5 q nt) times the zgemm (8 Nr Nk Ns flops). PD13 at 1 km (225
elements, nt about 600, Nk about 2e4) about 5e13 flops at q = 8, at 500 m about 16 times that;
fine on a 64-core node up to 500 m, not at 100 to 250 m, where a time-domain evaluation of the
reflected rays (Cagniard-de Hoop, cost pairs times lags) would be the better choice.
Next: the half-plane pair tables in fd_tables.c (full-plane entries as now plus the reflected
batch, the static rate from the batch or from interact's Is/In) and the switch in rsf_fd.c.

### M10 step 3 (in progress): exact half-plane kernels in rsf_solve and fd_dynamic (2026-11-05)

- fd_tables.c: with fd_tables_set_halfplane(1) every in-plane fault pair is dense and gets the
  reflected tables of fd_hpdwn_batch (window three S times along the image paths, the static
  reflected part added to Kd); fd_hpdwn_batch works in receiver blocks (FD_HPDWN_MEM) and limits
  the wavenumbers per frequency to 1.2 omega / beta plus the evanescent decay over the shortest
  image path (half the cost, the same results). rsf_fd.c uses this for in-plane half planes;
  -fd_hp_surface 1 selects the virtual surface (for comparisons until it is removed).
- Static gates (30 degree thrust of 200 m, top 1 km, or 3 km with top 400 m): shear 7.7e-8 and
  2.9e-7, normal 1.1e-6 and 7.1e-6 against interact's exact half-plane Is and In; the virtual
  surface gives 4.1e-3 and 2.2e-2 on the second fault.
- fd_dynamic fsrup with surface 2 (exact kernels) against the virtual surface (slip top / middle /
  bottom, 3 km fault of 200 m, 30 degrees, 3 s):
  buried thrust (top 400 m): 0.673 / 1.322 / 0.663 m against 0.671 / 1.317 / 0.650 m;
  buried normal: 0.229 / 0.916 / 0.563 m; the virtual surface of +-4 km gave 0.193 / 0.859 / 0.541,
  with +-8 km 0.229 / 0.916 / 0.562 and +-16 km 0.229 / 0.916 / 0.563, the arrival at the top
  1.905 s in all three exact or long cases: the +-4 km surface of the prototype's tests was too
  short for the normal stress (without normal coupling the +-4 km surface and the exact kernels
  agree to 1 to 2 percent), and the exact kernels are confirmed;
  thrust reaching the surface: 2.305 / 2.087 / 0.898 m against 2.181 / 2.052 / 0.864 (+-4 km) and
  2.196 / 2.057 / 0.868 (+-16 km, surface elements of hf at the trace, where the prototype found
  hf / 4 necessary for the statics): 5 percent at the top, to be settled with hf / 4 at the trace;
  normal reaching the surface: 1.562 / 1.555 / 0.773 m against 1.486 / 1.496 / 0.750 (+-4 km) and
  1.550 / 1.551 / 0.774 (+-16 km), within 1 percent.
- The C reflected tables against halfplane_dwn.py for the shallowest elements (top 400 m, 200 m)
  differ by up to 7 percent of their largest value at q = 8, at the reflected fronts, and 1.2
  percent at q = 32; the ruptures did not change between q = 8 and 16.
- Thrust reaching the surface, settled (2026-11-05): the exact kernels at q = 16 give
  2.304 / 2.085 / 0.899 m (q = 8: 2.305 / 2.087 / 0.898), converged; the virtual surface of
  +-16 km is not converged at the trace: surface elements of 200 m 2.196 / 2.057 / 0.868, of 100 m
  2.429 / 2.088 / 0.844 m; of 50 m (+-8 km) 2.302 / 2.079 / 0.851 m, the top within 0.1 percent of
  the exact kernels.
- Removed (2026-11-05), at Thor's request once the exact kernels worked: the in-plane virtual
  free surface (surface segments FD_SEG_SURF_SLIP / FD_SEG_SURF_OPEN and fd_seglist_add_surface,
  the opening kernel fd_kernels_open.c and fd_kernels_open_gen.c with gen_inplane_open_c.py and
  test_fd_open, the opening-history cache, the surface tables and test_fd_surf, the elimination
  of the surface unknowns in fd_march.c, the static gate's Schur complement, the surface filters,
  the options -fd_surf_h_near, -fd_surf_w_near, -fd_surf_h_far, -fd_surf_margin, -fd_tol_surf,
  -fd_surf_filter, -fd_surf_filter_w, -fd_surf_filter_tops, the fsrup surface arguments, the
  prototype's test_fs_dyn2d.py, test_fd_open.py, test_fd_surf.py). The Python prototypes
  densesys.py and inplane_open.py stay, since the 3-D surface prototypes (fs3d_*.py) and
  check_halfplane_dwn.py use them. fd_dynamic fsrup now runs the exact half plane (or the full
  plane): usage fsrup sense halfplane [Lf] [hf] [top] [T] [dip]; run_tests.sh checks the four
  ruptures against the values above within 1 cm. The sections M7 to M9 above describe the
  removed approach and are kept as the record.
- Cost (2026-11-05): the time refinement of the reflected fronts costs q^2 (frequencies times
  wavenumbers); the default is now q = 4 (FD_HPDWN_Q; 1.4 percent of the largest value at the
  fronts in test_fd_hpdwn_batch, 0.7 at 8), which moves the top slip of the thrust reaching the
  surface by 6 mm (2.299 against 2.305 m at q = 8), the other ruptures by at most 1 mm. A window
  of 1.25 instead of 2 times the lags failed (errors of order 1): the complex frequency that damps
  the wrap-around (omega_I T = 18, FD_HPDWN_WIT) amplifies the truncation errors by
  exp(omega_I t) towards the end of the window. Each MPI rank computes the reflected tables of its
  rows with zgemm; an optimised BLAS may sum in an order that depends on the matrix size, which
  would break the identity of results across rank numbers (reference BLAS keeps it).

### M10 note: cost of the reflected tables per wavenumber (2026-11-13)

PD13 at 500 m ran for days of CPU time in the reflected tables of the megathrust's own pair. Two
causes: the receiver blocks (32 with the former 2e9 bytes; master now defaults to a quarter of
the physical memory), each of which repeated the sources' amplitudes at all frequencies; and the
amplitudes and receiver factors recomputing per source and per receiver what depends only on
the frequency and the wavenumber (the vertical wavenumbers, the free-surface system, the
incident Green's terms, the reflected stresses per unit amplitude). kw_setup now computes those
once per (frequency, wavenumber); a source adds its moment, segment integral and phases, a
receiver its two exponentials and the projection. Batch test (single core): 6 elements 2.1 -> 1.3
s, 12 elements 12.8 -> 6.9 s (the zgemm is unchanged); the lag series equal the former ones to
6e-13 and the prototype to 3e-3 (12 elements, top 300 m, q = 4); the static part, ill-conditioned
at the small frequency, moved by up to 1.7e-5 relative (it agreed with Crouch and Starfield to
1.2e-5 before; not rechecked, the sandbox had no Fortran compiler for the tdd library).
PD13 at 2 km with the exact kernels (jackie, 16 threads, 2026-11-13): setup 3,635 s for 113
elements (static gate 2.5e-6), then one phase of 1,896 steps over 5,642 s, peak 1.52 m/s, mean slip
10.68 m, stable. The setup time points to a BLAS without threads doing the zgemm. Two changes:
(1) the wavenumber products G = R S on OpenMP threads in fixed order (own_product, the default;
bit for bit equal to a reference BLAS's zgemm; FD_HPDWN_ZGEMM=1 for the BLAS); (2) the source
period L = 1.1 alpha nt dt + 2 extent instead of alpha T + 2 extent (the images need only arrive
after the last lag used, not after the window T, which is twice that): 1.1 to 2.5 times faster in
the batch test, the series changed by at most 7e-7 of their largest value (FD_HPDWN_LFULL=1 for
the former period).

### M10 note: settings of the reflected tables at 2 km (2026-11-16)

PD13 at 2 km (113 elements), exact kernels, one phase at 15.83 yr (16 threads):
| setting | setup + run wall | phase: steps, peak, mean slip |
|---|---|---|
| q = 4 (jackie) | 3,226 s | 1,896, 1.520 m/s, 10.6819 m |
| q = 2 (walter) | 1,734 s | 1,897, 1.526 m/s, 10.6819 m |
The static gate is 2.544e-6 in both. q = 2 changes the peak slip rate by 0.4 percent; the two
machines differ, so the time ratio is only indicative. The window option (FD_HPDWN_WIN) was not
yet in that binary (720 lags in both). The wavenumbers were set at all frequencies by the
evanescent cutoff over the shortest image path (40 / zsum with zsum 2.3 km for the megathrust
top at 1.15 km, beyond the S-wave number at the highest frequency): now FD_HPDWN_EVA, default 25
(exp(-25) = 1.4e-11), which changes the batch test's series by 3e-7 and saves about 20 percent.

### M11: reflected waves by Cagniard-de Hoop (time domain), prototype (2026-11-19)

Aim: the reflected half-plane tables at 250 m and finer, where the DWN tables (fd_hpdwn.c) cost
too much (window squared: frequencies times wavenumbers). fully_dynamic/halfplane_cdh.py,
check_halfplane_cdh.py.
- Rays: the reflected field splits into (P,P) (P,S) (S,P) (S,S) (incident up-going type, reflected
  type); in the Laplace domain the four summed equal the DWN reflected spectrum to 1e-10 (k =
  i q s, omega = i s). Each ray's amplitude F(q) (stress per unit slip without exp(-s tau)) is
  homogeneous of degree 1 in s, so the ramp response of a point source is (1/pi) Im[F(q) dq/dt]
  on the Cagniard path tau(q) = q X + eta1 zs + eta2 zr = t (an early version off by a factor s:
  the degree was misread; the Laplace-domain check found it).
- Paths: from the Snell-law saddle (geometric arrival) into the upper half plane; closed form for
  (P,P) and (S,S), Newton continuation for the converted rays (equal to the closed form to 1e-17
  where both apply, also at 640 s).
- Ray by ray against DWN with the same ray amplitudes (200 m segment, 30 degrees, X 700 m, source
  1.5 km, receiver 0.9 km deep): 7e-5 to 1.2e-4 for all four rays, also for X -3 km, 0.6 and 0.15
  km deep (1e-5 to 2e-4).
- Segment: point responses along the segment, midpoint rule first: totals 1 to 54 percent off,
  since the rays are much larger than their sum (largest ray / total 480 at 2 s, 8e7 at 40 s,
  growing like t^4; each ray like t^5) and the midpoint rule is poor at the 1/sqrt fronts. Now
  the breakpoints where the arrival time t0(tau) equals t are found (on a grid of 64 and by
  bisection) and each piece is integrated with a cosine substitution (Gauss-Legendre, 16 = 32
  nodes to the printed digits): totals against DWN (8192 frequencies) 4.1e-4 and 9.2e-4 of the
  largest value, DWN itself not converged at that level (8.8e-3 at 4096 frequencies, 2.2e-3 at
  16384, with fixed T and L). No separate head-wave treatment was needed for these geometries.
- Late times: the slope approaches the reflected static rate (Crouch and Starfield, half minus
  full plane) as 1/t^2: 1.7e-2 at 10 t0, 5e-3 at 20 t0, 1.2e-3 at 40 t0, then the cancellation of
  the rays wins (4e-3 at 80 t0, 0.2 to 0.4 at 160 t0). Beyond 40 t0: R = K t + c - b / t, c and b
  fitted at 30 and 40 t0; fitted at 15 and 20 t0 it reproduces direct CdH at 30 and 40 t0 to
  5e-5 of R (1 to 4 percent of R - K t). A fit c + d/t + e/t^2 over 0.7 to 1 times 6 t0 extrapolated
  badly (10 percent of R - K t).
Plan for C (fd_hpcdh.c, replacing fd_hpdwn_batch where the window is long; DWN stays as reference):
per entry the arrival times t0(tau) of the four rays once (Newton instead of bisection for the
saddles), per lag the breakpoints and 16 nodes per piece, the path at each node from the previous
lag's (warm start), the tail beyond 40 t0; after the last front, every m-th lag and cubic
interpolation. Estimated 1e4 to 1e5 flops per entry and lag, i.e. about 4e13 for PD13 at 250 m
(900 elements, about 800 lags per entry on average), minutes on 64 threads, against tens of
hours for DWN at q = 2.

### Audit of 2026-11-20: benchmarks, documentation, efficiency (in progress)

Asked by Thor: match all benchmark comparisons with the fastest settings that keep them within
reasonable tolerances; document all code; reassess efficiency and accuracy.
- test_hd.py now checks the current prototype (fault-1 end 5.283 s, trigger 5.788 s at 15.45 km,
  fault 2 ruptures 19 km; no trigger at 1 km), Harris and Day's values in its docstring. The C
  reference ref_hd_D_W500_dx100.txt regenerated with dump_hd.py is identical to the stored one,
  so the C tests compare with the current prototype.
- fully_dynamic/benchmarks/README.md lists the benchmarks, references, drivers, recorded results
  and tolerances; TPV205-2D and BP1 need the untracked series (proto/ref), TPV14/15 the SCEC
  station files.
- Complex arithmetic: gcc checks every complex product for NaN (C99 Annex G) and calls __muldc3
  on that path, which keeps the batched FFT and the convolution loops of fd_march.c from
  vectorising. The makefile now adds -fcx-limited-range to fd_fft, fd_march, fd3d, fd_hpdwn,
  fd_hpcdh and rsf_fd if the compiler accepts it: the cycle test's dynamic phases 6.6 and 7.5 s
  -> 5.7 and 6.6 s, slip files bit-identical (a product's formula is unchanged); the DWN batch
  static moves from 1.1e-5 to 1.2e-5 against Crouch and Starfield (its divisions now use the
  plain formula). unit,ruptures: 54 PASS in 435 s (629 s before).
- Documentation census (routines without a comment above their definition): fd3d.c 80 of 167,
  fd_march.c 15 of 34, fd_tables.c 18 of 31, rsf_fd.c 15 of 38, fd_kernels.c 9 of 12,
  fd_series_coeffs.c 9 of 9 (generated), fd_fft.c 10 of 10, fd_segments.c 5 of 7, fd_band.c 4
  of 4 (now commented), fd_hpdwn.c 4 of 13, fd_hpcdh.c 5 of 21; 174 of 346 in all (some are
  documented in their headers). To do file by file, with the efficiency and accuracy review.

### Options instead of environment variables, 3-D and test drivers (2026-12-06)

fd_opts.c now holds one table of all settings (name, kind, address): rsf_solve looks each name up
in its options (fd_read_opts loops over fd_opts_name and calls fd_opts_set; a switch without a
value counts as 1, a bad value stops with a message), and the test drivers set them from their
command lines (fd_opts_args). The 3-D library reads fd_opt instead of 27 getenv calls: -fd3d_nk,
-fd3d_kdamp, -fd3d_active (was FD3D_NO_ACTIVE), -fd3d_dp, -fd3d_dp_tol, -fd3d_corners,
-fd_strips_solver lu|circ|bj (FD_STRIPS_GMRES was circ), -fd_strips_trim (was FD_STRIPS_NOTRIM),
-fd_surf_jacobi, -fd_surf_aa (was FD_SURF_NOAA), -fd_msurf_cut, -fd_msurf_taper,
-fd3d_h6_junction, -fd3d_h6_gap, -fd3d_dump <file>, and the diagnostics -fd3d_debug,
-fd_debug_iters, -fd_strips_diag, -fd3d_dp_diag. The drivers' own case switches (FD3D_NL,
FD_CONV_B, FD3D_TPV14_STATIONS, ...) are "-name value" pairs on their command lines with the
name in lower case (-fd3d_nl 1, -fd_conv_b 16, -fd3d_tpv14_stations 0:2000:0,1:2000:0), kept by
fd_opts_args for fd_arg (positional arguments, negative numbers and "-" stay positional).
run_tests.sh passes options throughout; no FD_* or FD3D_* variable is read anywhere now.

### The in-plane FD error found: the window of the half-plane tables (2026-12-20, Claude Code on walter)

Plan of HANDOFF.md section 4, in order; definitions on both sides are listed in
benchmarks/sem2dpack_rupture/cmp_fsrup.py (slip, potency over 0..Lf, rupture time at 0.1 m/s,
stations interpolated linearly).

1. Whole plane, in-plane, slip weakening (TPV205-2D): the reference already existed. The prototype
   was compared with E. Dunham's MDSBI at 6.25 m (ref/, section "Time accuracy"); HANDOFF's "only
   against the prototype" was wrong. C, second order, 50 m, against MDSBI: arrivals +24.5 / +14.8 /
   +6.7 ms, peak slip rates +2.2 / -2.4 / -4.2 percent, final slip +0.04 / -0.01 / +0.66 percent at
   -4.5 / -7.5 / +12 km. The direct in-plane kernels are right at 12 s and 30 km.
2. (antiplane control) skipped: BP1 agrees.
3. Half plane against sem2dpack: new driver output `fd_dynamic fsrup ... -fd_fsrup_out PREFIX` and
   benchmarks/sem2dpack_rupture/ (sem2dpack master, one-sided, graded mesh; the cycle branch builds a
   PETSc matrix even in dynamic runs, which overflows at 100 m and takes 12 to 21 GB at 200 m).
   Vertical fault of 15 km from the surface, 30 s, slip weakening as fsrup. With the window that
   fsrup uses (-fd_fsrup_tol 1e-12: every lag), potency 1.004 of sem2dpack's at 100 m (sem2dpack
   elements 200 m, ngll 5), slip within 0.3 to 0.6 percent along 0.1 to 0.9 Lf; whole plane 1.014 at
   100 m and 1.009 at 50 m. rsf_solve's rupture starts 0.4 s earlier everywhere (nucleation 0.36 MPa
   above strength), propagation times agree. So the tables themselves, direct and reflected, are right.
   With the window tolerance of the cycles (1e-2), the same rupture reached the surface after 29 s
   instead of 6.4 s, potency 0.29.
4. The cycle path, BP3-FD 90 degrees, 100 m, first event (mean slip 0..40 km to the end of phase
   1): reference 1.0265 m; -fd_coarse 0, -fd_xi 0.05 and -calc_sigma_dot 0 all 1.0265 m; -fd_tol 1e-4
   1.5224 m and peak slip rate 13.2 m/s (sem2dpack 1.5255 m at the end of its dynamic phase, 16.9
   m/s). The window tolerance is the whole effect.

Cause, two parts, both in the per-entry window of the dense in-plane tables (fd_pair_build_poly,
which builds every half-plane pair): an entry's window ended at the last lag where |W| exceeds
tol times its static envelope, mu (2a)^2 / (2 pi (1 - nu) r^2) dt, r the direct distance.
(a) For deep elements of a fault normal to the surface the reflected part is smaller by about
(r / r_image)^2: the window ended before the reflected arrival, dropping it together with the
increments -k dt that hold the reflected static part back until the arrival. Fixed: hp_env (the
envelope with the image distance), hp_last (the last lag where the reflected increments exceed tol
times it); the window extends to it, the direct lags are computed at least as far (poly_entry
lmin), and the entry is compressed to the smaller envelope. fsrup at 100 m then: arrival at the
surface 6.65 s, potency 0.876 at tol 1e-2, 0.883 at 1e-3, 0.950 at 1e-4.
(b) The rest is the dropped tail: in 2-D the increments decay algebraically, so the sum of the
dropped lags is of order tol times the envelope times the window length, and during slow slip it acts
as a damping. It grows as the elements get smaller (more lags per window), which is why 50 and 100 m
were both low. New option -fd_tail (default 1): the sum of the lags beyond the window is added to
the last kept lag (tail_lump); beyond the computed lags it is the large-time series with dt ->
infinity (fd_series_inplane's increments telescope), so the tail to infinity is one evaluation.
Exact for a slip rate constant over the window. fsrup at 100 m, potency against sem2dpack: tol
1e-2 1.018, 1e-3 1.012, 1e-4 1.005, every lag 1.004; rupture times as with every lag. (A first
version lumped only the computed lags and needed every lag up to lmax; one that stopped the direct
lags early lumped the direct tail at the end of the reflected window, too late: 0.965 at 1e-4.)

BP3-FD 90 degrees with both, 100 m, -fd_tol 1e-2: first event mean slip 1.5089 m, peak 12.9 m/s;
slip at 0 / 5 / 10 / 12.5 / 15 km 3.918 / 3.954 / 3.797 / 3.075 / 2.363 m against sem2dpack 3.992 /
4.002 / 3.848 / 3.291 / 2.401 m (-1.9 / -1.2 / -1.3 / -6.6 / -1.6 percent; before 2.588 / 2.712 /
2.749 / 2.156 / 1.628 m); second event at 275.60 yr, 91.67 yr after the first (sem2dpack one-sided
91.48, two-sided 91.85; rsf_solve before 99.95 at 50 m). Phase wall time unchanged (99 s), lag data
492 against 288 MB.

50 m (fd_checks/bp3/bp3_thrust_90_dz50_tail, -fd_tail 1, to 300 yr, finished 2026-12-20): first
event at 183.917 yr, mean slip 1.5173 m (100 m 1.5088), peak 15.0 m/s (100 m 12.9, sem2dpack 16.9);
slip at 0 / 5 / 10 / 12.5 / 15 km 3.935 / 3.973 / 3.814 / 3.084 / 2.370 m (100 m 3.918 / 3.954 /
3.797 / 3.075 / 2.363; sem2dpack 3.992 / 4.002 / 3.848 / 3.291 / 2.401); second event at 275.619
yr, 91.70 yr after the first, mean slip 0.9503 m (100 m 0.9595). Phase wall times 1121 and 905 s.
The deficit at 12.5 km (6 percent) does not change from 100 to 50 m; not explained (resolved below:
a measurement artefact). sem2dpack's own
resolution, single rupture: elements 200 to 100 m change its potency by 0.1 percent, the
Kelvin-Voigt row by 0.04 percent; fsrup 100 m against sem2dpack 100 m: 1.003 (every lag), 1.017
(tol 1e-2 with -fd_tail).

Whole plane (-full_space 1, Toeplitz tables, no tail treatment): BP3 90 degrees at 100 m, first
event identical at tol 1e-2 and 1e-4 (0.7800 / 0.7801 m), second event 159.48 / 161.87 yr, 0.7253 /
0.7498 m. The tail matters much less there; a tail treatment for the Toeplitz builder is open.

Tests: unit and ruptures pass (56); new check "half plane rupture, window 1e-2 with tail" (the fsrup
case above against every-lag values, 0.25 m; the faulty versions give 2.77 and 8.97 m at the top).
Not checked: dipping faults against sem2dpack (needs a two-sided unstructured mesh), the reflected
tail beyond its window (-fd_hpdwn_win), rate-and-state single ruptures. All in-plane half-plane
results before this date (Cascadia sections, BP3-FD, orientation study) need to be redone.

### sem2dpack checks complete; in-plane FD events too small; hand-off for Claude Code (2026-12-20)

run_fd_checks.sh on walter: BP1 (antiplane) first event, rsf_solve 50 m against sem2dpack h0 0.2
km: slip at 0, 5, 10, 12.5, 15 km within 0.4 to 4.5 percent, mean 1.5650 against 1.5656 m; QD/FD
recurrence 77.7 / 112.6 yr. BP3 at 90 degrees (in-plane) first event: rsf_solve 27 to 31 percent
lower at every depth (2.77 against 3.99 m at the surface); sem2dpack one-sided and two-sided
identical (1.7151 m). QD first events in-plane and antiplane about the same size. So rsf_solve's
in-plane FD stress transfer is too weak; next: single dynamic ruptures (TPV205-2D whole plane,
then the half plane) against sem2dpack. HANDOFF.md rewritten for the move to Claude Code.

### NaN entries in the Cagniard-de Hoop tables of vertical faults; runaway guard (2026-12-19)

BP3 at 90 degrees and 50 m (walter) blew up in phase 1: from about 20.6 s slip rates grew without
bound, first at 35 km and moving up the fault at the P speed, to 1e21 m/s, and the phase kept
stepping at dt_min (GB of station data). Tests: whole plane (-full_space 1, no reflected tables)
stable at 50 m (two events, peaks 9.0 and 7.2 m/s); -fd_kmax 1 (no coarse substeps) blew up as
well (station data at 6408 s non-finite); -fd_hp_method dwn: tables not finished after days.
Direct test of the reflected-wave tables (test_fd_hpdwn_batch with the dip as a sixth argument,
built without PETSc): fd_hpcdh gives isolated NaN entries for vertical (and 89.99 degree) segments,
at both 50 and 100 m, near the surface and at depth (e.g. 19 of 768000 entries for 16 elements of
50 m at 20 km, 3000 lags), at the lags of the reflected arrivals; none in the 30, 45, 60 degree
cases tried. Cause: cdh_seg_ray integrates over the source segment in pieces between breakpoints
where the arrival time equals t; for a vertical segment (all image paths with zero horizontal
offset) two breakpoints can coincide to rounding, leaving a piece of width about 1e-12, whose
nodes sit at the arrival and give a NaN Cagniard path point (q, dq/dt). Fix: pieces narrower than
1e-9 of the segment half-length are skipped (their weight is nil), and nodes with a non-finite
dq/dt contribute nothing and do not seed the next lag's warm start. With the fix: no non-finite
entries in all the cases above; the formerly NaN entries take values in line with their
neighbours; all other entries unchanged (3 of 767981 finite entries changed by at most 2e-3 of
7.3e4); 30, 45, 60 degree tables bit-identical; vertical CdH against DWN within 7 percent of the
largest entry at the arrivals (as at 30 degrees, DWN being band-limited). Not yet shown: that the
NaNs caused the 50 m instability (how the compressed tables carried them is not checked) and
whether the 100 m results change. A 2-D phase now stops the run when a slip rate is non-finite or
above -fd_vmax_abort (1e3 m/s).

### sem2dpack BP3-FD 90 degrees against rsf_solve (2026-12-09)

Walter runs (benchmarks/sem2dpack_bp3/HANDOFF_sem2dpack.md, "Walter results"): sem2dpack's first
event slips 1.72 m on average (both resolutions) against 1.03 m in rsf_solve; long term sem2dpack
(h0 200 m) gives a two-event cycle of mean 93.3 yr against rsf_solve FD 91.1 (QD 89.9): the small
long-term QD-FD difference of in-plane cycles holds in sem2dpack too. The reflected-wave window
(-fd_hpdwn_win 3, 6) changes nothing. Open: resolution of rsf_solve's first event, QD event slips,
and the sem2dpack set-up against BP1-FD (Par_bp1.inp).

### Orientation study and sem2dpack reference (2026-12-08)

Thor's question: why QD and FD differ so little on the Cascadia megathrust. BP3 at 100 m with
normal stress coupling, all four cases (30, 60 thrust, 60 normal, 90): QD matches the community
(30 thrust 64.65 / 86.53 yr against HBI 64.68 / 86.58; 60 thrust 63.2, 87.1, 90.8, 97.5; 60
normal 95.03; 90 89.94). FD changes the sequences in all four (30 thrust: 7-event cycle, mean
84.3 against 75.6 yr; 60 thrust periodic 83.5 against a 4-cycle of mean 84.7; 60 normal 3-cycle
mean 90.0 against 95.0; 90 3-cycle mean 91.1 against 89.9), but the mean recurrence changes by
-5 to +12 percent, against +50 percent in BP1 (antiplane, same friction; community and here).
Whether in-plane FD differs that little from QD physically, or our in-plane FD is wrong, needs an
independent reference: sem2dpack (benchmarks/sem2dpack_bp3, HANDOFF_sem2dpack.md) for BP3-FD at
90 degrees, and run_orient2d.sh for a systematic set (strike-slip antiplane against thrusts of
different dip in cross section; map-view strike-slip at 30, 45, 60 degrees to the compression).
The sandbox stops long background jobs between sessions (the sem2dpack run was stopped twice, at
163 yr); long runs go to walter.

### BP3: normal stress coupled after all; summary against Erickson et al. (2023) (2026-12-08)

Correction: BP3 includes the slip-induced normal stress change (SEAS_BP3.pdf eq. 15; Erickson et al.
2023: the dipping fault "induces changes in normal stress"; seas_bp_tests/bp3/README_bp3.md had
recorded this in August). The constant-normal-stress default of run_bp3.sh of earlier on 2026-12-08
was wrong and is reverted; Thor's runs with it (30 and 60 degrees thrust, 60 normal, 100 m) are a
variant, not BP3. In that variant thrust and normal are exact mirror images (as linear elasticity
requires without the normal stress change), which BP3 is not (the paper: the free surface breaks
the symmetry). The coupled runs from before match the paper: 60 degrees thrust QD four-event cycle
63.2, 87.1, 90.8, 97.5 yr (100 m) and 63.3, 87.1, 91.1, 97.6 yr (50 m), against about 60, 87, 90,
95 yr in the paper and 63.3, 87.1, 91.1, 97.5 yr at 25 m in seas_bp_tests/bp3. The same coupled
runs with dynamic phases: one characteristic event every 83.5 yr (100 m) and 83.0 yr (50 m).
run_bp3.sh now writes centres at full precision (seas_bp_tests/bp3 found 1/dz normal-traction
artefacts at %.6e) and the all-cell series; bp3_summary.py lists events, times between them,
moments per unit length and peak slip rates of QD and FD with the paper's values (merging
sub-events within 1 yr). Smoke test at 500 m, 400 yr: log10 M0' about 15.2 for full events, as the
paper's about 15. Thor recalls BP3-FD results from another paper found in an earlier session; not
found in the session transcripts, the past-chat search or the repository (open).

### Thomas et al. (2014) set-up; why QD and FD are close on the Cascadia megathrust (2026-12-08)

fully_dynamic/benchmarks/run_thomas2014.sh and plot_thomas2014.py: the standard rate-and-state case
of Thomas et al. (2014) (240 km antiplane fault, whole space, VW a - b = -0.005 between VS ends and
a 15 km VS middle patch, L 8 mm, sigma 50 MPa, 50 mm/yr), QD and FD, with their Figures 2 to 4 as
analogues and a table of event slip, prestress, stress drop and peak slip rate. Differences from
their set-up are listed in the script (finite fault with back-slip loading instead of periodic;
VS ends of 40 km as their Table 1; middle a - b 0.004 as their Figures 2 and 5; initial slip rate
Vpl). Their numbers: FD stress drop 1.26 against 0.99 MPa, rupture speed 3.56 against 0.98 km/s,
peak slip rate about ten times higher in FD. Running at 100 m in the sandbox (slow; walter at 50 m).
The Cascadia sections differ in the parameters that set the QD-FD contrast: PD13's velocity
weakening megathrust has L = 0.05 m (6 times Thomas's), b - a = 0.0035 (0.005), sigma 50 MPa,
L_b = mu L/(b sigma) = 2 km (320 m), and its events are large (slip about 12 m over 50 km or more).
With rate and state the dynamic friction at slip rate V is lower by (b - a) sigma ln(V_FD/V_QD),
so the extra stress drop of FD is of that order: Thomas et al. (b - a) sigma = 0.25 MPa per e-fold
with V_FD/V_QD about 10, i.e. about 0.6 MPa on a stress drop of about 1 MPa; PD13 0.175 MPa per
e-fold, FD peak slip rates of 1.3 to 2.1 m/s, on stress drops of several MPa. A few percent is
what that estimate gives; to be checked against the QD peak slip rates of the Cascadia runs.

### Cascadia runs at 500 m; comparison figures; BP3 with constant normal stress (2026-12-08)

Thor's run_cascadia_cycles.sh 500 16 1500 (PD13, PD06, PD07; nosigma and sigma): in all six, FD
events come earlier and are slightly smaller: onsets -2.0 to -2.2 % of the QD recurrence at the
second event and -3.6 to -3.7 % at the third without normal coupling, -0.6 to -1.6 % and -1.2 to
-2.7 % with it; event slip -0.6 to -1.7 % (later events), -2.6 to -3.9 % (first event). With
coupling the recurrence is 10 to 15 percent shorter (PD13 595 -> 527 yr). Splays slip only in the
first event, in PD06 and PD07 mostly backwards (-1 to -2.5 m, normal sense on faults loaded as
thrusts; with coupling -0.1 to -1.6 m), QD and FD alike; not at all later. PD13 at 250 m production
("q m c", 700 yr): as before (FD -3.03 yr, -0.58 percent; slips -0.9, -0.3 percent); its timings
and those of a profile run overlapped the suite on walter and are not comparable.
plot_cascadia_compare.py: per run, FD minus QD onsets (years, percent of the QD recurrence), event
slip of each fault (QD filled, FD open), mean cumulative slip of each fault against time, and the
shear stress change and slip on the megathrust in the last common event (for the overshoot
question: a lower final stress in FD where it slipped at least as much would be overshoot); with
--geometry one figure of all sections' faults (velocity weakening thick). run_cascadia_cycles.sh
calls it for every run and for the geometry.
BP3: the problem description holds the effective normal stress constant; run_bp3.sh had
-calc_sigma_dot 1, so the BP3 runs so far (60 degrees thrust at 500, 100 and 50 m) are a variable
normal stress variant, not BP3. The script now runs BP3 as specified; extra "-calc_sigma_dot 1" and
a tag give the variant.
Revised layout (2026-12-08, Thor's request): compare.png per run with the section's faults on top,
event magnitude against time (QD filled, FD open; 2-D moment per unit length M0' = mu sum(slip ds)
over all faults, Mw for an assumed along-strike length, --strike_km, default 1000 km, so Mw is
relative), and the mean cumulative slip of each fault against time (QD solid, FD dashed); the
events with M0', Mw and the slip per fault in compare.txt.
Thomas et al. (2014, JGR 119, 1986-2004; 2-D antiplane, standard rate and state, no enhanced
weakening): FD events have fractionally larger slip and stress drop than QD (mean stress drop 1.26
against 0.99 MPa) and nucleate at slightly lower prestress. The Cascadia sections here give FD
events that start earlier (consistent) but are 1 to 4 percent smaller (not consistent). BP1 (2-D
antiplane, here and with the SEAS groups) has fewer, larger FD events, in line with Thomas et al.,
so the difference may come from the subduction setting (free surface, deep velocity-strengthening
creep, splays, in-plane) rather than from the FD code; not checked. A Thomas-style check: the mean
shear stress over the velocity-weakening megathrust against time, QD and FD (prestress before and
stress drop in each event).

### Cascadia cycles with figures (2026-12-07)

fully_dynamic/subduction2d/run_cascadia_cycles.sh replaces run_cascadia_suite.sh: for each Cascadia
section (PD13, PD06, PD07 by default) and variant, run_2d_cascadia.sh "q m c" with the all-cell
series (-rsf_series_file rsf_series.bin -rsf_series_dt_yr 1), then plot_cascadia_cycles.py, and a
collected table cascadia_cycles_<h>m.txt. The test_twod/cascadia <name>_nosigma and <name>_sigma
directories hold identical input files (diff -r: only a figure differs), so the variants are taken
to mean the run option: nosigma, normal stress fixed; sigma, -calc_sigma_dot 1. plot_cascadia_cycles.py
draws, for QD and FD side by side, the log10 slip rate on the megathrust against time and depth,
cumulative slip profiles every 50 yr and after each event, and the mean slip of each fault group
in each event (events from rsf_events.dat, merged within a day as in compare_runs_2d.py, slips from
the series records before onset and after arrest; the dynamic phases write no series records).
Test: idealized two-splay section at 1 km, 600 yr, -calc_sigma_dot 1: QD events at 156.328 and
503.019 yr, FD at 156.328 and 499.118 yr; megathrust event slip 16.29 / 2.76 m (QD) against 15.89 /
9.17 m (FD): the second event is three times larger with inertia (compare_runs_2d.py: event slip
2.03 against 6.74 m), rupturing to the top where the QD event stops near 8 km depth.

### BP3 driver and a Cascadia suite driver (2026-12-07)

fully_dynamic/benchmarks/run_bp3.sh: SEAS BP3 (dipping fault in a half plane, QD and FD), see
benchmarks/README.md; smoke test at 500 m only. fully_dynamic/subduction2d/run_cascadia_suite.sh:
run_2d_cascadia.sh "q m c" on several of the Cascadia sections in test_twod/cascadia (PD13 with 4
splays, PD06 and PD07 with 10 each; _nosigma by default) and a table of the QD against FD event
comparisons. run_2d_cascadia.sh's summary now also keeps the "tables over N ranks" and FD_PROFILE
lines.

### Prefix moments in one pass (2026-12-07)

Thor's run with fd_mpi_phase.patch (PD13 at 250 m, 16 MPI ranks): phase 1 1528 s (from 1628), gather
and waiting 134.5 s (from 193 to 212), own-row history 1243 / 1274 / 1298 s; history parts on rank
0: dense products 934 s, prefix moments 351 s, rest 135 s. Every rank computes the prefix moments
of all sources, so under MPI they are repeated 16 times. fd_ctab_prefix summed source by source
along the lags, three passes, one ring slice per lag: now one pass with the lags outermost and the
sources contiguous (blocks of 256 sources over OpenMP threads); each source's sums keep the order of
the lags, so the values are bit-identical (benchmark checksums equal). One core, 900 sources x
1500 lags: 0.0417 -> 0.0033 s per call.

Thor's run with fd_prefix.patch (PD13 at 250 m, 16 MPI ranks): phase 1 1032 s (1528 before, 1628
before the gather and row changes; 1209 s on 16 OpenMP threads without the one-pass prefix), same
phase line (8087 steps, 1.332 m/s, 11.3982 m). History 924 s on rank 0: dense products 758 s,
prefix moments 92 s (351), rest 73.5 s (135); own-row history 818 / 837 / 864 s; table build 561
to 581 s per rank. MPI is now the faster layout for 2-D sections; the dense products, about three
quarters of a phase, are what remains.

### MPI phase: one gather, rows without lags skipped, history parts profiled (2026-12-06)

Thor's run with the rows dealt out in turn (PD13 at 250 m, 16 ranks): table build 565 to 587 s per
rank (the set-up now as fast as 16 OpenMP threads, 587 s), lag data 203 to 207 MB per rank (3.3 GB
in all against 2.5 GB in one process: every rank keeps the per-entry data of all entries); phase 1
1629 s against 1209 s with OpenMP, history 1518 s on rank 0 of which 212 s gather and waiting,
own-row history 1272 / 1300 / 1344 s (min, mean, max), solve 92 s; phase line as before. The
history work in all, 16 x 1300 rank-seconds, is about that of OpenMP, 16 x 1097 thread-seconds.
Changes: fd_sys_history gathers shear and normal rows in one collective (interleaved in
s->gbuf) instead of two; fd_ctab_rows marks the rows of a compressed table that hold any lags,
and fd_ctab_hist skips the others (under MPI the other ranks' rows, which it scanned entry by entry
before); -fd_profile now also prints the history's parts: dense products (fd_prof[7]), their
prefix moments (fd_prof[6], computed by every rank for all sources) and the rest (other pairs and
the gather). 2-D MPI identity on 1, 2, 4 ranks unchanged.

### MPI: receiver rows dealt out in turn; per-rank profile (2026-12-06)

Thor prefers MPI to OpenMP. On PD13 at 250 m the set-up took 1472 s on 16 MPI ranks against 587 s
on 16 OpenMP threads. New diagnostics: rsf_fd_setup prints each rank's own table build time (only
inside fd_pair_build, without waiting) and lag data, min to max; -fd_profile prints, under MPI, the
own-row history time over the ranks (min, mean, max) and rank 0's gather and waiting time
(fd_prof[4], timed around the gather in fd_sys_history). Two-splay section at 1 km on 4 ranks
(sandbox, one core shared): contiguous row ranges (rank r: global rows N r / size .. N (r+1) / size)
gave own build times of 64 to 212 s and lag data 16.4 to 22.5 MB per rank: the deep rows, whose
reflected series are the costliest, sat on the last ranks. Now row g (global numbering, segment by
segment) belongs to rank g mod size: fd_tables_set_rows(off, rank, nrank) and FD_MINE in
fd_tables.c, hp_reflected takes a list of rows, the builder's blocks hold up to hb of this rank's
rows; rsf_fd.c gathers packed rows (fd_rows_pack / fd_rows_unpack / fd_rows_gather) for the
marcher's hook and for the static values (fd_pair_share). Same section, 4 ranks: own build 269.5 to
270.0 s, lag data 18.6 to 18.8 MB per rank; table hash 5cbe69d02a7ac08e and static gates identical
to the contiguous split (the tables do not depend on the split). On one shared core the times only
show the balance, not the speed; the real test is PD13 on 16 ranks on walter.

Thor's MPI run of PD13 at 250 m with the contiguous split (16 ranks, before this patch): set-up
about 1480 s (whole run 3068 s minus the 1585 s phase), lag data 213.7 MB on rank 0 against 159 MB
on average (2548 MB / 16), phase 1 1585 s (8087 steps, 1.332 m/s, 11.3982 m) against 1209 s on 16
OpenMP threads (8083 steps, 1.333 m/s; the differences are rounding). To be repeated with the rows
dealt out in turn.
Compression tolerance, two-splay section at 1 km (one core): -fd_ctol 1e-7 / 1e-6: lag data 60.8 /
59.2 MB, history 75.7 / 77.2 s, phase 103.6 / 108.4 s, peak slip rate 1.728 / 1.725 m/s, mean slip
11.6913 m both. A tenfold looser tolerance removes 3 percent of the lag data and no history time:
the explicit lags that remain are where the response is not quadratic (the fronts), not marginal
fits. Not pursued; 1e-7 stays.

### History products in row blocks (2026-12-06; removed again the same day)

Thor's PD13 run at 250 m with single-precision lag values (16 OpenMP threads, phase 1): lag data
4115 -> 2548 MB, but history 1155 -> 1120 s and the phase 1263 -> 1237 s; same phase line (8083
steps, 1.333 m/s, 11.3982 m). So the history product was not limited by the size of the tables.
The likely cause: fd_ctab_hist summed row by row, and every receiver row read the whole history of
its source segment (ns sources x L lags, one ring slice per lag), some 6.5 GB per step at 250 m.
fd_ctab_hist now takes the rows in blocks (8 to 64 rows, at least four blocks per thread) with the
source elements outermost inside a block, so each source's history column is read once per block;
each row still sums its terms in the original order (ctab_entry adds into the row's running sum),
so the result is bit-identical (benchmark checksums equal; two-splay section phase slip file
identical to the row-by-row run). One core, explicit lags per entry 200 / 400 / 800 / 1500: row
by row 0.079 / 0.218 / 0.448 / 0.480 s, blocks 0.107 / 0.191 / 0.322 / 0.315 s (the 1500 case
with 160 x 900 entries, the others 200 x 700). With short windows the blocks lose (per-entry data
and W chunks are no longer read in order), so by default the blocks are used from 300 explicit
lags per entry on (c->nw >= 300 ne); -fd_hist_blocks 0 / 1 forces rows / blocks. Tiles of rows x
sources (16 to 256 sources) were slower than both on long windows (the tile's history no longer
fits the cache) and dropped. PD13 at 250 m has roughly 300 explicit lags per entry (an estimate
from the lag data), i.e. near the switch, and the single-core numbers here need not carry over to
16 threads sharing the cache: to be measured with -fd_hist_blocks 0 and 1.
Thor's runs on walter, PD13 at 250 m, 16 threads (started together, sharing the machine): phase 1
1209 s row by row (-fd_hist_blocks 0; history 1097 s) against 1403 s in blocks (history 1292 s),
phase lines identical. So the blocks are slower where it matters; the block code and the option
were removed, fd_ctab_hist is the row loop again (ctab_entry kept as the per-entry routine).

### Options instead of environment variables, 2-D and driver (2026-12-06)

Thor's request: no settings through environment variables in rsf_solve. src/includes/fd_opts.h,
src/rsf_solve/fd_opts.c: struct fd_opts fd_opt, statically initialised with the defaults, read by
the library (fd_tables.c, fd_hpcdh.c, fd_hpdwn.c, fd_march.c) instead of getenv; rsf_fd.c's
fd_read_opts sets it from the -fd_* options (and the driver's own checks, now fields of fd_vars:
-fd_debug, -fd_debug_reentry, -fd_force_msurf, -fd_no_poly, -fd_mpi_allrows, -fd_surf_trim);
rsf_engine's domain diagnosis is -rsf_debug_domain. The test drivers call fd_opts_args, which takes
the same options from their command lines; run_tests.sh, test_fd_halfplane.sh and
test_fd_mpi2d.sh pass options (the two scripts take further rsf_solve options as an argument).
The compression tolerance moved into fd_opt (fd_tables_set_compress sets fd_opt.ctol; -fd_ctol
0 replaces FD_CT_OFF). Removed: FD_COARSE_OFF (redundant with -fd_coarse 0), FD_HPDWN_ZGEMM (the
BLAS path of the DWN product), FD_HPDWN_LFULL, FD_HPDWN_HFRAC; FD_HPDWN_VERBOSE is -fd_verbose 1;
the relic fd->conv != 1 test of the removed partitioned-only mode. FD_SURF_BAND became
-fd_surf_trim (fd_vars already had surf_band for -fd_surface_band). The mapping is in
rsf_solve_fd.md; usage in rsf_init.c (rsf_solve -h).
Still environment variables: the 3-D library's (FD3D_*, FD_STRIPS_*, FD_SURF_*, FD_MSURF_*,
FD_DEBUG_ITERS in fd3d.c, 27 reads) and the test drivers' own case switches (FD_CONV_B, FD_NL,
FD_NOCOUP, FD_FSRUP_* in fd_dynamic.c; FD3D_NL, FD3D_LAYER_FFT, FD3D_GENERIC, FD3D_TPV14_STATIONS
and others in fd3d_test.c; TFR_MAXIT in test_fd_rsf.c): next.

### Single-precision lag values of the compressed dense tables (2026-12-06)

Thor's runs with the reordering (fd_band_reorder.patch, 16 OpenMP threads, "q o c" 250 m): max band
824 -> 142, phase walls 1702 / 1613 s (16 MPI ranks, before) -> 1410 / 1210 s; events and slips the
same to the printed digits (17.009 and 539.676 yr, 11.398 and 11.849 m; peaks 1.333 and 2.122 m/s).
FD_PROFILE on phase 1 (1263 s): history 1155 s (91 percent), solve 84 s, static 7 s, push 7 s.
The history products of the compressed dense tables read all explicit lag values (4.1 GB) each step.
The explicit values are now stored in single precision (fd_ctab_real, float unless
-DFD_CTAB_DOUBLE); runs, static values and sums stay double. Stored directly, float rounding of the
pre-arrival values (W_l = -K dt exactly before the first arrival) left residuals of 6e-8 K dt in the
operators K_k = k dt K + sum W_l: couplings between elements the waves have not reached, and the
band of the idealized two-splay section widened from 109 to 257 (solve 20 -> 74 s). So the stored
value is W_l + K dt (the raw increment, zero before the arrival), with K dt kept per entry in
double (fd_ctab.kb) and subtracted when read: band 109 again. ctab_row's explicit-lag loops run over
the window's lag range directly (no test per lag).
Two-splay section at 1 km (280 elements, one core): lag data 103.8 -> 60.8 MB, phase wall 90.4 s
(double) / 91.3 s (float), history 68.9 / 70.5 s: this small case is not limited by memory traffic.
Phase slip file against double storage: 2.1e-8 of 26 m, slip rate 2.0e-12. Micro-benchmark of
fd_ctab_hist (600 x 600 entries, 300 explicit lags each, one core): 0.293 s (double, 864 MB) ->
0.207 s (float, 432 MB). On 16 threads, where memory bandwidth is shared, the gain should be
larger; to be measured on PD13 at 250 m.
Tried and dropped: a transposed copy of the history per step (contiguous along the lags for each
source element): 82 s of history against 70.5 s on the two-splay section.

### PD13 at 250 m with Cagniard-de Hoop tables; band reordering (2026-11-30)

Thor's run on walter (run_2d_cascadia.sh "q s m c" 250 16, 700 yr, -calc_sigma_dot 1; coarsen_2d
9047 -> 904 elements of 246.4 to 259.7 m): set-up of all tables 587 s on 16 OpenMP threads, 1472 s
on 16 MPI ranks (probably the row split: entries of very different window lengths, while OpenMP
balances them dynamically; not checked), lag data 4.1 GB (315 MB per rank), static gates 2.5e-8
(shear) and 2.4e-6 (normal). QD events at 17.009 and 542.706 yr, slip 11.505 and 11.882 m; with
dynamic phases (MPI) 17.009 and 539.676 yr (-3.03 yr, -0.58 percent of the recurrence), slip
11.398 and 11.849 m (-0.9 and -0.3 percent), peak slip rates 1.33 and 2.12 m/s; no floor warnings.
Whole FD run 4801 s, the phases 1702 and 1613 s for about 8000 steps each (0.2 s a step), lasting
7664 and 5813 s against QD event durations of 2694 and 2819 s (the deep afterslip above vback, as
in the idealized section). The earlier 500 m comparison (DWN, before normal coupling) is not like
for like.
The phases reported max band 824 of 904: elements are numbered segment by segment, so an element
of a splay and its megathrust neighbour are hundreds of indices apart and the band of K_k spans
nearly the whole matrix. fd_ops now stores the band in reverse Cuthill-McKee order of the pattern
of K_k when that narrows it by a quarter or more (op->pm, op->ipm; FD_REORDER=0 keeps the original
order); the products (op_mult) and band solves (op_band_solve) permute in and out, the Newton and
slip-weakening band assemblies index the reordered rows, Ks, Kn, Cs, Cn and all state vectors keep
the original order. Idealized section with two splays at 1 km (280 elements, run_2d_cascadia.sh
"o" 1000 1, one core): max band 204 -> 109, phase wall 146.9 -> 107.0 s, phase slip file
bit-identical (same LU pivots in this case; in general the order changes the rounding only).
Harris and Day (two segments) against the prototype unchanged (slip 5.3e-11, slip rate 3.8e-10).
For PD13 at 250 m the gain depends on how far reverse Cuthill-McKee narrows the band of the
operators of long steps (k up to 64 substeps couple elements within about c_P k dt, some 14 km
there); to be measured.

### Cagniard-de Hoop as the default reflected tables; row blocks (2026-11-22)

Thor's decision. fd_tables.c builds the reflected half-plane tables with fd_hpcdh.c unless
FD_HP_METHOD=dwn (the DWN tables, the earlier default, kept as the reference and in the tests).
run_tests.sh: the half-plane ruptures, the static gate and the 2-D MPI identity run with the
default (now Cagniard-de Hoop) and with FD_HP_METHOD=dwn, each against its own references (they
differ by up to 15 mm at the bottom of the thrust reaching the surface, where DWN smooths the
fronts). run_2d_cascadia.sh: comments and examples for PD13 at 500 and 250 m with
-calc_sigma_dot 1; the environment logged is FD_HP* (FD_HP_METHOD, FD_HPCDH_*, FD_HPDWN_*).
Memory: fd_pair_build_poly allocated the reflected series of all of a rank's receiver rows at
once, rows x sources x window x 16 bytes: an idealized section of 518 elements at 500 m (412 x
412 megathrust entries, window about 1900 lags) needed 5 GB and was killed on the 4 GB sandbox;
PD13 at 250 m on one process would need tens of GB. The rows are now taken in blocks sized so that
a block's two series take at most a quarter of the physical memory (FD_HP_MEM bytes to override),
the series of a block computed, added into its entries and compressed, then the next block. Each
entry's series depends on neither the rank nor the block (both table builders discretise from all
receivers of the pair), so the tables are bit-identical: the table hash of the half-plane test
fault was the same with all rows at once and with blocks of one row (FD_HP_MEM=2e5), for both
methods (first implementation lost in a sandbox reset and redone; hashes after the redo: a459b497f9f3704b for Cagniard-de Hoop, d809bd155a54fe1f for DWN, both unchanged by one-row blocks).
Idealized section at 500 m (megathrust to 60 km and one splay, 518 elements; make_2d_subduction.py
--h 500 --splay 90000,0,35; -calc_sigma_dot 1), all tables on one core with 1 GB blocks: 1527 s
(pair 0 -> 0, 412 x 412, window 939 lags, about 19 min of it), lag data 727 MB, static gates 7.5e-8
(shear) and 6.5e-7 (normal), the process below 1.5 GB. At 250 m about eight times the entries times
lags: roughly 3.4 single-core hours (minutes on 32 to 64 threads if the entries share well) and
about 6 GB of lag data (estimates, to be measured on PD13).
MPI tier with the new default: 9 PASS (the 2-D faults on 1, 2 and 4 ranks with the default and
with FD_HP_METHOD=dwn, the 3-D cases).
Idealized section with two splays at 1 km (make_2d_subduction.py --h 1000 --splay 60000,0,30
--splay 90000,0,35, 280 elements; run_2d_cascadia.sh "q o c" 1000 1, 400 yr, -calc_sigma_dot 1, one
core): tables, QD and the dynamic phase 441 s in all (the phase 151 s); static gates 1.1e-8 (shear)
and 1.8e-7 (normal); one event in 400 yr, at 156.328 yr in both, slip 11.69 m with inertia against
11.99 m QD (-2.5 percent). The phase lasted 19514 s (4071 steps) against a QD event duration of
3877 s: at its end the fastest elements were 198 to 202, the deep end of the megathrust, at up to
9.8e-5 m/s, i.e. the hand-back waits for the deep afterslip to fall below vback = 1e-4 m/s; costly
only in steps (the phase is 151 s of wall time here). The set-up line said "reflected waves by DWN"
whatever the method; it now names the method used.

### Audit (6): TPV14/15 rerun, one header line under MPI, memory checks (2026-11-21)

Thor's rerun of TPV14 and TPV15 at 500 m on 16 ranks after audits (1) to (5): station rupture
times, slips and outcomes equal the H13 row for 500 m to the printed digits (TPV14 main 5.63 s
4.31 m, branch 5.85 s 1.66 m; TPV15 main 4.84 s -6.53 m; outcomes 100 (100) / 100 and 57 (0) /
100 percent). This also confirms the station spec 0:-2000:0 against the SCEC TPV15 file.
fd3d_test printed its informational stderr lines on every rank (stdout is discarded on ranks > 0,
stderr is not): they are now under interact's HEADNODE (macros.h), with a file-scope stand-in
for medium holding the rank (the driver has no struct med). Under mpirun -np 3 the TPV14 header
appears once. Error messages still print on every rank.
Thor's rerun at 250 m (16 ranks; before the HEADNODE change, so the header still repeats): equal
to the H13 row for 250 m to the printed digits (TPV14 main 4.94 s 4.47 m, branch 5.12 s 1.63 m;
TPV15 main 4.19 s -6.40 m; outcomes 100 (100) / 100 and 59 (3) / 100 percent), against SCEC 4.72
s 4.69 m, 4.99 s 0.62 m, 3.98 s -5.84 m. Peak slip rates 5.07 (SCEC 5.76), 5.65 (4.89) and
7.57 (9.96) m/s. Memory: cross-table lag data 65.7 GB, dense windows 157.2 GB in all (about 4 GB
of lag data per rank on 16 ranks).
Memory checks (valgrind memcheck; the default build's -march=native emits AVX-512 instructions
valgrind cannot decode, so the drivers were rebuilt with -O1 -g for this): no invalid reads or
writes and no use of uninitialised values in fd_dynamic tpv205, hd, fsrup (2-D, half plane with
both table paths' code) and fd3d_test tpv101, tpv3, mirror, multi, surf. The leaks were all in
the drivers (tables and systems not freed at the end): fd_dynamic tpv205 and hd now free
everything and are leak-free; fd3d_test's run_tpv101 now frees the friction arrays it sets
(a, b, Lc, theta: the caller's, fd3d_free leaves them) and is leak-free; run_multi still leaves
its marchers and the multi-plane system (the library's destructors exist; the driver does not call
them; harmless in a test driver). fd_dynamic tpv205 also had
'fail' uninitialised on the path without a reference file (it returned 0 there; now set first).
rsf_solve itself under valgrind (a separate -O1 -g build; the cycle-test fault in a full plane to
1.2 yr: QD, the 2-D tables, static gate and the first dynamic phase, 2020 steps, 345 s under
valgrind): no invalid reads or writes and no use of uninitialised values. Leaks: 16 kB, nearly all
in PetscInitialize and Open MPI (not ours); the per-cell initial-condition arrays of rsf_solve_run
(ic_tau, ic_vel, read with -rsf_ic_file) were never freed, now after the state is set (cycle test
unchanged). 3-D under rsf_solve was not run under valgrind (fd3d_test covers the library).
Two 3-D speed ideas measured and dropped: FFTW instead of the built-in radix-2 FFT (fd3d_test
tpv101 500 m: 2.42 against 2.47 s, so the r2c packing, at most a quarter of the FFT time, is not
worth it here either), and a looser local Newton tolerance in local_rs_E (1e-11 to 1e-7 instead
of 1e-13 cuts the Newton iterations from 6.5 to 1.8 per local solve but the Jacobi sweeps grow
from 34 to 450 per step, since the outer iteration then stalls on the local noise).

### Audit (5): 3-D marching; dip slip in the shared corners (2026-11-21)

Profile after audit (4), fd3d_test tpv101 at 1 km for 12 s (callgrind, instructions): marching 76
percent: the Jacobi solve step_solve_g 45 (local_rs 23, inside it exp, log and asinh), the 2-D
FFTs 25 (field_hat 13, the inverse in known_k 12), the stencil product apply_k1 18; tables 23.
- The state factor E = exp((f0 + b ln(V0 theta/Lc))/a) depends on the state, which is fixed for a
  pass of the Jacobi sweeps: computed once per cell and pass (Ep) instead of in every local solve
  of every sweep (local_rs_E; local_rs keeps the theta interface for the other callers).
- apply_k1 for the active cells only (apply_k1_mask): the later sweeps recompute only cells whose
  stencil changed, so the product is needed there only; the active set is now formed before the
  product. step_end recomputes the full product, so the tractions are unchanged.
- Partial 2-D FFTs (fd3d_fft2_part): the forward transform of a field skips the zero rows beyond
  nx, the inverse in known_k transforms only the columns read; the operations done are those of the
  full transform, so the values are bit-identical.
tpv101 at 500 m, 12 s, one core: 3.8 s before (audit 4 tables) -> 2.05 s with Ep and the masked
product -> 2.1 s with the partial FFTs as well (no gain measurable at this grid; kept since it is
bit-identical and the saving grows with the padding); rupture-time file identical throughout.
Dip slip in tab_slice: the 32 traction is the corner sum of L_31/1 with the in-plane coordinates
swapped; against tab_kernel per offset 1.5e-16 of the largest value (strike slip: identical).

### Audit (4): 3-D profile, shared corners in the 3-D tables (2026-11-21)

Full profile with valgrind's callgrind (it sees libm and LAPACK, gprof did not) of fd3d_test
tpv101 at 1 km for 6 s, instructions: table set-up 61 percent (fd3d_tab_create: the element ramp
fd3d_square_ramp, four quadrant kernels L_31/1 per offset and lag, their atan calls 18 percent of
all), marching 38 percent (the friction solve step_solve_g 26, of it local_rs 13; the 2-D FFTs 15;
apply_k1 10; exp, log and asinh 10 together).
Shared corners: neighbouring element offsets share corners, so tab_slice evaluates L_31/1 once per
corner of the (2 nx) x (2 nz) corner lattice per lag and combines them (four times fewer kernel
evaluations) for strike slip (comp 1); dip slip (comp 2, fd3d_rect_ramp_tensor) still per offset.
The corner coordinate is computed as (p - (nx - 1)) dx - a instead of x1 +- a (at most the last
bit). TPV101 at 500 m, 12 s, one core: 4.12 -> 2.55 s, rupture-time file identical to the printed
digits (largest difference 0.0); unit and rupture tiers 54 PASS.
Dense couplings of several planes (fd3d_multi_create): cross_resp_all evaluates all source cells
for one receiver and time at once over the source plane's corner lattice, in the plane's frame
x = B - (iq + 1/2) dx u0 + (jq + 1/2) dx u1 (B, u0, u1 from the receiver, the plane origin and
axes; for the free-surface image with M = diag(1, 1, -1)); a lattice when u0 = (+-1, 0, 0) and
u1 = (0, +-1, 0), which holds for the plane itself and the image of a vertical plane. Cells with a
corner coordinate within 1e-9 a of zero (receiver on the extension of a cell edge, where
fd3d_rect_ramp_tensor averages two shifted evaluations) and images that are not a lattice go
through cross_resp1 as before. FD3D_CORNERS=0 keeps the cell-by-cell path (the reference).
Against it (one core; FD3D_DUMP files, largest difference relative to each quantity's maximum):
| case | cells | corners | dumps |
| fd3d_test multi 30 90 2 1 (bend 30 degrees) | 3.6 s | 1.2 s | V 2.7e-9, slip 3.0e-10, tau 3.3e-10 |
| fd3d_test multi 35 -30 2 2 (dip slip, dipping) | 2.6 s | 1.2 s | V 8.1e-12, slip 2.8e-12 |
| fd3d_test msurf 1 2 | 10.2 s | 9.6 s | V 1.2e-11 |
| fd3d_test tpv14 1000 14 2 (images) | 33 s | 12 s | V 0, slip 0, tau 1.8e-16, tn1 1.1e-14 |
(the normal tractions of multi 35 -30 are about 1e-9 Pa, zero by symmetry up to rounding, so
their relative differences mean nothing). Differences come from the corner coordinates (no
cleaning of x1 and x2 to zero at cell centres) and summation order.

### Audit (3): efficiency of the dynamic phases (2026-11-21)

2-D, BP1-FD at 50 m, first phase (800 elements, window 2144 lags, image 4291 lags, second order,
FD_PROFILE=1, one core, quiet machine): 34.4 s wall = history 14.2 s, solve 13.7 s, push 2.9 s,
static 2.7 s. The solve: 11352 coupled solves (two per step, predictor and corrector), 36072
band factorisations (3.2 Newton iterations per solve) of N = 800, half band 32, about 0.37 ms
each with the reference LAPACK of the sandbox (OpenBLAS's will be faster).
- fd_band_solve copied the band (97 x 800 doubles) before every dgbsv although both callers
  rebuild it before every solve: fd_band_solve_inplace factorises in place. Solve 14.0 -> 13.5 s,
  results identical (same factorisation of the same matrix).
- History convolution, -fd_conv and -fd_conv_block (same phase; the runs marked * shared the
  core with other jobs, so their times are high):
  | setting | history | phase wall | peak slip rate |
  | hybrid (default), automatic block 64 | 14.2 s | 34.4 s | 15.680 m/s |
  | hybrid, block 32 * | 43.2 s | 71.3 s | 15.680 |
  | hybrid, block 128 * | 23.1 s | 59.1 s | 15.680 |
  | direct sum (-fd_conv 0) | 77.3 s | 99.8 s | 15.680 |
  | partitioned only (-fd_conv 1) * | 331.8 s | 377.7 s | 15.527 |
  The automatic choice is the fastest of these. -fd_conv 1 is not only slow here (long steps go
  through the partitioned path) but also gives a different peak slip rate (15.527 against 15.680
  m/s, mean slip the same); it should be exact. On the cycle test fault (100 m, 2 yr, one phase):
  peak 2.475 against 2.473 m/s (first order) and 2.826 against 2.828 (second order), phase
  1370.6 against 1370.7 s and 1377.9 against 1377.2 s, wall 35 to 38 s against 8.7 s. So the
  partitioned-only path differs by 0.1 to 1 percent, most likely in how it handles steps of several
  substeps (the hybrid sends those to the direct sum). Removed on Thor's decision (2026-11-21):
  fd_sys_set_conv(s, B, kmax) now sets up the hybrid only (fd_sys_set_partitioned is gone, the
  table and ring release of mode 1 too), -fd_conv accepts 0 and 2 (1 is an error with a message).
  fd_dynamic's FD_CONV_B tests now run the hybrid: TPV205-2D and Harris and Day against the
  prototype unchanged (slip 5.3e-11, slip rate 3.6e-10 of the largest value); cycle test
  unchanged.
Workspace: fd_rsf_solve allocated eight vectors and the band ((3 bw + 1) N doubles, 620 kB for
BP1 at 50 m, above glibc's mmap threshold, so a fresh mmap with page faults per solve) for each of
the 11352 solves of the phase; now one workspace in struct fd_sys, grown on demand. The timing
difference was within the machine's noise during the measurement (solve 13.5 to 15.5 s between
runs of the same binary); the change removes the allocations either way. The other per-step
allocations (three vectors of N in fd_step_rsf) are below the threshold and were left.
Tolerances and step control, BP1-FD at 50 m, first phase (peak slip rate, steps, wall):
| setting | window | peak | steps | wall |
| defaults (-fd_tol 1e-2, -fd_xi 0.25) | 2144 lags | 15.680 m/s | 5676 | 37.5 s |
| -fd_tol 3e-2 | 1744 | 15.486 | 5666 | 34.5 s |
| -fd_tol 3e-3 | 3236 | 15.685 | 5700 | 45.0 s |
| -fd_xi 0.5 | 2144 | 15.610 | 5515 | 35.0 s |
| -fd_xi 0.125 | 2144 | 15.648 | 5995 | 43.1 s |
(mean slip 1.5649 to 1.5651 m in all). The window tolerance is converged at its default (three times
tighter: +0.03 percent, 20 percent slower; three times looser: -1.2 percent for 8 percent less
time); the step factor moves the peak by 0.2 to 0.5 percent either way (the step control's own
uncertainty), 0.25 costs 7 percent more than 0.5. Defaults kept.

3-D, fd3d_test tpv101 500 m, 12 s: the rate-and-state strength recomputed exp((f0 + b ln(V0
theta/Lc))/a) in every Newton iteration of local_rs although the state is fixed there; now once per
local solve (rs_E). 7.9 -> 7.3 s, rupture-time file bit-identical. gprof sampled only 2.9 of
29 s of the profiled run (the rest in libm and LAPACK, which it does not see), so the 3-D profile
needs a sampling profiler on the workstation.

### Audit (2): Harris and Day resolved, BP1 re-run, comments (2026-11-20)

Harris and Day case D: the prototype's 0.51 s trigger delay at 100 m was a resolution effect, not
an error. fd_dynamic hd now prints fault 1's end, the trigger time and position on fault 2 and its
ruptured length (as run_hd.py). W = +500 m, C (equal to the prototype at 50 m):
| dx | fault 1 end | trigger | delay | position | fault 2 ruptured |
| 100 m | 5.283 s | 5.788 s | 0.505 s | 15.45 km | 19.00 km |
| 50 m | 5.261 s | 7.051 s | 1.790 s | 14.88 km | 18.65 km |
| 25 m | 5.258 s | 7.044 s | 1.786 s | 14.81 km | 18.40 km |
W = +1000 m: no trigger at 100 and 50 m. Harris and Day: 5.6 s, 1.5 s later at about 14.6 km.
The converged delay and position are within 0.3 s and 0.2 km of theirs; fault 1 ends 0.34 s
earlier (our nucleation, forced over 2.5 km at 0.5 c_s, differs from theirs; not checked further).
At 100 m the cohesive zone (about 400 m at the start, shrinking with propagation) has a few
elements and fault 2 is triggered early by the stopping phase; the old 100 m agreement with their
5.6 s held only with the history-indexing error. test_hd.py now runs at 50 m (about 3 minutes)
with these values.
SEAS BP1 at 50 m with rsf_solve (benchmarks/run_bp1_fd.sh, one core, wall for the three phases):
QD events 196.360, 271.962, 349.767, 428.049, 506.380 yr (group 4: 196.36, 271.97, 349.78,
428.07, 506.40). FD with -fd_nl 1 (the default): phases at 196.360, 302.551, 421.425 yr, peak slip
rates 15.68, 13.02, 14.25 m/s, mean slip 1.565, 1.316, 1.464 m, phases 98.7, 77.6, 89.4 s; with
-fd_nl 0: 196.360, 301.692, 420.481 yr, 12.54, 10.82, 11.64 m/s, 64.5, 54.5, 58.5 s. Both equal
the values recorded on 2026-10-25 (table above), so nothing has drifted. Group 5: 302.21, 420.93
yr; the first-order extrapolation to zero element size gave about 302.47 and 421.24 yr and 15.8,
13.3, 14.3 m/s: NL at 50 m is within 0.1 to 0.2 yr and 1 to 2 percent of it for 1.5 times the cost
of first order, which is 0.8 yr and 20 percent off. NL stays the default.
Comments added to every routine of fd_band.c, fd_kernels.c, fd_segments.c, fd_tables.c,
fd_hpdwn.c, fd_hpcdh.c, fd_march.c and rsf_fd.c that had none (the census of audit (1)); the header
comment of fd_rsf_solve now describes the signed solve. fd_step_rsf declared its timers mid
routine (moved to the top).
fd3d.c: comments for 70 of its 80 uncommented routines (the rest are grouped under one comment,
e.g. g1 .. g4, or described where declared); fd_fft.c commented. Census now 33 of 346 routines
without a comment of their own, most of them in groups or the generated fd_series_coeffs.c.
Accuracy fix found in the review: the 3-D aging-law update theta_adv used
Lc/v + (theta - Lc/v) exp(-v dt/Lc) with v floored at 1e-30, the form that lost the state of
locked elements in 2-D (2026-11-16): for a nearly locked cell Lc/v is about 1e28 times theta and
the difference cancels. Now theta exp(-x) + dt (1 - exp(-x))/x (series below x = 1e-8), equal
to rounding otherwise; TPV101 against the prototype unchanged (1e-8 test).
TPV14/15 against the SCEC stations was not re-run: at 500 m it takes about 8 minutes on 16 ranks
(an hour or more on the sandbox's one core) and the 1 km results are recorded (H13); for the
workstation: fd3d_test tpv14 500 14 12 -fd3d_tpv14_stations 0:2000:0,1:2000:0 and
benchmarks/tpv14_stcmp.py with the SCEC files.

### M11: anchors after the last arrival; one element size for straight splays (2026-11-20)

fd_hpcdh.c: after the last arrival over the segment (all four rays, from the arrival grid) plus
two lags the response is smooth, so only anchors are evaluated, their spacing 0.1 of the time
since the last arrival (at most 32 lags), the lags between them by cubic Lagrange interpolation
through four anchors (shifted inward at the ends: with three at the end of the window the error
was 1.6e-5 of the largest value). FD_HPCDH_EVERY=1 evaluates every lag. Against every lag:
2.8e-7 of the largest value (4 elements of 250 m, 40 lags), 1.4e-6 (30 elements of 200 m, 300
lags), 3.2 times faster there (6.2 against 20.0 s); spacing 0.2 (at most 64) was 3.9 times faster
but 1.6e-5 before the end fix. The four half-plane ruptures unchanged to the printed mm.
test_fd_hpcdh.py compares a file written with FD_HPCDH_EVERY=1 with the prototype (1e-8) and the
default file with it (1e-5).
make_2d_subduction.py: straight faults (the splays) get elements of exactly h from their top, the
remainder dropped at the bottom (the gap to the megathrust grows by less than h); curved ones
keep nearly equal lengths. rsf_solve requires one element size for all straight runs not joined
into polylines; two splays of 1005.8 and 992.4 m had stopped the setup. A section with two
splays (280 elements of 1 km) now passes it.
Idealized section at 1 km (megathrust to 60 km and one splay, 257 elements; one core): all tables
458 s against 1134 s before the anchors, static gate unchanged (1.552e-8).
Profile (gprof, 30 elements of 200 m, 300 lags): half the time in the C library's complex
division (__divdc3, with its overflow guards). Now: cdh_div (multiplication by the conjugate over
the squared modulus; the moduli stay far from overflow), omega^2 = -1 used directly in the
incident Green's function, tau and tau' sharing their square roots in Newton (bit-identical to
before), and the path point predicted from the previous lag's point and dq/dt. 20.0 s for every
lag, 6.2 s with the anchors, 3.7 s with cdh_div, 2.8 s with the shared roots, 2.5 s with the
prediction. The prediction changes the late lags of short-t0 entries by up to 6.5e-7 of the
largest value (near 40 t0 the four rays cancel to about 1e-8, so q's last digits matter; the tail
was accurate to about 5e-5 anyway). A rewrite of the incident algebra (sums over p, r written out)
gained nothing and was dropped. 1 km idealized section: all tables 233 s on one core (1134 s
before the anchors, 458 s with them), static gate 1.552e-8.
Prototype tests (run_proto_tests.sh all): all pass except test_hd.py, which fails on the master
too: case D's fault-1 end time is 5.28 s against Harris and Day's 5.6 s with a tolerance of 0.3 s
(the C test fd_dynamic hd compares with stored prototype traces and passes). Bisected: it passed
when added (7bc1cc3, 2026-10-11) and fails from a4950d9 (2026-10-18, "fixed bug"), the fix of the
history indexing in shells.System.history_stress (lag l refers to the slice pushed at
k + lag0 - 1 - l), which also regenerated ref_tpv205_dx100.txt. So the 5.6 +- 0.3 s held with the
indexing error; with the fix the end time is 5.28 s. Whether to widen the tolerance (Harris and Day's
5.6 s is itself at their resolution) is left open.

### Layout of 2026-11-20 (tests and fully_dynamic reorganized)

No change to the C solver. Entries above this one use the former flat layout; the mapping:
- fully_dynamic/*.py (prototypes, generators, reference drivers) -> fully_dynamic/proto/;
  prototype tests test_*.py and the former check_halfplane_cdh.py, check_halfplane_dwn.py,
  check_halfplane_dwn_static.py, check_tada_quad.py (renamed test_*.py) -> proto/tests/, run by
  proto/tests/run_proto_tests.sh [quick|all]; README.md -> proto/README.md (a new README.md maps
  the folders).
- fd_plan.md, HANDOFF.md, fd_c_design.md -> fully_dynamic/docs/.
- make_2d_subduction.py, coarsen_2d.py, check_2d_resolution.py, compare_runs_2d.py,
  run_2d_cascadia.sh -> fully_dynamic/subduction2d/.
- c_port/run_step_fd.sh, run_many_stepover, summarize_rsf_step.py and
  src/testing/rsf_solve/gen_step.py -> fully_dynamic/stepover/; c_port/run_bp1_fd.sh,
  run_bp4_qd.sh and src/testing/rsf_solve/tpv14_stcmp.py -> fully_dynamic/benchmarks/;
  c_port/regress_rsf.sh, SANDBOX.md -> fully_dynamic/tools/.
- The checkers of the C tests (test_fd_dense.py, test_fd_hpdwn.py, test_fd_hpdwn_batch.py,
  test_fd_hpcdh.py, fd3d_dumpdiff.py) -> src/testing/rsf_solve/py/; the rsf_solve end-to-end
  scripts (test_fd_sequence.sh, test_fd_halfplane.sh, test_fd_mpi2d.sh, test_fd3d_*.sh) ->
  src/testing/rsf_solve/e2e/.
- run_tests.sh [tiers] [MPI command]: tiers unit (C modules), ruptures (test drivers), rsf (e2e),
  mpi (rank identity), all; default unit,ruptures. New in it: test_fd_halfplane.sh (not run
  before) with both table methods, test_fd_mpi2d.sh with FD_HP_METHOD=cdh, test_fd3d_mpi.sh.
  One line per check (PASS, FAIL, SKIP, seconds, the check's last line) and a summary.
- Removed (git history): h_gates/, run_h11_measurements.sh, the prototype stepover study
  (run_step.py, sweep_step.sh, sweep_step2.sh, summarize_step.py; rsf_solve's stepover/ replaces
  it), compare_qd_fd.py (compare_runs_2d.py), run_2d_sensitivity.sh (run_2d_cascadia.sh),
  fs3d_compress.py, fs3d_cost.py, gen3d_point.py, fd3d_rs.py, run_rs_rupture.py, stab_random.py,
  stepover_events.py, tpv10_compare.py, tpv101_compare.py, the PNG figures.
- Prototype tests: test_shells.py's history check called history_stress(lag0 = 2) after pushing
  the current slip rate; the routine expects the call before it (the stepper's order), so the
  check failed on the master; the test now calls it before the push (no change to shells.py).
  test_stepper.py's TPV205 case skips without the untracked reference data (proto/ref).
  test_fs3d_*.py need the Okada library, whose recipe missed src/util/mysincos.c (now in
  proto/fs3d_static.py).

### M11 in C: fd_hpcdh.c (2026-11-19/20)

fd_hpcdh_batch (src/rsf_solve/fd_hpcdh.c, fd_hpcdh.h): the same arguments and outputs as
fd_hpdwn_batch_ext, selected in fd_tables.c by FD_HP_METHOD=cdh (DWN stays the default until
the comparisons on larger sections). Per entry: the arrival times of the four rays on a grid of
65 points along the source segment (once), per lag the breakpoints (regula falsi on the exact
arrival time; a grid value equal to t counts, and an interior minimum between grid points is
located by golden section), 16 Gauss nodes per piece with the cosine substitution, the path at
each node by Newton from the previous lag's point at the same node (the saddle and the
continuation from it only without one), beyond 40 first arrivals the tail K t + c - b / t.
Static tractions K by Crouch and Starfield (interact's tdd_coeff, half minus full plane; now in
FD_OBJS), exact, instead of the DWN static evaluation (which differs from it by 2e-5 for the
rupture-test fault and 2e-4 for a fault from 300 m depth). OpenMP over entries.
Bugs found on the way: the breakpoint test missed an arrival time equal to t on a grid point
(self-pairs at the S arrival, 15 percent); a minimum of the arrival time between grid points was
missed (an O(1) error just after it, since the integral of 1 / sqrt over a minimum does not
vanish with its width); the Newton saddle could exit at a bisection midpoint (arrival times off by
up to 96 percent; now 5e-16 against bisection over 80,000 random cases). The prototype has the
same breakpoint logic now.
Checks: test_fd_hpcdh.py (run_tests.sh): C against the prototype 1.9e-11 of the largest value
over all entries and lags before the tail, static against Crouch and Starfield 1.6e-13; tables
identical on 1 and 3 threads; test_fd_mpi2d.sh with FD_HP_METHOD=cdh: tables and runs identical on 1, 2 and 4 ranks (curved fault and half plane); rsf_solve static gate 1.7e-9 (DWN 7.8e-8). Half-plane ruptures
(fd_dynamic fsrup, |slip| top / middle / bottom, run_tests.sh with their own references): buried
thrust 0.672 / 1.323 / 0.657 m (DWN at q = 8: 0.673 / 1.322 / 0.663), buried normal identical,
thrust to the surface 2.300 / 2.090 / 0.883 (2.305 / 2.087 / 0.898), normal to the surface 1.561 /
1.555 / 0.770 (1.562 / 1.555 / 0.773); about 1 s each against minutes. The tables differ at lags
inside fronts: an S-S front 0.835 to 0.846 s wide over the segment sits on lag 29 of entry
(12, 1), CdH 171,024 Pa, DWN -224,296 Pa (q = 16), neighbours within 3 percent. CdH samples the
ramp response exactly there (the time stepping is exact for piecewise linear slip with exact
samples, as the full-plane closed-form tables are); DWN, band-limited, smooths fronts: at a
front the Python DWN moved toward CdH as wavenumbers were added (60 to 99 kPa against 127 kPa at
the onset itself, the remaining difference within 0.3 ms of it), and agrees away from it. So the
15 mm at the bottom of the thrust reaching the surface is taken as DWN's error. FD_HPDWN_HFRAC
(diagnostic): the wavenumber limit 2 pi / h, h this fraction of min(a, depth sum), default 0.25;
0.08 left the ruptures unchanged (the frequency-dependent limit binds first).
Small subduction section (85 elements of 500 m, normal coupling, one core): setup and the QD run
to the first event 55 s; first event mean slip 1.9010 m (DWN 1.9000), duration 1353.6 s (1358.2),
peak slip rate 1.745 m/s (1.798).
Cost: about 26 microseconds per entry and lag on one core in the batch test (12 elements, 400
lags; approximate); projected about 6 h on one core for PD13 at 250 m (about 8e5 entries, about
1000 lags), i.e. minutes on 64 threads, to be measured.

### Slip in both directions and the normal-stress floor (2026-11-18)

Slip direction: the rate-and-state solve of the dynamic phase (fd_rsf_solve) worked in u = ln V
and held an element with negative stress at rest locked (rsf_local returned V = 0). The friction
law is odd in V, so V now has the sign of the element's stress at rest (H + K V - K_ii V_i, the
others at their current rates): the banded Newton works in u = ln |V| with V = sg exp(u) and the
signs sg fixed (rsf_newton); after convergence the signs are checked against the stresses at
rest and disagreeing elements flipped and restarted from rest (up to four rounds); the
elementwise fallback (rsf_local) solves on |Hloc| and restores the sign. As in the QD solver.
Peak rates in rsf_fd.c are taken in absolute value. test_fd_rsf (in run_tests.sh): 12 and 40
elements, every third with reversed stress: residual 3e-16, every rate with the sign of its
stress at rest, V(-H) = -V(H) exactly, all-positive stresses give positive rates (11 Newton
iterations, as before); the same with the fallback forced (TFR_MAXIT=1). The former solver gave
residual 1.0 (the reversed elements locked). The slip-weakening solve (fd_slipweak_solve, tests
only) still slips in the positive direction only.
Normal-stress floor (-sigma_floor, default 1 MPa, with -calc_sigma_dot; 0 switches it off):
QD: the sigma rate is set to 0 where sigma is at or below the floor and would decrease further
(one-sided, unlike HBI's -limit_sigma, which holds sigma outside [min, max] in both directions);
the monitor counts the elements at the floor and warns when the count exceeds the largest so
far. FD: after each step sigma below the floor is set to it, the elements counted, and the phase
line is followed by a warning with the largest count. Opening is not modelled.
Checks (2026-11-18/19): run_tests.sh (53 checks before the MPI part, all PASS), test_fd_mpi2d
(curved fault and half plane, tables and runs identical on 1, 2 and 4 ranks), test_fd_halfplane
(7.8e-8), test_fd_sequence (unchanged); the QD harness regress_rsf.sh against the master build
(identity PASS), and QD with -calc_sigma_dot 1 on a small subduction section bit-identical to
the master (the floor not reached). A straight fault 1.5 km above the megathrust in its stress
shadow (-0.84 to -0.92 MPa per m of megathrust slip), started at 0.5 MPa shear stress: in the
event the new solver gives backward slip rates (-1e-23 m/s, the fault healed over 4 yr) where the
master's solver held it at exactly 0. QD against FD with normal coupling on the same section
without that fault (compare_runs_2d.py, sub-events within a day merged): events 2 and 3 0.6 and
0.5 yr (0.8 and 0.6 percent of the 79 yr recurrence) earlier with inertia, slip within 4 percent.

### Status of the 2-D in-plane path, and the scripts for subduction runs (2026-11-18)

Working (2-D in-plane, rsf_solve -fd_mode 1, aging law):
- full plane and half plane (exact half-plane kernels: full-plane tables plus the waves
  reflected at the free surface by DWN, fd_hpdwn.c), curved faults as polylines (dense tables),
  several faults (megathrust and splays), MPI by receiver rows and OpenMP; static gates against
  interact's Is (shear) and In (normal) at 1e-6 to 1e-7;
- PD13 (Cascadia, megathrust and four splays) at 2 km, 1 km and 500 m through 700 years and two
  events each; at 500 m the FD events are 2.7 and 1.4 percent smaller in slip than QD and the
  second comes 12.8 yr (2.2 percent of the cycle) earlier;
- setup cost of the reflected tables (q = 2, window 1.5): 2 km about 7 min (16 threads), 1 km
  28 min (32 threads), 500 m 2.7 h (64 threads).
Not yet done or known limits:
- normal-stress coupling (-calc_sigma_dot 1) not yet run on a section with the exact kernels (the
  comparison should have it; check that sigma stays positive on the shallow splays);
- 250 m and finer: the DWN tables cost too much (about 15 to 60 times 500 m); an exact time-domain
  evaluation of the reflected waves (Cagniard-de Hoop, cost pairs times lags) would be needed;
- resolution: 500 m resolves Lambda0 but h* only to 14.6 elements for 199 VW elements of PD13;
- splay junctions: splays end about one fine element from the megathrust, much less than a coarse
  element after resampling (the junction treatment of TPV14 at 250 m did not converge in 3-D);
- only the aging law; slip in one direction only in the dynamic phases (a locked element under
  negative stress stays locked).
Scripts (fully_dynamic/):
- make_2d_subduction.py: idealized sections (megathrust whose dip increases with depth, VS / VW
  / VS a - b with tapers, sigma = min(sigma_max, gradient z), optional planar splays, VS or with the
  megathrust's profile), written in the Cascadia section format; checked: tangents equal the
  centre steps to 0.015 degrees, splay ends one element from the megathrust, resampled by
  coarsen_2d.py and censused by check_2d_resolution.py;
- run_2d_cascadia.sh: now takes any section dir (absolute or relative), further rsf_solve options
  for all runs (e.g. "-calc_sigma_dot 1") and automatic stations (a fifth and a half of the
  megathrust); part c calls compare_runs_2d.py;
- compare_runs_2d.py: events of each run (onset, event slip, duration, recurrence), the FD phases,
  and QD against FD in sequence (onset differences in years and percent of the QD recurrence,
  slip differences), optionally a mean-slip figure (--plot).

### PD13 at 500 m with the exact kernels; the event tracker after a phase (2026-11-17)

PD13 at 500 m (453 elements, 64 threads, FD_HPDWN_Q 2, window 1.5): 700 years in 10,998 s
(setup about 2.7 h; the megathrust pair 408 x 408 with 1,304 lags, 4,097 frequencies, up to
15,829 wavenumbers), static gate 4.9e-7; phase 1 at 16.02 yr (3,774 steps over 3,384 s, peak 0.94
m/s, mean slip 10.75 m), phase 2 at 594.92 yr (3,714 steps over 2,112 s, peak 1.39 m/s, mean slip
13.07 m). QD alone: events at 16.02 and 607.71 yr, event slip (mean slip at arrest minus at onset)
11.05 and 13.26 m. FD: event 1 slip 10.75 m (2.7 percent less), event 2 13.07 m (1.4 percent less)
and 12.8 yr (2.1 percent of the cycle) earlier. At 1 km the FD events were at 15.89 and 596.31 yr.
The FD rsf_events.dat lacked the arrests: the tracker (rsf_post_event) toggles uc->slipping at
each TS event, and the arrest falls inside the dynamic phase, which the TS event detection never
sees; the next event's rise through the arrest threshold (vel_event times vel_event_hyst, about
5e-4 m/s) was then logged as the arrest of the previous event. rsf_phase_then_track now runs the
phase and, if the tracker is still in an event and the peak rate after the phase is below the
arrest threshold, logs the arrest at the phase's end and closes the catalog row.

### PD13 at 1 km with the exact kernels, and the window default (2026-11-17)

With the locked-element fix, PD13 at 1 km (226 elements, 32 threads, FD_HPDWN_WIN 1.5,
FD_HPDWN_Q 2) ran its 700 years: setup about 28 min, static gate 6.9e-7, phase 1 at 15.89 yr
(2,303 steps over 3,664 s, peak 0.93 m/s, mean slip 10.70 m), phase 2 at 596.31 yr (2,164 steps
over 2,112 s, peak 1.57 m/s, mean slip 13.20 m), 1,890 s in all.
The four half-plane ruptures of run_tests.sh (references at q 8, window 3), slip top / middle /
bottom in m:
| case | window 1.5, q 4 | window 1.5, q 2 | q 3 |
|---|---|---|---|
| buried thrust 0.673 / 1.322 / 0.663 | 0.673 / 1.322 / 0.663 | 0.672 / 1.320 / 0.662 | |
| buried normal 0.229 / 0.916 / 0.563 | 0.229 / 0.916 / 0.563 | 0.229 / 0.916 / 0.563 | |
| thrust to the surface 2.305 / 2.087 / 0.898 | 2.300 / 2.084 / 0.892 | 2.309 / 2.094 / 0.879 | 2.297 / 2.076 / 0.881 |
| normal to the surface 1.562 / 1.555 / 0.773 | 1.564 / 1.556 / 0.773 | 1.565 / 1.557 / 0.773 | |
The window 1.5 is now the default (within 6 mm everywhere); q stays 4, since q 2 moves the bottom
of the thrust reaching the surface by 19 mm (2 percent), where the reflected fronts are sharpest.
For sections whose faults stay well below the surface (PD13, megathrust top at 1.15 km) q 2 changed
the 2 km phase by 0.4 percent in peak slip rate and may be set with FD_HPDWN_Q=2.

### Bug: the aging-law update for a locked element (2026-11-16)

PD13 at 1 km with the exact kernels (32 threads, FD_HPDWN_WIN 1.5, FD_HPDWN_Q 2): setup 28 min,
static gate 6.9e-7, phase 1 at 15.89 yr normal (2,303 steps over 3,663 s, peak 0.93 m/s, mean
slip 10.70 m); then the QD integration rejected every step after the hand-back (also with
-fd_vback 1e-5). RSF_DEBUG_DOMAIN: patch 223 (the last element of a splay) with psi = -inf,
shear stress -8.8 MPa, slip 8e-9 m. An element under negative stress is locked in the dynamic
phase (rsf_local returns V = 0), and fd_rsf_psi_advance, with V floored at 1e-30, computed
theta' = dc/V + (theta - dc/V) exp(-V dt/dc), where theta is lost against dc/V = 8e27: theta' = 0,
psi = -inf. Now theta' = theta exp(-x) + dt (1 - exp(-x)) / x, x = V dt / dc (series below 1e-8):
equal to the former to all printed digits for V from 1e-9 to 10 m/s, finite for V = 0 (theta grows
by dt, healing). It had not shown before because no element was locked over a whole phase.

### M10 note: threads in the reflected tables (2026-11-08)

PD13 at 500 m with OpenMP (32 threads) ran on one core for a long time: the reflected tables of a
pair (fd_hpdwn_batch) were built before the builder's threaded loop and were serial apart from
whatever threads the BLAS used. Now the wavenumbers of each frequency (source amplitudes and
receiver factors, the bulk of the work besides zgemm) and the per-pair FFTs run on OpenMP threads
(one FFT plan per thread); fd_hpdwn.o is compiled with OpenMP. The tables are identical on 1 and
4 threads (test_fd_hpdwn_batch, 6 elements); every value is computed independently of the
others, so the sums are in the same order. With MPI the receiver rows are split over the ranks,
which also parallelises the batch (each rank repeats the source amplitudes).

### M8 note: MPI identity with an optimised BLAS (2026-11-05)

On Thor's 64-core machine test_fd_mpi2d failed: the station series of 2 and 4 ranks differed from
1 rank by up to 4e-5 relative (curved fault, full plane) and 9e-9 (half plane, 4 ranks only),
also with OPENBLAS_NUM_THREADS=1; in the sandbox (reference BLAS) all were identical. The 2-D
FD tables and marcher use no BLAS (the reflected tables use zgemm per rank's rows); the QD part
does (MatMult of Is on the distributed matrix, each rank's rows by its local product), and an
optimised BLAS sums in an order that depends on the number of rows, so the QD years before the
event already differ in the last bits. The test therefore now checks the tables exactly, by an
order-independent hash of their bits summed over the ranks (rsf_solve -fd_table_hash; equal on 1,
2 and 4 ranks for the curved fault in the sandbox, and changed by another compression
tolerance), and the station series to 1e-3 relative (identical with reference BLAS).
The hash found a real rank dependence in the half-plane tables: each rank chose the reflected
tables' discretisation (window, wavenumber range, source period, the reflected window ntr) from
its own receiver rows, so 1 and 2 ranks gave different tables (hash a7955ddb44a0b48c against
a7955ddd35f27f8d); the runs had still been identical in the sandbox. fd_hpdwn_batch_ext now takes
the discretisation from all receivers of the pair (and fd_tables.c the reflected window from all
rows); 1 and 2 ranks then agree (a7955ddb44a0b48c, unchanged on 1 rank). Each rank's zgemm over
its rows could still sum differently with an optimised BLAS; the hash would show that.

### WP7, C implementation in rsf_solve: status (2026-10-18)
Done, each verified in the sandbox before delivery (details in
fd_c_design.md sections 6 to 10, usage in rsf_solve_fd.md):
- M1 source reorganisation (src/rsf_solve/), skeleton, built-in FFT with
  an FFTW-ready interface, bit-identity and timing harness.
- M2 kernels, tables, segment detection, static gate against Is/In
  (1e-16 agreement, including cross-segment normal blocks and the
  half-plane image).
- M3 marcher core, LAPACK banded solve, slip weakening, standalone
  fd_dynamic: TPV205-2D equals the prototype to 1e-10, 25 times faster.
- M4 rate-and-state, images, history seeding, switch as a TS event with
  the phase in the post-event callback, hand-back: BP1-FD three events and
  the single-fault sequence equal the prototype to the printed precision.
- M5 two parallel segments with normal-stress coupling through the phase:
  the prototype's stepover case (1 km step, 2 km overlap, 0.5 km margins)
  reproduced (segment 1 follows segment 0 after 53 min, slips per event
  within 0.3 percent); event log ordering fixed.
Harness: identity PASS on every patch; the timing column is noise at the
run lengths the sandbox allows.

Next, in order:
1. BP1 at 25 m with rsf_solve (run_bp1_fd.sh 25 520 12000, 2026-10-19):
   QD events 196.364, 271.983, 349.804, 428.102, 506.448 yr (prototype
   196.36, 271.98, 349.82, 428.12, 506.48; group 4 at 50 m 196.36, 271.97,
   349.78, 428.07, 506.40). FD phases at 196.3638, 302.1023, 420.8015 yr
   with 11077, 9784, 10554 steps and peak slip rates 13.59, 11.56,
   12.52 m/s (prototype 196.36, 302.11, 420.81 yr; 11074, 9783, 10551
   steps; 13.59, 11.56, 12.51 m/s). The C code reproduces the prototype at
   25 m. Wall time about 1 h per phase on one core, no faster than the
   Python: at 25 m the per-step cost is the history convolution (L M per
   source, here 12000 x 4096 x 2 complex products per step), which is the
   same algorithm in both. This makes M6 (partitioned convolution) the
   next code item. The unequal-segment sweep is done and pinned (WP6
   above).
1c. Coarse history for aligned long substeps (2026-10-21, fd_c_design.md
   section 15): exact; BP1 50 m phase 183 s to 50 s (312 s before M6).
   -fd_back_eps 0.05 at 25 m: 1e-6 relative in event times, 12 percent
   faster; stays opt-in.
1b. M6 delivered (2026-10-20, fd_c_design.md section 14): hybrid partitioned
   convolution (default), banded solves, single-FFT pushes, optional
   quasi-steady hand-back. BP1 50 m phase 312 s to 183 s at unchanged
   results, 110 s with -fd_back_eps 0.05. Extra tests: Harris and Day case D
   (two segments, normal coupling) in C against prototype traces to 5e-11.
   To check on the workstation: BP1 at 25 m with -fd_back_eps 0.05 against
   the default criterion, before considering it as a default.
1a. History alignment fix (2026-10-20, fd_c_design.md section 13): found
   while designing M6; prototype and C corrected together; BP1-FD at 50 m
   moves by 0.1 yr in recurrence (105.33 and 118.79 yr against 105.42 and
   118.74; sem2dpack 106.5 and 118.7).
2. M6 performance: partitioned FFT convolution over the lag axis
   (O(log L) amortised per step, factor 20 to 50 at L of a few thousand),
   then OpenMP over Fourier modes; identity to 1e-10 against M5.
3. M7 scope decisions: non-parallel segment pairs (dense lag tables, needed
   for branches and TPV14/15-2D), VE memory carried through a phase
   (-ve_mode with -fd_mode), MPI distribution of the tables, slip law and
   flash heating in the C friction (prototype has them), in-plane half
   plane, 3-D elements.
4. Small items: pre-phase onset line in rsf_events.dat is done; station
   output of the QD stations (-rsf_stations) during phases; checkpoint
   that includes the FD record; a 3-D case in the harness.

### WP7, C implementation in rsf_solve (original plan)
Design in fd_c_design.md (2026-10-17): monitor-attached FD phase, no
changes to the QD code path, bit-identity and timing harness run at every
step, milestones M1 to M7 with their acceptance tests. M1 (source
reorganisation, skeleton, FFT, harness) delivered 2026-10-17. M2 (kernels,
tables, segment detection, static gate against Is; C tables agree with
the prototype dumps to 1e-12) delivered 2026-10-17.
- Kernels: Tada-Madariaga primitives for 2-D segments (four primitive
  evaluations per pair and lag) plus the large-time series; Tada (2006)
  triangles or space-time quadrature for 3-D.
- Tables: lag shells per pair; Toeplitz only when geometry allows; memory
  and cost as in section 3.
- Integration with the IMEX split: local damping and state implicit,
  nonlocal history explicit; the banded K[1] solve replaces the local
  friction inversion during FD phases.
- History restart and output of dynamic fields.

### Later
- Non-parallel pairs (dense tables) for branches and TPV14/15-2D.
- 2.5-D or 3-D stage before absolute jump probabilities; half-space
  static kernels with full-space dynamic correction as the first 3-D
  version, auxiliary traction-free surface as the consistent alternative.
- H-matrix compression of the dynamic shells: per-lag compression of the
  front is poor (factor 2); the arrival-shifted frame compresses to rank 4
  to 5 but needs a directional (PWTD or FDP=H) matvec. Stage-3 item for N
  above about 1e4.

## 5. Decisions open

1. Resolution for the first stepover ensembles: 100 m in Python now, or
   wait for the C port and start at 50 m.
2. Whether to spend a day on the Andrews/Dunham transition-length check
   before the ensembles, or carry the Harris and Day case A difference as a
   caveat.
3. Enhanced weakening (thermal pressurization, flash heating): the
   literature puts the largest QD/FD differences there; not in scope so
   far.

### The 6 percent deficit at 12.5 km in BP3-FD 90 degrees: a measurement artefact (2026-12-20, Claude Code on walter)

cmp_event1.py took the rsf_solve event slip from the series record just before the dynamic phase,
but the sem2dpack slip from its last fault record before onset, which is 0.09 yr earlier (its
records before an event are about 0.1 yr apart). The sem2dpack interval therefore includes the late
nucleation slip, up to 0.17 m at 12 to 13 km (the hypocentre). With the rsf_solve slip taken over
the same interval (series record nearest the same time before its own onset), event 1 slip at
0 / 5 / 10 / 12.5 / 15 km against sem2dpack (one-sided, h0 0.2 km): 50 m -1.4 / -0.7 / -0.9 / -0.8 /
-0.9 percent, 100 m -1.8 / -1.2 / -1.3 / -3.8 / -1.6 percent; converging with refinement.
cmp_onset.py (new, fully_dynamic/benchmarks/sem2dpack_bp3) compares the state before the event at
fixed times before each code's own onset: at 5 and 1 yr before, log10 theta and log10 V agree to
about 0.05 and shear stress to 0.03 MPa at all depths (normal stress constant, vertical fault);
0.1 yr before, the nucleation zone differs slightly (log10 V -8.18 against -7.92 at 12 km), which
fits the onsets 0.07 yr apart (183.917 against 183.990 yr). Rupture times at the stations, relative
to the earliest (12.5 km on both sides), agree to 0.1 to 0.3 s (sem2dpack records 0.1 s apart);
peak slip rates within 10 percent except at 7.5 km (2.56 against 1.81 m/s) and 17.5 km (1.16
against 1.87). cmp_event1.py and cmp_onset.py now use the same interval on both sides.
Still different: slip below 16 km (velocity strengthening), where sem2dpack keeps slipping after
the dynamic phase (max V below 1e-3 m/s only 36 days after onset; rsf_solve after 1667 s): at
17.5 / 20 km rsf_solve 1.04 / 0.18 m, sem2dpack 0.90 / 0.00 m at the end of its dynamic phase and
1.63 / 1.05 m 36 days later. Not checked yet which code's afterslip is right (next: rsf_solve QD
alone after the hand-back, and sem2dpack's switch back to quasi-static).

### BP3-FD 90 degrees: afterslip agrees with sem2dpack (2026-12-21, Claude Code on walter)

The open item of 2026-12-20 (rsf_solve below 1e-3 m/s 1667 s after onset, sem2dpack only after 36
days) came from the sem2dpack output: its dynamic phase ends 23.6 s after onset with max V still
1.1e-2 m/s, and its next fault record is 36.5 days later, so "36 days" was a record time, not the
time V fell below 1e-3. cmp_afterslip.py (new, benchmarks/sem2dpack_bp3) compares both codes at the
same times after each code's own onset (rsf_solve onset from rsf_events.dat: the series has no
records inside a phase), slip from the same interval before onset as cmp_event1.py. The rsf_solve
station files (fltst_dp*, every 0.1 yr when slow) fill the gap of the all-cell series (records
every 1 yr below 1e-6 m/s), within 1 to 3 days of sem2dpack's record times (rsf_solve later, so its
slip there is if anything overestimated). 50 m against h0 0.2 km, one-sided:

| down dip | 36 d | 73 d | 0.5 yr | 1 yr | 3 yr | 10 yr |
|---|---|---|---|---|---|---|
| 17.5 km rsf / sem [m] | 1.604 / 1.632 | 1.684 / 1.713 | 1.809 / 1.834 | 1.915 / 1.939 | 2.113 / 2.129 | 2.370 / 2.378 |
| 20 km | 1.031 / 1.047 | 1.146 / 1.162 | 1.316 / 1.333 | 1.463 / 1.478 | 1.726 / 1.738 | 2.069 / 2.071 |
| 25 km | 0.359 / 0.361 | 0.489 / 0.495 | 0.691 / 0.699 | 0.870 / 0.876 | 1.189 / 1.196 | 1.613 / 1.607 |

log10 V at the stations agrees to 0.02 to 0.03 (25 km after 0.5 yr: 0.11 to 0.13, rsf_solve slower).
Differences are 0.4 to 2 percent, shrinking with time, the same order as the coseismic slip
differences at 50 m; not checked at 100 m. With this, event 1 of BP3-FD 90 degrees agrees with
sem2dpack in the state before the event, coseismic slip, rupture times and afterslip.

### Default window tolerance 1e-3 in the in-plane half plane (2026-12-21, Claude Code on walter; Thor's decision)

Step 3 of history/fd_2d_validation_plan.md (single rupture, vertical, to the surface, against sem2dpack 50 m,
graded mesh, ngll 5): at -fd_tol 1e-2 the potency ratio is 1.015 / 1.016 / 1.016 / 1.013 at 200 / 100 /
50 / 25 m, a bias set by the window; at 1e-3 1.0146 / 1.0097 / 1.0056 / 1.0031, converging about
linearly; every lag at 50 m 1.0011. Whole plane (Toeplitz, 1e-2) 1.0145 / 1.0080 / 1.0048 / 1.0032.
Cost of 1e-3: 10 to 15 percent more wall time, 2 percent more memory (fd_dynamic fsrup, 32 threads).
rsf_fd.c: the default of -fd_tol is now 1e-3 when the tables are in-plane half plane (fd->hpdwn) and
-fd_tol is not given; 1e-2 elsewhere (antiplane, whole plane, 3-D). The compression tolerance stays
1e-7 unless -fd_tol is given (then 1e-5 times it, as before). Runs before this date used 1e-2
throughout. Check, BP3-FD 90 degrees, 100 m, event 1 with the new default (fd_checks/validation/s2b/
dz100_omp32_default1e-3): mean slip 1.5184 m (1e-2: 1.5088; 50 m at 1e-2: 1.5173; sem2dpack 1.526 at
the end of its dynamic phase), peak 13.69 m/s (1e-2: 12.93; sem2dpack 16.9), lag data 601 MB (492),
run to 190 yr 138 s on 32 threads. Tests after the change: unit and ruptures 50 passed, 6 failed (no
sympy in walter's python3: the prototype reference checks), rsf 7 passed, 1 failed (3-D parallel
planes, failing before, section 4 item 6 of HANDOFF.md).

### BP3-FD 90 degrees: event 3 differs from sem2dpack (2026-12-21, open)

To 600 yr: sem2dpack (one-sided, h0 0.2 km) 183.99, 275.47, 368.25, 463.10, 557.01 yr (mean slip
1.53, 0.95, 1.27, 1.11, 1.16 m); rsf_solve 100 m 183.93, 275.60, 395.58, 485.73, 597.31 (1.51, 0.96,
1.62, 0.88, 1.58); 50 m 183.92, 275.62, 409.16, 496.20 (1.52, 0.95, 1.82, 0.30). The difference arises
in the interseismic period after event 2: to about 345 yr the state agrees (tau within 0.1 MPa, V near
11 to 16.5 km within 5 percent); at 346 to 352 yr sem2dpack has a slow transient at 14 to 15 km (V
3.8e-10 to 7e-10 m/s and back), at 366 yr a second that nucleates event 3 at 12.8 km; rsf_solve (50 and
100 m alike) creeps smoothly, no transient. -rtol 1e-8 (100 m): event 3 at 393.34 yr, no transient,
so not the QD step control. Running: sem2dpack two-sided h0 0.2 km and one-sided h0 0.1 km to 420 yr.
(These runs used -fd_tol 1e-2; the event-3 difference is in the QD part.)

### BP3-FD 90 degrees, event 3: sem2dpack at h0 0.2 km is not converged there (2026-12-21)

sem2dpack runs to 420 yr: two-sided h0 0.2 km 183.99, 275.84, 368.58 yr (1.53, 0.97, 1.25 m), the same
as one-sided h0 0.2 km (183.99, 275.47, 368.25), with the same transient at 348 to 352 yr; so the
symmetry reduction is not the cause. One-sided h0 0.1 km: 183.92, 274.87, 391.61 yr (1.52, 0.93,
1.60 m), no transient at 348 yr (max V at 11 to 16.5 km stays 3.6e-10 to 3.8e-10 m/s), a transient at
364 to 366 yr that does not nucleate. Event 3 at h0 0.1 km agrees with rsf_solve 100 m (393.3 yr at
-rtol 1e-8, 395.6 yr at 1e-6; 1.59 / 1.62 m), and event 1 with rsf_solve's 183.917 yr (h0 0.2 km:
183.99). The 368 yr event of sem2dpack at h0 0.2 km is a resolution effect of that run. Event 3 is
sensitive to resolution in both codes (rsf_solve 50 m: 409.2 yr, 1.82 m; sem2dpack 368 to 392 yr from
h0 0.2 to 0.1 km); its timing after the long interseismic period following the small event 2 is not
a converged quantity at these element sizes, events 1 and 2 are.

### 2-D validation steps 4 and 7 set up: dipping faults against sem2dpack (2026-12-21, Claude Code on walter)

sem_fsrup_dip.py (single ruptures) and mk_bp3_dip_2s.py (BP3 cycles, cycle branch): two-sided faults
on skewed tensor-product meshes whose lines run parallel to the fault and the free surface.
sem2dpack's slip is (u2 - u1) along t = (n_z, -n_x), n the outward normal of side 1; with the
footwall as side 1 and the fault dipping towards +X, thrust is negative slip (checked with
osides=T: hanging wall up dip). sem2dpack's time step ignores the skew of the elements: at 30
degrees Courant 0.5 and 0.35 blew up within 0.2 s, 0.25 was stable; both scripts now use
min(0.5, 0.5 sin(dip)). DIST_LINEAR needs ascending input (its sort is unreachable code).
First results against sem2dpack 200 m (20 s, potency ratio fd / sem): 60 degrees thrust from the
surface 0.998 (fd 100 m every lag), 0.997 (50 m every lag), 1.001 (50 m, tol 1e-3); normal 0.993
(100 m); thrust buried 1 km 1.016 / 1.005 (fd 200 / 100 m). Surface slip of the 60 degree thrust
11.0 m (fd 100 m) against 11.9 m (sem2dpack 200 m), to be checked with the finer sem2dpack runs.
Running: sem2dpack 100 and 50 m (60 degrees), 200 and 100 m (30 degrees, Courant 0.25); fd_dynamic
200 to 25 m; sem2dpack BP3 at 60 and 30 degrees (h0 0.2 km, to 400 yr) against rsf_solve 100 m
(bp3_thrust_{60,30}_dz100_fix1221). HANDOFF.md section 4b now holds the plan for 3-D.

### Review of the plan and hand-off (2026-12-21, Claude Code on walter)

Corrected in HANDOFF.md, the validation files and the best practices:
- "4 to 8 times faster than sem2dpack" held at equal element size only, not at equal accuracy.
- The excess at -fd_tol 1e-3 is still mostly the window (every lag at 50 m: 1.0011 against 1.0056).
- BP3 event 3: called a sem2dpack resolution effect; rsf_solve moves too (396 / 409 yr at 100 / 50 m), so
  neither is converged and the match at 392 to 396 yr proves little.
- Steps 4 and 7 do not cover Cascadia: the megathrust dips 3 to 25 degrees (median 9 in PD06, PD07), is
  curved, and has splays. New checks: HANDOFF.md, section 4, item 3.
- 3-D plan: MPI table builds, the quasi-2-D dipping check (B6) and BP5-FD against Lambert already
  existed; the fault-table window has no tolerance (fd3d_tab_create), so the 2-D error does not carry
  over there; -fd3d_dp 0 does not test the window; 125 m TPV14-type tables do not fit in memory.

### Step 4, 60 degrees against sem2dpack 100 m (2026-12-21, Claude Code on walter)

Potency ratio fd_dynamic / sem2dpack, 20 s (sem2dpack 200 against 100 m: 0.9984 normal, 0.9987 thrust,
1.0089 buried):

| case | tolerance | 200 m | 100 m | 50 m |
|---|---|---|---|---|
| normal, breaks the surface | every lag | 0.9952 | 0.9918 | 0.9900 |
| | 1e-3 | - | 1.0251 | 1.0025 |
| thrust, breaks the surface | every lag | 0.9990 | 0.9968 | 0.9955 |
| | 1e-3 | 1.0140 | 1.0070 | 0.9996 |
| thrust, buried 1 km | every lag | 1.0246 | 1.0135 | 1.0077 |

The buried fault converges to sem2dpack. The surface-breaking dipping fault does not: with every lag it
settles about 1 percent (normal) and 0.5 percent (thrust) low; the vertical one is fine (1.0035 at 100
m). The slip difference arises at 8 to 12 s. Excluded: the reflected window (-fd_hpdwn_win 1.5 / 3 / 6
identical with every lag) and the reflected-wave method (DWN 0.9950, Cagniard-de Hoop 0.9952 at 200 m).
Not excluded: the treatment of the fault at the trace in either code, including the sem2dpack mesh corner
there (its 50 m runs are going). Cause open.
At 1e-3 the 100 m normal fault is 2.5 percent high, and a longer reflected window makes that worse (1.025 /
1.033 / 1.038 at win 1.5 / 3 / 6): the tail treatment is not accurate for this case. The good 50 m values
at 1e-3 are errors of opposite sign and no verification. Tolerance scan, normal, 100 m: 1e-3 1.0251,
1e-4 0.9940, 1e-5 0.9920, 1e-6 0.9918, every lag 0.9918 (1e-3 without the tail: 0.9591), with the same
memory (373 to 376 MB): 1e-4 would be the better half-plane default for dipping faults; its cost in a
cycle run (long phases, window not capped by the run length) is not measured yet. static_check.py (new) compares a final state with
the exact static half plane. Unit tier with sympy on walter: 30 of 30 pass.

### Assessment of the FD record before further changes; window of the half-plane tables (2026-12-21, Claude Code on walter)

At Thor's request the record was read before changing anything. What it already settles (dates: entries here):
- Exact half-plane kernels replaced the virtual surface (2026-11-05); a thrust reaching the surface agrees
  with a converged virtual surface to 0.1 percent at the top. Cagniard-de Hoop against DWN: 2026-11-19/22.
- Table build already sped up (anchors, own complex division, shared roots, prediction: 1134 -> 233 s);
  single-precision lags, band reordering, MPI rows and one-pass prefix moments done; a transposed history,
  row blocks and the partitioned-only convolution were tried and dropped.
- Cascadia PD13 at 250 m has been run (904 elements, 16 ranks, 2026-12-07): tables 561 to 581 s, a phase
  1032 s, of which dense history products 758 s, lag data 4.1 GB in single process (before the window fix).
  In cycles the history products are the cost, not the reflected-wave tables; those dominate single ruptures
  only. The cost has to be measured again with the present windows, not for the first time.
- QD and FD a few percent apart on Cascadia is also what the friction parameters suggest (2026-12-08), so
  small differences there are not by themselves a sign of an error.
- The reflected window 1.5 was chosen on 3 km faults over 3 s; the remark on its tail is open since 2026-12-20.

Tried in a separate copy (not in src): -fd_hp_keep (keep every lag of the reflected window whatever -fd_tol) and
-fd_hp_tail (the reflected tail beyond the window, c - b / t). 60-degree normal fault from the surface, 100 m,
potency against sem2dpack 100 m: every lag 0.9918; tol 1e-3 now 1.0251, with the tail only 1.0394, with keep
0.9918, both 0.9918; tol 1e-2 with both 0.9918; memory 370 to 374 MB in all. With both, window 1.0 / 0.75 / 0.5:
0.9936 / 0.9903 / 1.0752 with 277 / 223 / 166 MB. So keeping the window's lags removes the dependence on -fd_tol.
Not checked: cycles, Cascadia memory, the test suite.
BP3-FD 60 degrees thrust, 100 m, first event: tol 1e-3 1.3990 m, 1e-4 1.3938 m; lag data 929 and 963 MB.
30 degrees against sem2dpack 200 m (Courant 0.25), potency at 200 / 100 / 50 m: every lag, thrust 1.0023 / 1.0019 /
1.0023, normal 0.9922 / 0.9896 / 0.9883, buried 1 km 1.0187 / 1.0107 / 1.0067; tol 1e-3, thrust 1.0727 / 1.0590 /
1.0430, normal 1.0699 / 1.0511 / 1.0318, buried 1.0246 / 1.0115 / 1.0077. The error of tol 1e-3 grows as the
dip decreases. sem2dpack at 60 degrees without its Kelvin-Voigt rows (kv 0) gives 1.6 times the slip; its
sensitivity to kv is being measured (fd_checks/validation/s4long) before the 1 percent offset of the normal
faults is assigned to either code.

### The 1 percent offset of dipping faults that reach the surface was sem2dpack's (2026-12-21, Claude Code on walter)

sem2dpack, 60 degrees from the surface, 200 m elements, Kelvin-Voigt rows eta = kv dt; potency ratio of fd_dynamic (50 m, every lag):
| kv | 0 | 0.05 | 0.1 (used so far) | 0.2 | 0.3 |
|---|---|---|---|---|---|
| normal | 0.628 | 0.897 | 0.992 | 1.0042 | 1.0043 |
| thrust | - | 1.0039 | 0.997 | 1.0044 | - |
| normal-stress change, 2 to 12 km, normal fault [MPa] | -51 to 64 | -33 to 42 | -16 to 17 | -1.4 to 10 | -1.4 to 10 |
Below 0.2 the normal stress carries grid-scale noise, which feeds the slip through friction; the vertical
fault has no normal-stress change and is not affected. With kv 0.2 both senses agree to 0.4 percent at 50 m, as
the vertical fault. The step 4 runs of today at kv 0.1 (60 and 30 degrees) are replaced by
fd_checks/validation/s4kv. The dipping BP3 cycle set-up (mk_bp3_dip_2s.py) has no Kelvin-Voigt rows: its
normal stress has to be checked at the first event before it is used as a reference.

### -fd_hp_keep: every lag of the reflected window kept in the half plane (2026-12-21, Claude Code on walter; cleared by Thor)

fd_tables.c (fd_pair_build_poly), option -fd_hp_keep, default 1: in the in-plane half plane the window of an entry
reaches at least the end of the reflected window (-fd_hpdwn_win 1.5), whatever -fd_tol. Cause of the error it
removes: a window cut by the tolerance has its remaining sum added to one lag (tail_lump), which is right for
slow slip but too early while the fault still slips. 30 degree thrust from the surface, 200 m, slip top / middle /
bottom: every lag 9.076 / 7.411 / 1.554 m; tol 1e-3 without the option 9.633 / 8.067 / 1.608; tol 1e-2 with it
9.116 / 7.420 / 1.557. New test for this case; the vertical window test tightened from 0.25 to 0.03 m.
Not adopted: the reflected tail beyond its window (-fd_hp_tail in the trial copy): worse alone (1.039 against 1.025 on
the 60 degree normal fault), no effect on slip with -fd_hp_keep. The flaw is real (the normal stress of a planar
fault jumps to its static value when the reflected window ends); its effect in cycles is open.

### bin/rsf_solve with -fd_hp_keep; header dependencies (2026-12-21, Claude Code on walter)

makefile, FD_HEADERS: fd_opts.h, fd_hpcdh.h and fd_hpdwn.h were missing, so a change of struct fd_opts rebuilt only the
files edited and left the others with the old layout (found before a build was used). Added.
New binary against the old one: tools/regress_rsf.sh (QD, three cases) and BP1-FD at 100 m (antiplane, first phase)
bit-identical. static_check.py now uses the tdd_coeff wrapper of proto/fs_static2d.py instead of its own.

### Elements nearer to their mirror image than they are long: cdh_entry_split (2026-12-21, Claude Code on walter)

A thrust from the surface failed at shallow dips (200 m): at 15 and 10 degrees the top element never slipped, at 5 the run blew up. Cause:
the reflected tables by Cagniard-de Hoop for the elements at the trace. First-lag shear response of the top element in units of eta,
Cagniard-de Hoop / DWN (q 32): 45 degrees 0.32 / 0.45, 30 0.82 / 0.76, 20 1.90 / 0.84, 15 19.0 / 0.86, 10 575 / 0.98, 5 -673 / 1.24; so the self term of the first
step changed sign (damping -1.23 eta in the interior; +8 at 15 degrees, +286 at 10). The four rays cancel almost entirely and 16 nodes per piece do not
resolve a source whose image is nearer than its length. Fix (fd_hpcdh.c): such a source is cut into an odd number of equal parts (odd, so that an element's
own centre is not on a joint, where the static part is singular) and the parts' responses added; image distance below CDH_NEAR = 2 half-lengths. Lags with
CDH_NEAR 2, 4 and 8 agree to 1e-5 of the largest value from 60 to 3 degrees, later lags with DWN to 1e-4. Results at 30 degrees and more unchanged to the mm.
New tests: 10 degree thrust from the surface; two parallel faults (fd_dynamic fsrup -fd_fsrup_second, -fd_fsrup_nuc). QD bit-identical (regress_rsf.sh).

### 2-D simple cases: summary of the validation; 3-D notes (2026-12-21)

Results: history/fd_2d_validation.md (top), practices: fd_2d_best_practices.md, consequences for 3-D: fd_3d_notes.md. sem2dpack's BP3 runs at 60 and 30 degrees
were stopped: no Kelvin-Voigt rows, 1e10 m/s at the first event at 60 degrees.

### Cascadia PD13, QD against FD with the corrected half-plane code (2026-12-22, Claude Code on walter)

See cascadia_2d_qd_fd.md: QD set-ups checked; FD events 72 (evolving normal stress) and 31 percent (fixed) larger, recurrence 57 and 24 percent longer than QD over 5000 yr at 500 m;
the same at 250 m; first event unchanged by tolerance, window, reflected-wave method, time stepping and element size (17.5 to 18.1 m). The earlier 1 to 4 percent, and the
estimate of 2026-12-08 that supported them, are superseded.

### 20 and 15 degrees against sem2dpack (2026-12-22, Claude Code on walter)

fd_checks/validation/s15; Courant 0.25 sin(dip) (0.129 at 15 and 0.171 at 20 degrees were unstable), kv 0.2, 200 m. Potency fd/sem at 100 m, defaults:
20 degrees thrust 1.0105, normal 1.0023; 15 degrees thrust 1.0114, normal 1.0086. Details: history/fd_2d_validation.md, top.

### Straight faults: threads for the Toeplitz history and the static products, zeros of the step operators skipped (2026-12-22, Claude Code on walter)

Found with the Thomas et al. (2014) case (one straight antiplane fault, 2400 elements of 100 m): its FD phases gained nothing from threads or ranks. Every rank
did the whole Toeplitz history, a full N x N static product (with the normal-stress matrix, zero in antiplane) and full products with the operators B_k, C_k,
which are zero outside a narrow band. Now (fd_march.c): the sums over wavenumbers in chunks of 256 on s->nthr threads (order of the sums over the lags kept, so the
result does not depend on the threads), the static products threaded and without the normal part in antiplane, dense_mult limited to the nonzero columns of
each row (op_ranges). s->nthr is the OpenMP thread count, or 1 if ranks times threads exceed the cores (MPI started without OMP_NUM_THREADS). First phase at 100 m:
231 s on 10 ranks before, 55 s on 8 threads, 65 s on 16 (shared machine); at 50 m 1471 s (16 ranks, 2026-12-08) and 344 s (8 threads); same slip and peak rate. Straight
faults: one rank, 8 threads. Remaining: the band solves of fd_rsf_solve (half of the phase now), half spectra (factor 2 in memory). Tests: 76 passed. bin/rsf_solve
of 2026-12-22 09:17 (md5 a7096ee5) contains it; Cascadia runs finished before 09:20 used fbad00e3.

### Curved faults in the whole plane: tighter window for pairs that are not parallel; resampling fixed (2026-12-22, night, Claude Code on walter and theo3)

Papers read and archived in fully_dynamic/papers (not under git, README.md there). Test found in them: the seamount of Romanet and Ozawa (2021), a curved in-plane fault with
rate-and-state friction and normal stress changes, against their space-time solution (benchmarks/run_romanet2021.sh, plot_romanet2021.py; history/fd_2d_validation.md).
- rsf_fd.c, fd.h: pairs that are not parallel, in-plane whole plane, use -fd_tol 1e-4 unless it is given (fd->tol_dense). At 1e-2 slip was 17 percent too large, at 80 m elements 81.
  Straight faults and stepovers do not change, the half plane neither. New test: "2-D curved fault, rate and state" (e2e/test_fd_curved.sh, 11 s), fails with the old binary. Suite before it was added: 76 passed.
- Half plane at its defaults, the same fault 40 km deep at five dips: 0.22 percent rms.
- subduction2d/coarsen_2d.py: followed the file order; splays of PD06 and PD07 came out turned by 180 degrees, with the initial shear stress in the wrong sense. Now along the tangents, and it
  stops on gaps. PD13 bit for bit as before; all earlier resampled PD06 and PD07 runs are void (cascadia_2d_qd_fd.md).
- Compiler warnings of make really_all: petsc_matrix_operations.c (a buffer 16 characters longer), config/makefile.gcc_petsc (hmmvp headers by -isystem); 49 before, none now.
- bin/rsf_solve of 2026-12-22 20:44 was linked from older objects and does NOT have the new default (the new test fails with it): rebuilt by Thor 2026-12-23 09:36, all 9 tests of the rsf tier pass (curved fault 1.0512 m). Runs of the night before used frozen copies (fd_checks/cascadia/rsf_solve.a7096ee5, fd_checks/romanet2021/rsf_solve.dense).

### FD against sem2dpack: resolved cycles, dipping cycle; Cascadia at 250 m (2026-12-23, night, Claude Code on walter and theo3)

Numbers and reading in history/fd_2d_validation.md and cascadia_2d_qd_fd.md; settings in fd_2d_best_practices.md.
- Thomas geometry with a resolved cohesive zone (L 26 mm, 22 cells): the two codes give the same large events for 1000 yr, then the same statistics (333 +- 15 and 347 +- 31 yr, 12.7 +- 0.9 and 13.6 +- 0.8 m).
- Thomas et al. as published: our FD statistics at 100 and 50 m do not match theirs; 30 m to 2600 yr from two initial states is running (full30.sh, full30_th1.sh), about two days.
- BP3-FD, 60 degrees, event 1: mean slip and time within 0.6 percent of sem2dpack. sem2dpack needs a delay between normal stress and strength (mk_bp3_dip_2s.py, last argument); without it it loses the event at the free surface.
  An earlier note put the blow-up down to missing damping and the time step; that was wrong. Event 2 and 30 degrees: no usable reference.
  Ours at 50 m gives the same second event at 60 degrees (287.28 against 287.39 yr, 1.326 against 1.329 m); at 30 degrees the small second event has 18 percent less slip.
- Cascadia PD13 at 250 m: FD/QD 1.59 / 1.64 evolving, 1.29 / 1.39 fixed; PD06 and PD07 at 500 m 1.03 to 1.16 / 1.15 to 1.19.

### Recheck of the 2-D results, code review, Cascadia set, 3-D state (2026-12-28 and 29, Claude Code on walter, theo3, maude, donny)

- Emailed numbers computed again from raw output with separate code: confirmed but for some labels (fd_2d_validation_matrix.md, points 14 to 17). BP3 30 degrees thrust, event 2: sem2dpack with half the step at h0 0.1 km 0.208 m, 0.60 percent rms from ours; its limit is not known.
- Source patch fd_checks/fd_prep_20261228.patch, applied and bin/rsf_solve rebuilt 2026-12-29 (full suite 85 of 85 in a private build of the same source, rsf tier 12 of 12 with the new program): refuses -use_hmatrix with -fd_mode 1, checks -fd_stations, keeps the phase count over a restart, -fd_hp_mem per rank, no normal-stress history when it is fixed, a barrier before the hmmvp file is removed (runs on several ranks stopped now and then with "load failed").
- Normal-stress floor, QD forgets and FD remembers what it held up: settled Cascadia means change by 0.6 percent or less (cascadia_2d_qd_fd.md, section 8, with the prepared 250 m set).
- 3-D: TPV10 depends on the width of the virtual surface and is not converged; plan in fd_3d_notes.md, C and E.
- What went wrong and how to avoid it: fd_checking_rules.md.

### Clean-up of the FD code, shallow dips, BP7 (2026-12-29, Claude Code on walter, theo3, donny, maude)

- fd_checks/fd_clean_20261229.patch (applied 2026-12-29): curved faults keep their elements as given (cascadia_2d_qd_fd.md, section 8); one least-squares fit (fd_fit.c) for 2-D and 3-D tables, one GMRES for surface and strips, one routine each for the history record, station files, friction and static tractions in rsf_fd.c; declarations at the top, no shadowed names, comments on all functions; 280 lines less.
  Before and after: 100 of 103 output files identical, the other three (h6step) to rounding, and identical when compiled without fused multiply-add. Full suite 85 of 85.
- -state_law_file with -fd_mode 1 is refused (test_fd_catalog.py).
- BP3 thrust at 10 and 15 degrees (fd_checks/dip10), ours at 100 and 50 m. Event 1: onset within 0.05 yr, mean slip within 1 percent. The later FD events are not converged in time:
  10 degrees 299.77, 414.39, 498.68 yr at 100 m and 311.49, 422.04 yr (no fourth event) at 50 m; 15 degrees 282.59, 403.44, 483.07 against 293.33, 407.26, 499.87 yr. QD events move by 0.7 yr at most.
  Event 2 slips 10 to 15 percent more at 50 m. 25 m not run. Events of the 50 m runs in sem2dpack (fd_checks/ev_all, 10t and 15t; h0 0.2 km, largest cells 10 km across the fault, 20 km fail its resolution check):
  15 degrees event 2, reaches the surface: slip at the surface 2.56 m against 2.57 m of ours, mean slip 0.998 against 1.001 m, 26 s after the onset (sem2dpack still slipping at 8 mm/s; stress and slip at equal times not compared yet). 15 degrees event 1: stops when the rupture reaches the surface, normal stress no longer compressive. 10 degrees: slip rates of 1e12 m/s and more during the start of both events, not usable.
  Half the time step and finer meshes are running. sem2dpack returns 0 also after such a stop: look at the end of run.log.
- BP7-FD-A to 5 m, 2.5 m running, and H-matrix statics: fd_3d_notes.md, D2. fd_checks/fd_hmat_20261229.patch (after fd_clean, applied 2026-12-29): -use_hmatrix with -fd_mode 1 for one 3-D plane; suite 85 of 85,
  new test test_fd3d_hmatrix.py (whole space, vertical at the surface, buried thrust with evolving normal stress) on 1 and 3 ranks: same dynamic phases, later stress and slip within 2e-5 of the dense runs.
- 2026-12-29 evening: both patches applied, bin/rsf_solve rebuilt, 86 of 86 tests pass. Cumulative moment against loading (plot_cascadia_moment.py) and a case with splays triggered by the megathrust alone (make_active_splays.py): cascadia_2d_qd_fd.md, sections 9 and 10.
