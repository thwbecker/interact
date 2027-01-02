# `rsf_solve -fd_mode`: fully dynamic earthquake sequences

`rsf_solve` integrates rate-and-state earthquake sequences quasi-dynamically
(QD): the elastostatic interaction operators plus radiation damping. With
`-fd_mode 1` the coseismic phases are instead computed fully dynamically
(FD), with inertia and wave propagation, on the same fault geometry, friction
and loading, and the quasi-dynamic integrator resumes afterwards. Runs
without the option are unchanged, bit for bit.

This document gives the formulation, what it was checked against, the
options, and the current limits. Development notes and the Python prototype
that the C code was verified against are in `fully_dynamic/` (status summary
in `fully_dynamic/docs/fd_plan.md`, section 0; how to resume the work in
`fully_dynamic/docs/HANDOFF.md`).

Capabilities at a glance (what is validated and how well: `fully_dynamic/docs/fd_2d_validation_matrix.md`):

- 2-D (in-plane, antiplane): one fault or parallel segments with
  normal-stress coupling; rate-and-state and slip-weakening friction;
  second-order time marching (default) with variable substeps and an exact
  coarse history; mirror free surface for antiplane. Benchmarked against
  exact solutions, TPV205-2D, Harris-Day and SEAS BP1.
- 3-D, several planes of any orientation (bends, branches, dipping and turned planes;
  strike or dip slip; fd_plan.md G2): whole space, or half space for vertical strike-slip
  planes reaching the surface (free-surface images, G3a); dense cross tables
  cost L nr ns per step. Check: src/testing/rsf_solve/e2e/test_fd3d_multi.sh.
  Any other fault system in a half space: -fd_hs_static 1 (whole-space dynamics, exact
  half-space statics; within a few percent for buried faults; for ruptures reaching the
  surface 10 to 15 percent low in slip and a factor of 2 low in slip rate near the trace;
  fd_plan.md G4).
  Dipping faults (and dip slip) in a half space: several faults sharing the strike
  direction with one virtual surface (fd_plan.md G3b); check
  src/testing/rsf_solve/e2e/test_fd3d_msurf.sh. Faults of different strikes: a surface strip
  per fault (fd_plan.md H6).
- 2-D in-plane faults in a half plane (fd_plan.md M10): exact half-plane kernels, the
  full-plane tables plus the waves reflected at the traction-free surface y = 0, computed in
  the time domain by Cagniard-de Hoop (fd_hpcdh.c; see the section below) or, with
  `-fd_hp_method dwn`, by the discrete wavenumber method (fd_hpdwn.c); the fault slip is the
  only unknown. The static limit agrees with interact's half-plane Is and In to about 1e-6 or
  better. PD13 at 250 m (904 elements): all tables in about 10 minutes on 16 threads.
- MPI (3-D paths; fd_plan.md S2, S3, H7): the planes' tables, the local solves, the virtual
  surface and the dense couplings between planes, faults and strips are split over the
  ranks (the dense couplings by receiver rows, which also divides their memory and build
  time). The results do not depend on the number of ranks: the checks
  (src/testing/rsf_solve/e2e/test_fd3d_mpi.sh, and run_tests.sh) compare station files and
  final states byte for byte on 1, 2 and 4 ranks. The direct solve of the strips assembles
  and factorises the strips' first-lag operator on every rank. Speed: fd_3d_notes.md.
- 2-D, any segment geometry: pairs of parallel segments use Toeplitz tables, other pairs
  (bends, branches, images of dipping segments) dense tables, which cost L nr ns per step
  (fd_plan.md N1); coarse history applies to the parallel pairs only and the partitioned
  convolution (-fd_conv) is off when any pair is dense.
- 3-D, two parallel planes (stepovers, strike slip): one lattice for both, whole
  space or half space by the mirror image, exact statics (Is, and In with
  -calc_sigma_dot) for both planes; check with
  src/testing/rsf_solve/e2e/test_fd3d_pair.sh. The planes must be farther apart than
  the P-wave reach of one step (about 0.9 element at the default CFL).
- 3-D (one planar fault of squares, strike or dip slip): full space; half
  space with a mirror image for vertical strike-slip faults (BP5-FD first
  event within 0.1 s and 2 percent of BICyclE), an optional opening layer
  that makes the mirror exact, and a full virtual free surface for faults of
  any dip with normal-stress coupling (validated for buried faults; a
  resolution-dependent error at the trace for faults that reach the
  surface). Fixed fine steps; quasi-steady hand-back for speed.

## 1. Formulation

Boundary integral form of the elastodynamic traction on the fault, with the
static operators of `rsf_solve` kept and a hereditary dynamic correction
added. For element i at time t, with slip rate history V,

    tau_i(t) = tau0_i + loading_i t + sum_j Ks[i,j] delta_j(t)
               + sum_{l=1}^{L} sum_j W[l][i,j] V_j(t - l dt) - eta V_i(t),

eta = G/(2 c_s) the radiation damping that QD uses alone, Ks the static
operator (`rsf_solve`'s `Is`), and W[l] = K[l] - Ks dt the difference between
the elastodynamic response at lag l dt to unit slip rate during one time step
and its static limit. W decays to zero behind the waves, which is what makes
the window L finite; before the first arrival it equals -Ks dt exactly.
Radiation damping is therefore not an approximation in this scheme but the
instantaneous part of the kernel. The normal traction has the same structure
(Kn, Wn) and feeds the effective normal stress when `-calc_sigma_dot` is on.

Kernels. 2-D plane strain (in-plane, mode II, element type 30) and antiplane
(mode III, type 33), homogeneous medium, from the closed-form time-domain
primitives of Tada and Madariaga (2001) and Ando et al. (2007), with a
large-time series beyond beta t / r = 10. The antiplane free surface (half
plane, y = 0) is added by image sources. The tables are stored per pair of
parallel segments on the element-offset (Toeplitz) axis and applied by FFT.

Time stepping during a phase. Fixed fine step dt_min = CFL dx / c_s (CFL 0.52 in-plane, 0.5 otherwise)
with end-of-step collocation; the current step's slip rate enters through the
first-lag operator K[1], which couples the neighbours reached by the P wave
within one step, and that coupled system is solved exactly (banded) together
with the friction law: a Newton iteration in log V for rate and state. The
step is lengthened to k dt_min (k a power of two up to `-fd_kmax`) whenever
xi D_c / V_max allows, using the cumulative kernels sum_{l<=k} K[l]; the
history stays on the fine grid, so no re-interpolation is needed. The state
variable is advanced with the exact solution of the aging law over the step
(Lapusta et al. 2000); an explicit step was found to produce early healing and
40 percent too little shallow slip in BP1. With the slip law (`-state_law 2`, 2-D only, since
2026-12-24) psi relaxes as psi_ss + (psi - psi_ss) exp(-V dt/D_c), exact at the mean slip rate of the step.
Check of one full rupture on an antiplane fault of 72 L_b (a/b 0.625) started from the same mature state:
7.7 and 15.4 elements per L_b and CFL 0.5 and 0.25 give mean slips within 0.4 percent, while the peak slip
rate goes from 22 to 32 and 44 m/s; there an element slips up to 14 D_c in one step.

Switching. A phase starts when the maximum slip rate crosses `-fd_vsw`
(1e-3 m/s), detected as a TS event; the slip-rate history before the switch is
rebuilt from the last accepted QD steps. The phase ends when the slip rate has
stayed below `-fd_vback` (1e-4 m/s) for one full window, i.e. when the
hereditary term has flushed; psi, tau, sigma and slip are then written back
into the QD solution and the TS continues from the end of the phase. The
result is insensitive to `-fd_vsw` between 1e-3 and 1e-2 m/s (1 percent in
slip).
A 2-D phase stops the run with an error when a slip rate becomes non-finite or
exceeds `-fd_vmax_abort` (1e3 m/s), as a guard against numerical instability.

Window. Lags are kept while |W| exceeds `-fd_tol` (1e-2; 1e-4 for non-parallel pairs in the in-plane whole plane; 1e-3 in the in-plane
half plane) times the static interaction envelope; tightening to 1e-3 changed
BP1-FD results by less than the printed precision. In the in-plane half plane
1e-2 leaves single ruptures 1.5 percent too large in potency against sem2dpack
at every element size, 1e-3 converges with the element size (1.010 / 1.006 /
1.003 at 100 / 50 / 25 m) for 10 to 15 percent more time; hence its default
there since 2026-12-21 (fully_dynamic/docs/history/fd_2d_validation.md). `-fd_lmax` caps the window (memory), which is
appropriate when the natural window is set by distant pairs.

## 2. Verification

The C implementation reproduces the Python prototype to roundoff (TPV205-2D
station series to 1e-10 relative; BP1-FD and the single-fault sequence to the
printed precision of steps, durations, peak slip rates and slip per event),
and the prototype was checked against:

- exact solutions: the self-similar (Kostrov/Broberg) crack in modes II and
  III to 1e-3; static limits and the plane-wave identity;
- SCEC TPV205-2D against E. Dunham's MDSBI reference at 6.25 m: main-front
  arrivals within about 1.5 time steps (first order in time) at 100 and
  50 m, final slip within 0.4 percent;
- Harris and Day (1993) parallel stepovers, case D reproduced (trigger
  delays and locations); supershear transition lengths of Andrews (1976b)
  and Dunham (2007) when the cohesive zone is resolved by about 40 elements;
- SEAS BP1 in QD and FD at 50 and 25 m: event times, recurrence (105.7 and
  118.7 yr in FD), slip per event and station histories against the
  community solutions (sem2dpack, Jiang's SBIM); peak slip rates within a
  few percent at the shallow stations at 25 m. `rsf_solve -fd_mode 1` at
  25 m gave FD events at 196.36, 302.10 and 420.80 yr, the prototype's
  196.36, 302.11 and 420.81 yr, with the same step counts and peak slip
  rates (both before the history alignment fix of 2026-10-20, which moves
  the 50 m event times by 0.1 yr; fully_dynamic/docs/fd_c_design.md section 13).

`rsf_solve`'s own QD on the BP1 half-plane geometry agrees with the prototype
and with group 4's reference to 0.01 yr, and the FD tables' static limit
agrees with the assembled `Is`/`In` to 1e-16 (checked at every start,
`static gate` lines).

Added since (details and numbers in `fully_dynamic/docs/fd_plan.md`):

- second-order time marching (Noda, Sato and Kurihara 2020): equal to the
  prototype's version to 1e-10; BP1-FD converges 3 to 5 times faster than
  with the first-order scheme; BP5-FD at 1 km matches Lambert's BICyclE
  arrivals to 0.1 s and peak slip rates to 2 percent;
- 3-D kernels (Tada 2006) against an independent point-source quadrature
  to 1e-8 or better, C against Python at 600 points; TPV3 and TPV101 runs
  (TPV101 converging at first order, no station data available yet);
- free surface: mirror plus opening layer against Okada's half space to
  4.5e-4; the full virtual surface for buried dipping faults against Okada
  (1e-3 to 1e-4) and against the independent 2-D plane-strain prototype
  (slip to 0.3 to 0.6 percent, identical rupture times, with normal-stress
  coupling; `fd3d_test q2d`); BP4-QD and BP5 first events against the
  published runs.

## 3. Usage

    rsf_solve <usual options> -fd_mode 1 [-fd_lmax 6000] [-fd_stations 49,149,249]

Options (defaults in parentheses; the defaults are the recommended settings). `rsf_solve -h` lists
all of them in the same groups, the 3-D and free-surface options included, followed by a separate
block of development, check and diagnostic switches that production runs do not need.

Switching between QD and FD:

- `-fd_mode <0|1|-1>` off (0); dynamic phases (1); -1 only reports the switch
  threshold crossings.
- `-fd_vsw <m/s>` (1e-3) switch to FD; `-fd_vback <m/s>` (1e-4) return to QD
  after one window below it.
- `-fd_back_eps <f>` (0) return to QD once every slip rate has changed by
  less than this fraction over one window and the maximum is below
  `-fd_back_vmax` (half of `-fd_vsw`), instead of waiting until all slip
  rates are below `-fd_vback`. Justified because the hereditary term of a
  slip rate that is constant over a window equals the QD radiation damping;
  0.05 shortened BP1 phases by about 40 percent and moved event times by
  about 1e-5 relative.
- `-fd_snapshot_dt <s>` 2-D: slip rate, shear and normal stress and slip of all elements every s seconds of a phase, to
  `fd_phase_<n>_snap.bin` (format in `rsf_fd_output.c`), as long as the largest slip rate is above `-fd_snapshot_vmin`
  (1e-2 m/s). Default 0: off, and without cost. For movies: `fully_dynamic/subduction2d/movie_event.py`, and
  `wavefield_2d.py` for the waves in the rock.
- `-fd_dt_restart <s>` first QD step after a phase (3-D: 1e-2; 2-D: only if given, else the integrator's own choice).

Time marching:

- `-fd_cfl <f>` (0.52 in-plane since 2026-12-25, 0.5 antiplane and 3-D) c_s dt_min / dx; `-fd_nl <0|1>` (1) second-order marching.
- `-fd_xi <f>` (0.25) and `-fd_kmax <n>` (64): variable step dt <= xi D_c /
  V_max, in powers of two of dt_min.
- `-fd_coarse <0|1>` (1) steps of `-fd_kmax` substeps start at multiples of
  `-fd_kmax`; once a window holds only such steps, the history term is summed
  over the aligned blocks with block-aggregated kernels, which is exact and
  `-fd_kmax` times cheaper. The alignment rule changes BP1 event times by
  about 0.003 yr and peak slip rates by about 1 percent at 50 m.

History window and 2-D tables:

- `-fd_tol <f>` (1e-2; in-plane half plane 1e-3; in-plane whole plane, pairs that are not parallel, e.g. a curved fault, 1e-4) window tolerance; `-fd_lmax <n>` (0 = natural bound)
  cap on the window in fine-grid lags.
- `-fd_hp_keep <0|1>` (1) in-plane half plane: every lag of the reflected window (1.5 S
  times along the longest image path, `-fd_hpdwn_win`) is kept, whatever `-fd_tol`, which
  then acts on later lags only. 0 cuts the windows by `-fd_tol` (before 2026-12-21): with
  1e-3 single ruptures of dipping faults that reach the surface slipped up to 7 percent
  too much (30 degrees). Memory was the same in the cases tried (15 km fault).
- `-fd_tail <0|1>` (1) in-plane dense pairs (the half plane, polylines, non-parallel
  segments): the lags beyond each entry's window, including the large-time series to
  infinity, are added to its last kept lag, so the truncated window still gives the
  response to a slip rate that is constant over the window. 0 drops them (the behaviour
  before 2026-12-20, which made half-plane events 10 to 20 percent too small; see the
  section on the half-plane window below).
- `-fd_ctol <f>` (1e-5 times `-fd_tol` when given, else 1e-7) compression tolerance of the dense tables.
- `-fd_conv <0|2>` (2) history convolution: 0 direct sum; 2 hybrid, partitioned
  FFT for short substeps and direct for long ones (about three times the memory,
  fastest: BP1-FD at 50 m, history 14 s against 77 s). Results agree to roundoff.
  `-fd_conv_block <n>` (0 = automatic, fastest in the BP1 test) partition length
  in lags. The partitioned-only mode 1 was removed on 2026-11-21 (it differed by
  0.1 to 1 percent for steps of several substeps and was slower).
- `-fd_gate_tol <f>` (0.05) tolerance of the static gate (abort at 5x).
- `-fd_length_scale <m>` (1) geometry unit in metres.

Output and safeguards:

- `-fd_stations i,j,...` global patch indices written during every phase to
  `fd_phase_<n>_st<i>.dat` (time since switch, slip, slip rate, shear
  stress, fault-wide max slip rate, substep multiple); the final slip of each
  phase goes to `fd_phase_<n>_slip.dat` (index along the fault, patch, slip, slip rate and psi at
  the end, 2-D also the peak slip rate and its time after the switch).
- `-fd_vmax_abort <m/s>` (1e3) stop a 2-D phase at a non-finite or larger slip rate;
  `-fd_max_steps <n>` (2e6) abort a phase beyond this many steps.

Development and diagnostics (examples; the full list is in `rsf_solve -h`):

- `-fd_et <f>` (1.0) collocation offset of the first-order scheme (1 end of step; about 2
  is the Peirce-Siebrits scheme, halves grid-scale noise at a 0.5 percent cost in
  accuracy).
- `-fd_nk <0|1>` (0) 3-D: long steps (`-fd_kmax3 1`) by Newton-Krylov (experimental).
- `-fd_strips <0|1>` (0) 3-D half space, several planes: 1 uses one surface strip per fault in every case. By default vertical
  strike-slip planes use free-surface images, other planes one common virtual surface if they share a strike and strips if not.
- `fd3d_test` only, test `h6strike`: `-fd3d_h6_junction <0|1|2>` (0) geometry of the two faults (1: fault 1 starts at the
  end of fault 0's trace, a corner; 2: a branch), `-fd3d_h6_gap <m>` distance of fault 1 from that junction.
- `-fd_poly_full`, `-fd_force_dense`, `-fd_ct_explicit`, `-fd_mpi_allrows`,
  `-fd_table_hash`, `-fd_profile`, `-fd_verbose`, `-fd_debug`.

Output: one line per phase (`rsf_fd: phase n: t, steps, duration, peak slip
rate, mean slip, band, wall time`); the usual `rsf_events.dat`, monitor,
stations and catalog continue across phases (the tracker's onset line is the
pre-phase state, its arrest line the post-phase state).

Memory and cost. Tables take 16 L M bytes per table (two for in-plane), L
the window in lags and M the padded FFT length (next power of two above 2 N -
1 for one segment): BP1 at 50 m needs 0.5 GB with `-fd_lmax 6000`, 25 m
about 2.3 GB with `-fd_lmax 12000` with `-fd_conv 0`, about three times
that with the default hybrid convolution (use `-fd_conv 0` if memory is
short). A BP1 phase takes under a minute at 50 m on one core with the default
settings (it took 5 min before the speed-ups of 2026-10-20 and -21), and
about 45 min at 25 m before the coarse history; the history convolution dominates and scales as L M per
step, i.e. fourfold per halving of the element size; resolution of 5 or more elements per cohesive zone is needed for
slip and timing, about 40 for supershear transitions or near-threshold
triggering.

3-D (2026-10-23): with all elements 3-D rectangles forming a complete grid
of equal squares on one plane, `-fd_mode 1` runs the phases with the 3-D
marcher (Tada 2006 quadrant kernels). Whole space (`-full_space 1`, slip
along strike or dip) or half space for a vertical strike-slip fault whose
top row reaches the surface, where the free surface enters the dynamic part
through a mirror image and the static part uses interact's exact half-space
operator. 3-D phases use fixed fine steps by default; `-fd_back_eps 0.05` (quasi-steady
hand-back, as in 2-D) shortens the afterslip tail, about 4 times faster on
the BP5-FD first event at 2 km with the later slip unchanged to 1e-4 m.
`-fd_layer n` (3-D half space, vertical strike-slip fault reaching the
surface) completes the mirror image with a strip of opening elements on the
surface, +-n fault elements across the trace (`-fd_layer_m`, default 2:
elements of dx/2; `-fd_layer_margin`, default n, beyond the fault ends).
It removes the normal-traction error of the mirror; for BP5 the effect on
the first event is below 0.5 percent (fd_plan.md). Off by default.
In a half space, a planar fault that is not a vertical strike-slip fault (or any
fault with `-fd_surface 1`) uses a full virtual free surface: surface elements of
dx/4 (`-fd_surface_m`) over the fault's surface projection plus
`-fd_surface_ext` fault elements (default the fault width), three unknowns each,
zero traction. With `-calc_sigma_dot` the fault's normal stress follows the exact
static In plus the surface's dynamic part. This is new and tested on small
problems only (see fd_plan.md, steps B2 and B3). The surface's shear modes are
unstable for cS dt/hs between about 0.85 and 1.05; by default the surface is refined
to keep cS dt/hs >= 2 (dx/4 at the default CFL). Rows are graded by default
(`-fd_surface_grade 1`): widths of at most half the distance to the fault, from
dx/m near the trace up to dx far away. A fault whose top edge lies in the surface
continues one row above it (`-fd_surface_extend`, tied to the top row). Check with
src/testing/rsf_solve/e2e/test_fd3d_dip.sh. For faults that reach the surface the full
surface converges slowly at the trace (fd_plan.md, step B5); for vertical strike-slip
faults use the mirror image: it is exact in 2-D only, in 3-D it leaves the normal traction of the surface
(small when resolved: TPV14 0.2 percent in slip, fd_plan.md, H10). `-fd_table_statics 1`
replaces interact's exact Is by the tables' own statics (experiments only).
For 3-D sequences, `-fd_back_dyn 1e4` ends a dynamic phase once the fully dynamic
traction differs from the quasi-dynamic one by less than 10 kPa everywhere (for
`-fd_back_nwin` steps, default 10) and the peak rate is below the switching
threshold; on BP5-FD this halves the phase with afterslip unchanged to 1e-4 m
(fd_plan.md, L2). In 3-D the defaults are now `-fd_back_eps 0.05 -fd_back_dyn 1e4
-fd_reentry 10` (after a phase, the next one opens only above 10 vsw until the peak
rate has fallen below vback; fd_plan.md, L3); 2-D defaults are unchanged. The
traction criterion applies up to the re-entry threshold, so slow nucleation above vsw
is carried by QD until the rate exceeds 10 vsw (fd_plan.md, P4). For 3-D models at
500 m or finer, `-ts_rk_type 3bs` was needed for the QD part (`5dp` could stop in a rejection
storm during QD coseismic phases with the looser `-rtol` of these runs; not tested with the
default of 1e-7 since 2026-12-31).
`-fd_kmax3 1` enables steps of several substeps in 3-D (experimental, see
fd_plan.md). The 3-D phase station files have a fifth column, the number
of substeps of the step.

`-fd_nl 1` (default since 2026-10-25, 2-D and 3-D) is second-order time
marching after Noda, Sato and Kurihara (2020): midpoint slip rates in the
history and the radiation damping applied to the slip rate at the
collocation time. It is more accurate than the earlier first-order scheme
(`-fd_nl 0`) for event times, peak slip rates and rupture arrivals in every
benchmark tried (BP1-FD, BP5-FD, TPV205, a rate-and-state rupture); near
the jump threshold of a stepover, triggering delays at 100 m may be too
short and should be checked at finer resolution. See fd_plan.md.

2-D faults run on several MPI ranks: the dense tables are split by receiver rows (memory
and table time divided by the ranks), the results are the same for any number of ranks
(src/testing/rsf_solve/e2e/test_fd_mpi2d.sh); OpenMP threads within a rank remain as a stop-gap.

Curved 2-D faults (runs of fewer than four equal collinear elements joined end to start)
become polyline segments with dense tables (element sizes within 25 percent; `-fd_no_poly` to
keep straight runs); the dense tables can also be built and applied with OpenMP threads
(OMP_NUM_THREADS) within a rank. With several ranks set OMP_NUM_THREADS=1: unset, the table build starts one thread per core in every rank. -fd_dump_mode v writes all slip rates once when one first
exceeds v (diagnostic); -fd_table_hash prints a hash of all 2-D tables, which must be the same
on any number of ranks (the runs themselves can differ in the last bits with an optimised BLAS).

Restrictions in this version, refused with a message at start:
`-ve_mode 0`; aging law (`-state_law 1`), in 2-D also slip law (`-state_law 2`); 2-D elements only, forming
straight runs of equal, collinear elements with one common element size, or curved polylines (sizes within 25 percent)
(non-parallel runs use dense tables); full plane or half plane (exact
kernels) for in-plane, full or half plane (vertical segments) for
antiplane. H-matrix statics (`-use_hmatrix`) for one 3-D plane only (tested with 4, hmmvp): the static check then compares 9 columns by products;
2-D faults, several 3-D planes and `-fd_hs_static` need the dense `Is` and are refused.

### Cost

2-D dipping half plane, 40 km fault, one earthquake and the year after it: about 5 to 10 min at 100 m
(4 to 8 threads, 6 GB), 0.7 to 2 h at 50 m (8 threads, 38 GB peak while the tables are built); each halving
of the element size costs 7 to 10 times more. The tables are built once per run. Comparison with
sem2dpack: `fully_dynamic/README.md` (summary), `fully_dynamic/docs/fd_2d_best_practices.md`, section 4.

## 4. Example

Ready-made drivers (run from the repository root): `fully_dynamic/benchmarks/run_bp1_fd.sh
[dz] [tend] [lmax]` writes the BP1 files, runs QD and FD, prints the event times and phase
lines; `fully_dynamic/stepover/run_step_fd.sh W overlap margin [tend] [qd|fd|both]` runs a
two-segment stepover sequence and `fully_dynamic/stepover/summarize_rsf_step.py` tabulates the
jumps (delay of the second segment's
rupture after the first, binned as immediate, minutes, hours, days).

### Stepover sequence

    fully_dynamic/stepover/run_step_fd.sh 1.0 2.0 0.5 1400 both
    python3 fully_dynamic/stepover/summarize_rsf_step.py step_*_W1.0_ov2.0_vs0.5

Two parallel 24 km in-plane segments (100 m elements, velocity-weakening
except for the margins), step width W in km (positive W puts the second
segment at +y, which is the dilational side for interact's left-lateral
positive slip), overlap and margin in km, end time in years, mode. With 1
km width and 0.5 km margins the quasi-dynamic run gives the second segment
3 h after the first in every cycle; the fully dynamic run gives joint
ruptures and 25 to 50 min delays in alternating cycles (fd_plan.md has the
full table). Two further arguments, the length of the second segment in
km and b - a on its weakening part, make the segments unequal, so that the
receiver's position in its own cycle varies from event to event; the
summary then reports the fraction of source events followed by a receiver
rupture within one day and within 30 days:

    fully_dynamic/stepover/run_step_fd.sh 1.0 2.0 0.5 2500 both 16 0.004

### BP1 by hand

SEAS BP1 (antiplane half plane, 40 km, 50 m):

    python3 - << 'EOF'
    # geom_bp1.in / rsf_bp1.dat / ic_bp1.in as in fully_dynamic/proto/bp1.py
    EOF
    rsf_solve -geom_file geom_bp1.in -rsf_file rsf_bp1.dat -rsf_ic_file ic_bp1.in \
       -dc 0.008 -sigma_init 50e6 -v0 1e-6 -f0 0.6 -vpl 1e-9 -shear_modulus 3.204e10 \
       -s_wave_speed 3464 -rtol 1e-6 -stop_time_yr 520 -track_events 1 -vel_event 1e-3 \
       -fd_mode 1 -fd_lmax 6000 -fd_stations 49,149,249

gives events at 196.36, 301.69 and 420.48 yr (QD: 196.36, 271.96, 349.77,
...), with per-event mean slips 1.561, 1.303 and 1.461 m.

## 5. References

Ando, R., Kame, N., Yamashita, T. (2007), Earth Planets Space 59, 173.
Andrews, D. J. (1976b), J. Geophys. Res. 81, 5679.
Dunham, E. M. (2007), J. Geophys. Res. 112, B07302.
Erickson, B. A. et al. (2020, 2023), Seismol. Res. Lett. 91, 874; Bull.
Seismol. Soc. Am. 113, 499.
Harris, R. A., Day, S. M. (1993), J. Geophys. Res. 98, 4461.
Lapusta, N., Rice, J. R., Ben-Zion, Y., Zheng, G. (2000), J. Geophys. Res.
105, 23765.
Tada, T., Madariaga, R. (2001), Int. J. Numer. Meth. Engng. 50, 227.

## Slip direction and normal-stress floor (2026-11-18)

The dynamic phases solve rate-and-state friction for slip in both directions, as the QD solver
does (an element's rate has the sign of its stress with the element at rest). With
`-calc_sigma_dot 1`, the normal stress does not decrease below `-sigma_floor` (default 1 MPa,
0 switches it off) in either solver; opening is not modelled. An element that is below the floor
when a phase starts keeps that value as its floor (the floor stops a decrease and raises nothing,
as in the QD solver. One difference: what the floor has held up is remembered within a dynamic phase, so the stress stays at the floor until the elastic value is back above it, while the QD solver forgets it and the stress rises at
once; the log gives the largest amount per phase; until 2026-12-24 a dynamic phase set it to the floor). Since 2026-12-24 the
floor also applies in the friction solve, not only to the stored value: before, that solve could
see a tensile normal stress and turn the slip rate against the stress. 3-D dynamic phases clip at 0
and do not use `-sigma_floor`. Elements at the floor are counted:
the QD monitor prints a warning when the count grows, each dynamic phase one with its largest
count. See fd_plan.md.

## Reflected tables by Cagniard-de Hoop (2026-11-20; default since 2026-11-22)

The reflected half-plane tables are built in the time domain (fd_hpcdh.c, Cagniard-de Hoop) by
default; `-fd_hp_method dwn` selects the discrete wavenumber tables (fd_hpdwn.c) instead, the earlier
default, kept as the reference. Cagniard-de Hoop samples the response exactly at the lags, including
within wave fronts, which DWN smooths (the half-plane ruptures of run_tests.sh differ by up to 15 mm
between the two); its static part is exact (Crouch and Starfield); its cost grows with entries times
lags rather than with the square of the window. The reflected series are computed for blocks of
receiver rows that take at most a quarter of the physical memory, divided by the ranks on the machine (`-fd_hp_mem` bytes per rank to override);
the tables do not depend on the block size. The `-fd_hpdwn_*` settings apply to the DWN tables
only; `-fd_hpcdh_every 1` evaluates every lag instead of interpolating between anchors after the
last arrival (a check). See fd_plan.md M11.

Until 2026-12-24 the tables lacked the S-P-S head wave, which arrives beyond the critical angle
(horizontal distance above 0.71 of the summed depths for a Poisson solid): single in-plane faults
dipping less than about 55 degrees near the surface, and all pairs of separate faults, with fixed
and with evolving normal stress. Against the exact Laplace transform the reflected stresses were up
to 380 percent off (median 16 to 17 percent between different faults of the Cascadia sections), now
0.07 percent at most. FD runs of such faults from before should be redone; single vertical faults
and antiplane are not affected. `-fd_hpcdh_nohead 1` gives the old tables (a check).

## Normal stress in the friction solve (2026-12-24)

With `-calc_sigma_dot 1` the 2-D dynamic phases repeat the friction solve of a step until its normal
stress agrees with its slip rates to 1e-4, at most `-fd_sig_maxit` times (default 12); `1` is the
behavior before, one solve behind. The log gives the solves per step and the largest mismatch left.
Validation of the 2-D code, path by path: fully_dynamic/docs/fd_2d_validation_matrix.md.

## Window of the half-plane tables (2026-12-20)

Two errors of the dense in-plane tables made the fully dynamic events in a half plane too small
(BP3-FD at 90 degrees: 27 to 31 percent less slip than sem2dpack at every depth, peak slip rates
6 against 17 m/s); both came from truncating each entry's window where its increments fall below
`-fd_tol` times its static envelope:

1. The envelope is that of the direct (full-plane) part, proportional to 1/r^2. For two elements
   close together but deep below the surface, the reflected part is smaller by about
   (r / r_image)^2, so the window ended before the reflected arrival and dropped it, together with
   the increments -k dt that hold the reflected static part back until then. The reflected part is
   now judged against its own envelope (the image distance), the direct part is computed at least
   as far, and the entry is compressed to the smaller envelope. This alone was the difference between
   arrival at the surface after 29 s and after 6.4 s in a single half-plane rupture at -fd_tol 1e-2.
2. In 2-D the increments decay algebraically, so the sum of the dropped lags is not small even when
   each is below the tolerance; while slip continues slowly (afterslip in a phase that lasts 1000 s
   and more) the dropped sum acts as a damping. `-fd_tail 1` (the default) adds it to the last kept
   lag; the large-time series of the direct part makes the sum to infinity one evaluation.

With both, BP3-FD at 90 degrees, 100 m: first-event slip within 1.2 to 3.8 percent of sem2dpack at
0 to 15 km down dip (50 m: 0.7 to 1.4 percent; slip over the same interval on both sides) (before: 27 to 35 percent low), time between the first two events 91.7 yr
against 91.5 / 91.9 yr (one- and two-sided sem2dpack; before: 100.0 yr). A single rupture on a
vertical fault from the surface agrees with sem2dpack to 0.5 percent in final slip with full windows
and to 2 percent at -fd_tol 1e-2 (fully_dynamic/benchmarks/sem2dpack_rupture). The whole plane and
the antiplane mode were not affected (TPV205-2D, BP1-FD); the Toeplitz tables of parallel straight
segments have no tail treatment yet (BP3 in a whole plane: first event identical at -fd_tol 1e-2 and
1e-4, second event 3 percent). Results of in-plane half-plane runs before 2026-12-20 (Cascadia
sections, BP3-FD, orientation study) should be redone.

## Settings that were environment variables (2026-12-06)

All settings of the fully dynamic code are now `rsf_solve` options (listed by `rsf_solve -h`); the
code reads no environment variables any more. The former names
map as follows: FD_HP_METHOD -> `-fd_hp_method cdh|dwn`, FD_HP_MEM -> `-fd_hp_mem`,
FD_HPCDH_EVERY -> `-fd_hpcdh_every`, FD_HPDWN_Q, _WIN, _EVA, _WIT, _MEM -> `-fd_hpdwn_q`, `-fd_hpdwn_win`,
`-fd_hpdwn_eva`, `-fd_hpdwn_wit`, `-fd_hpdwn_mem`, FD_HPDWN_VERBOSE -> `-fd_verbose 1`,
FD_CT_OFF -> `-fd_ctol 0`, FD_CT_EXPLICIT -> `-fd_ct_explicit`, FD_FORCE_DENSE -> `-fd_force_dense 1`,
FD_POLY_FULL -> `-fd_poly_full 1`, FD_NO_POLY -> `-fd_no_poly`, FD_MPI_ALLROWS -> `-fd_mpi_allrows`,
FD_REORDER -> `-fd_reorder`, FD_PROFILE -> `-fd_profile 1`, FD_DEBUG -> `-fd_debug`,
FD_DEBUG_REENTRY -> `-fd_debug_reentry`, FD_FORCE_MSURF -> `-fd_force_msurf`, FD_SURF_BAND ->
`-fd_surf_trim` (renamed, since `-fd_surface_band` exists), RSF_DEBUG_DOMAIN -> `-rsf_debug_domain`.
Removed as obsolete: FD_COARSE_OFF (`-fd_coarse 0` already switches the coarse history off),
FD_HPDWN_ZGEMM (the BLAS product path of the DWN tables), FD_HPDWN_LFULL and FD_HPDWN_HFRAC (DWN
period and wavenumber experiments). 3-D: FD3D_NK -> `-fd3d_nk`, FD3D_KDAMP -> `-fd3d_kdamp`,
FD3D_NO_ACTIVE -> `-fd3d_active 0`, FD3D_DP, FD3D_DP_TOL -> `-fd3d_dp`, `-fd3d_dp_tol`, FD3D_CORNERS ->
`-fd3d_corners`, FD_STRIPS_SOLVER and FD_STRIPS_GMRES -> `-fd_strips_solver lu|circ|bj`,
FD_STRIPS_NOTRIM -> `-fd_strips_trim 0`, FD_SURF_JACOBI -> `-fd_surf_jacobi 1`, FD_SURF_NOAA ->
`-fd_surf_aa 0`, FD_MSURF_CUT, FD_MSURF_TAPER -> `-fd_msurf_cut`, `-fd_msurf_taper`, FD3D_DUMP ->
`-fd3d_dump <file>`, FD3D_DEBUG, FD_DEBUG_ITERS, FD_STRIPS_DIAG, FD3D_DP_DIAG -> `-fd3d_debug 1`,
`-fd_debug_iters 1`, `-fd_strips_diag 1`, `-fd3d_dp_diag 1`. The test drivers (fd_dynamic, fd3d_test,
test_fd_*) take the same settings, and their own case switches, as `-name value` pairs on their
command lines (e.g. `fd3d_test tpv14 500 14 12 -fd3d_tpv14_stations 0:2000:0,1:2000:0`,
`fd_dynamic hd 500 100 8 -fd_nl 1`).
