# 2-D antiplane fault: history of the work up to 2026-12-26

Older notes, superseded by ../README.md and ../report/report.md where they differ. Scripts and figures named here without a
path are in this directory (exploration of November 2026), in ../runs or in the parent directory.

The strike_slip_networks runs are 2.5-D (one-cell-deep strips, in-plane
mode II slip along strike). The two published parameter studies of
single-fault complexity used here as references are 1-D faults in 2-D
antiplane (mode III) geometry, so this folder sets up rsf_solve's 2-D
antiplane elements (as in ../../visco_elastic/anti_plane_cycles) to
reproduce them directly before comparing with the 2.5-D results
(../single_fault_regimes).

- `gen_antiplane.py model X [--law aging|slip] [--cpl n] [--vs_W f]
  [--depth_W d] [--out dir]` writes geom.in, rsf.dat, ic.in, run.opts
  and params.txt:
  - `wuchen`: Wu & Chen (2014) model A, uniform fault of length W, a
    0.008, b 0.016, dc 0.1 mm, sigma 50 MPa, G 30 GPa, cs 3464 m/s, f0
    0.6, v0 = vpl = 0.035 m/yr, loaded by the steady slip around the
    fault (backslip at vpl on the fault cells); their whole space is
    approximated by burying the fault 50 W below the free surface.
    X = W/hc, hc = (2/pi) G dc/((b-a) sigma) = 4.77 m; their regime
    boundaries W/h* = 1.2, 5.5, 33, 105 are W/hc = 2.4, 11, 66, 210 at
    b/a = 2.
  - `cattania`: Cattania (2019), vertical fault from the free surface,
    velocity weakening to depth W (a - b = -0.005), velocity
    strengthening below (a - b = +0.005) to depth 2 W, b 0.02, sigma 50
    MPa, dc 0.1 mm, loaded by creep from below (backslip at vpl).
    X = W/L_inf, L_inf = b G dc/(pi (b-a)^2 sigma). The paper does not
    state G, cs, vpl or the extent of the creeping region; here G 30
    GPa, cs 3464 m/s, vpl = v0 = 1e-9 m/s and a creeping region of W.
  - `--law slip` uses the slip law with otherwise identical parameters.
  - initial state: steady state at the plate rate with 0.1 percent random
    perturbations of the slip rate.
- `run_antiplane model X law ncycles [rundir] [extra rsf_solve options]`
  runs one case (rtol 1e-5, 3bs, catalog at 1e-3 m/s, all-cell series at every 16th dense step; the runs reported below used every 4th, which made the W/hc 63 series 3 GB)
  for ncycles times a rough recurrence estimate; `CPL=n` sets the cells
  per L_b = G dc/(b sigma).
- `run_antiplane_sweep [rundir] [ncycles] [laws]`: Wu & Chen W/hc 3,
  8.6, 20, 31.5, 63 (cells L_b/8, i.e. hc/10 as in their study) and 120
  (L_b/4); Cattania W/L_inf 3.2, 6.5, 13 and 26 (L_b/4); completed runs
  are skipped, so the sweep can be restarted.
- `plot_antiplane.py [rundir]` writes antiplane_bifurcation.png
  (interevent times / mean and rupture lengths / W against X),
  antiplane_nucleation.png (nucleation position along the fault, which
  separates Wu & Chen's centre- and side-origin regimes),
  antiplane_summary.png, antiplane_spacetime.png and
  antiplane_summary.txt. Events starting within one hour of the end of
  the previous one are merged (60 s in the first version, which left
  brief threshold crossings about a minute before some slip-law events
  as separate events), and the first quarter of each run is
  discarded.

## Results so far (2026-11-09, 40 recurrence estimates per run, single runs)

Completed: Wu & Chen aging at W/hc 3 to 63, slip law at W/hc 3 to 31.5;
Cattania aging at W/L_inf 3.2 to 13, slip law at 3.2 and 6.5. Not
finished: Wu & Chen slip law at 63, W/hc 120, Cattania slip law at 13,
W/L_inf 26.

Wu & Chen (2014) model A, aging law:

| W/hc | this model | Wu & Chen |
|---|---|---|
| 3, 8.6 | periodic full ruptures nucleating at the centre | periodic, centre origin (W/hc 2.4 to 11) |
| 20 | periodic full ruptures nucleating near the ends | periodic, side origin (W/hc 11 to 66) |
| 31.5 | full ruptures every 5.2 events with partial ruptures of 0.2 to 0.5 W between them, irregular (CV 0.78) | side origin; partial ruptures (narrow distribution) only above W/hc of about 66 |
| 63 | a periodic three-event cycle (full rupture plus two of about 0.12 W) | narrow event distribution |

The centre-to-side transition is reproduced. Partial ruptures appear
already at W/hc 31.5 here, below the boundary of about 66 in Wu & Chen;
whether this comes from the buried half-space standing in for their
whole space, the catalog threshold, the initial state or the run
length has not been tested.

Wu & Chen model A, slip law: periodic full ruptures at W/hc 3, 8.6 and
20. Nucleation is central at 3 and 8.6 and at 0.27 W at 20, between the
centre and the end position of the aging law at the same W/hc (0.15 W),
i.e. the move of the nucleation towards the ends is delayed with the
slip law (antiplane_nucleation.png; the f_cent column of the table counts
positions within 0.25 W of the centre and so lists 0.27 W as central).
At W/hc 31.5 the slip law gives periodic full ruptures nucleating near
the end (0.86 W), where the aging law already has irregular partial
ruptures. Both transitions (centre to side origin, and onset of partial
ruptures) thus occur at larger W/hc with the slip law, as in the 2.5-D
runs (../single_fault_regimes).

Cattania setup, slip law: periodic full ruptures at W/L_inf 3.2 and 6.5,
as with the aging law. The slip-law catalogs again contain many short
bursts right after large events (247 and 688 catalog entries, merged
into 14 and 22 events).

Cattania (2019), aging law:

| W/L_inf | this model | Cattania |
|---|---|---|
| 3.2 | periodic full ruptures | periodic full ruptures (their Fig. 1a) |
| 6.5 | periodic full ruptures | onset of partial ruptures at W/L_inf 5 +- 2 |
| 13 | two ruptures per cycle: a full one and one of 0.38 W, alternating intervals (0.62 and 1.38 times the mean) | two ruptures per cycle (their Fig. 1b, d) |

Their estimate is 0.45 (W/L_inf)^1/2 = 1.6 events per cycle at 13, and
they found two in their simulations, as here. Positions along this fault
run from the free surface (0) to the bottom of the velocity-weakening
part (1); at W/L_inf 3.2 the nucleation zone is a large fraction of the
fault, so the position is only loosely defined.

## Parameter-space maps (`run_parameter_maps`, `plot_parameter_maps.py`)

`run_parameter_maps [rundir] [laws] [ncycles] [maxcells]` scans the Wu &
Chen setup over W/hc = 2, 5, 11, 22, 45, 90 and b/a = 1.33, 2, 3 (a
varied at fixed b), and the Cattania setup over W/L_inf = 2, 4, 8, 16,
32 and a/b = 0.5, 0.625, 0.75, 0.875, for each state evolution law
(aging, slip, PRZ selectable), cells L_b/4, 30 recurrence estimates per
run; cases needing more than maxcells cells are skipped and completed
runs are skipped on restart. `plot_parameter_maps.py` classifies each
run as stable, slow, periodic with central or side nucleation, or with
partial ruptures of a narrow or wide size distribution, and draws
parameter_map_wuchen.png in the layout of Wu & Chen's regime figure
(with their boundaries W/h* = 0.6, 1.2, 5.5, 33, 105, h* = hc/(1 - a/b))
and parameter_map_cattania.png in the layout of Cattania's Figure 2a
(events per full-rupture cycle by colour); the numbers are in
parameter_maps.txt.

`compare_papers.py [rundir]` makes the comparison quantitative:
for the Wu & Chen setup it predicts each run's regime from their
boundaries and counts agreement (runs within 10 percent of a boundary
match either neighbouring regime), and gives per b/a the W/h* interval
of each transition between neighbouring grid points; for the Cattania
setup it gives the ratio of events per full-rupture cycle to their
estimate 0.45 (W/L_inf)^1/2 and the W/L_inf interval of the onset of
partial ruptures. It writes comparison.txt, comparison_wuchen.png and
comparison_cattania.png. plot_antiplane.py caches the events of each run
in events.npz, so that the large series files can be deleted once a run
has been analysed.

### Results (2026-11-09/10, aging and slip law; single runs)

Runs: Wu & Chen setup W/hc 2 to 45 at b/a 1.33, 2, 3 and W/hc 90 at
b/a 2 (aging; W/hc 90 at b/a 3 and with the slip law were not finished);
Cattania setup W/L_inf 2 to 32 at a/b 0.5 and 0.625, 2 to 16 at 0.75,
2 and 4 at 0.875 (the slip-law run at a/b 0.75, W/L_inf 16 was stopped
at 13.6 of 38.7 yr because of cost). PRZ runs are not included yet.

Wu & Chen (2014) setup, regime predicted by their boundaries:

| law | runs in the predicted regime |
|---|---|
| aging | 10 of 16 |
| slip | 13 of 15 |

Transition intervals in W/h* (their values 1.2, 5.5, 33):

| b/a | law | events become seismic | nucleation moves to the ends | partial ruptures begin |
|---|---|---|---|---|
| 1.33 | aging | 0.5 to 1.2 | 2.8 to 5.5 | 5.5 to 11 |
| 1.33 | slip | 0.5 to 1.2 | 2.8 to 5.5 | not up to 11 |
| 2 | aging | 1 to 2.5 | 5.5 to 11 | 11 to 22 |
| 2 | slip | at or below 1 | 5.5 to 11 | not up to 22 |
| 3 | aging | at or below 1.3 | 3.3 to 7.3 | 7.3 to 15 |
| 3 | slip | at or below 1.3 | 3.3 to 7.3 | not up to 30 |

With the aging law the first two transitions agree with Wu & Chen within
the grid resolution at all three b/a, and partial ruptures begin a
factor of 2 to 5 below their W/h* = 33; a wide size distribution
appears at W/h* 30 (b/a 3) and 45 (b/a 2), below their 105. In W/hc
the onset of partial ruptures lies between about 20 and 45 at all three
b/a, i.e. it does not follow a constant W/h* as their boundary does
(the grid is coarse). Possible reasons for the earlier onset, none
tested: the catalog counts all events above 1 mm/s while their
classification may consider only larger ones, the buried half space
standing in for their whole space, and the run length (30 recurrence
estimates). Cell size is not the reason in the range tested: at b/a 2 and
W/hc 31.5, 42 and 63, partial ruptures occur with cells of hc/10, hc/20 and
hc/50 alike (the sequence at W/hc 31.5 with hc/20 is less regular than with
the other two). Wu & Chen report hc/50 to be needed at W/hc about 50 and
hc/100 at about 100; hc/100 was not run here.

With the slip law, events become seismic at a smaller W/h* (b/a 2:
events at W/h* 1, where the aging law has slow events, consistent with
its smaller nucleation size), the nucleation moves to the ends at the
same W/h*, and no partial ruptures occurred up to the largest W/h* run
(30 at b/a 3), i.e. at least a factor 2 to 4 later than with the aging
law.

Cattania (2019) setup:

| a/b | law | events per cycle / their estimate (W/L_inf 8, 16, 32) | onset of partial ruptures |
|---|---|---|---|
| 0.5 | aging | 0.79, 0.90, 0.79 | W/L_inf 8 to 16 |
| 0.625 | aging | 0.79, 1.11, 0.81 | 8 to 16 |
| 0.75 | aging | 1.03, 1.16 | 4 to 8 |
| 0.5 | slip | 0.79, 0.56, 0.39 | not up to 32 |
| 0.625 | slip | 0.79, 0.56, 0.39 | not up to 32 |
| 0.75 | slip | 0.79, 0.60 | not up to 16 |

(their onset: 5 +- 2; a ratio of 0.79 at W/L_inf 8 means one event per
cycle where their estimate is 1.27.) With the aging law their estimate
matches the number of events per cycle to about 20 percent where
partial ruptures occur, and their onset at a/b 0.75; at a/b 0.5 and 0.625
the onset lies between W/L_inf 8 and 16, later than their 5 +- 2. With
the slip law no partial ruptures occurred up to W/L_inf 32.

In both setups the slip law therefore leaves the onset of seismic
behaviour and the move of nucleation to the ends nearly where the
aging law has them (or earlier), but delays partial ruptures by at least
a factor of 2 in fault size, consistent with the 2.5-D strips
(../single_fault_regimes). The slip-law runs at a/b >= 0.75 are
expensive (up to 20 min each on one core).

Wu & Chen setup, aging law, against their map:

- the slow-event region (no catalog event, slip rate well above the
  plate rate) at W/hc 2 for b/a 1.33 and 2 and periodic events at b/a 3
  fall where their boundaries put them (at b/a 1.33 their stable region
  begins; the run there had maximum slip rates of about 10 vpl);
- the change from central to side nucleation follows their W/h* = 5.5
  curve at all three b/a (centre at W/hc 11 for b/a 1.33 and 2, side at
  11 for b/a 3, side at 22 for all);
- partial ruptures (narrow distribution) appear at W/hc 22 for b/a 3,
  i.e. W/h* of about 15, well before their W/h* = 33 curve, as in the
  single-parameter scan at b/a 2.

Slip law, same setup: seismic events already at W/hc 2 for b/a 2, where
the aging law gives only slow events (consistent with the smaller
nucleation size of the slip law, Ampuero & Rubin 2008); the centre-side
change at the same places as with the aging law; and periodic full
ruptures at W/hc 22 for b/a 3, where the aging law has partial ruptures.
The slip law thus makes small faults seismic earlier but delays partial
ruptures.

Cattania setup: at W/L_inf 2 and 4 all runs with both laws give periodic
full ruptures. With the slip law at a/b 0.75 the catalog listed a
one-cell threshold crossing about 60 s before each large event; with
the one-hour merging these are part of the large events.

## Cattania setup for the aging, slip and two-state slip laws

`gen_antiplane.py --law two` uses two state variables with the slip law:
b1 + b2 = b, b2/b1 = 0.84, dc2 = dc1/0.048 (the ratios of Gu et al. 1984
and Becker 2000), and dc1 such that the critical stiffness of the
two-state spring slider equals the one-state (b - a) sigma/dc, so that
W/L_inf refers to the same linear-stability length as for one state
variable (a choice, not an established equivalence). Cells are
G dc2/(b2 sigma)/32, which does not resolve the first variable's
G dc1/(b1 sigma); in the 2.5-D check this kept the character of the
sequences but changed recurrence by about 5 percent.

`run_cattania_space.py [rundir] [maxcells] [ncycles] [laws] [--series]` runs the
Cattania setup at W/L_inf = 2, 3, 4, 6, 8, 11, 16, 23, 32, 45, 64 and
a/b = 0.5, 0.625, 0.75 for the aging, slip and two-state laws in order of
estimated cost, skipping runs above maxcells cells (default 800) and
completed runs; the all-cell series is left out unless `--series` is
given, since these statistics need only the catalog and monitor (run
directories then stay at a few hundred kB instead of up to a GB).
`run_antiplane` takes the same choice as an eighth argument (1, the
default, writes the series; 0 leaves it out). Without the series the
nucleation point of events is not known, so plot_parameter_maps.py
labels such periodic runs "periodic" instead of centre or side, and
compare_papers.py counts them as matching either. `plot_cattania_space.py [rundir]` draws
cattania_space.png in the layout of Cattania's figures (W/L_inf-a/b map
coloured by events per full-rupture cycle, events per cycle against
0.45 (W/L_inf)^1/2, CV of interevent times, rupture-length survival
functions) and writes cattania_space.txt.

Results (2026-11-11; single runs, 30 recurrence estimates each, cells
up to 1500, run on a separate machine; cattania_space.txt and .png):
W/L_inf up to 64 at a/b 0.5 and 0.625 and 32 at 0.75 for the aging and
slip laws; two-state runs up to 64, 23 and 11.

| a/b | law | partial ruptures from W/L_inf | events per full-rupture cycle at W/L_inf 16, 32, 64 | CV at 16, 32, 64 |
|---|---|---|---|---|
| 0.5 | aging | 16 (11: all full, CV 0.18) | 1.62, 2.00, 1.97 | 0.27, 0.53, 0.48 |
| 0.625 | aging | 11 | 2.00, 2.06, 2.95 | 0.35, 0.45, 0.60 |
| 0.75 | aging | 8 | 2.08, 2.00, - | 0.45, 0.61, - |
| 0.5 | slip | none up to 64 | 1, 1, 1 | 0, 0, 0 |
| 0.625 | slip | none up to 64 | 1, 1, 1 | 0, 0.15, 0 |
| 0.75 | slip | none up to 32 | 1, 1, - | 0.16, 0, - |
| 0.5 | two-state | none up to 64 | 1, 1, 1 | 0, 0, 0.06 |
| 0.625 | two-state | none up to 23 | 1 (16) | 0.09 (16) |
| 0.75 | two-state | none up to 11 | 1 (11) | 0.12 (11) |

- Aging law: the onset of partial ruptures moves from W/L_inf 6 to 8 at
  a/b 0.75 to 11 to 16 at a/b 0.5, against a single band of 5 +- 2 in
  Cattania's figure. Above the onset the number of events per cycle
  grows in steps: it stays at about 2 from W/L_inf 16 to 64 at a/b 0.5
  and reaches 3 (2.95) only at 64 for a/b 0.625, whereas their estimate
  0.45 (W/L_inf)^1/2 grows to 3.6, so the ratio falls from about 1 near
  the onset to 0.55 at W/L_inf 64. CV grows to 0.4 to 0.6 for W/L_inf
  23 to 64 (they report up to 1.5 at W/L_inf 415, outside this range).
- Slip law: no partial ruptures anywhere up to W/L_inf 64 (32 at a/b
  0.75); all events are full ruptures, and the few runs with CV 0.15 to
  0.16 have irregular timing between full ruptures. (An earlier entry
  here of 1.08 events per cycle at a/b 0.75, W/L_inf 16 came from a run
  stopped at a third of its length; the complete run has 1.00.) The
  number of events per run is similar to the aging law's total number
  of events (partial plus full; e.g. 66 against 57 at a/b 0.5, W/L_inf
  64), i.e. events start about as often as with the aging law, but each
  one breaks the whole fault. In Cattania's terms the slip needed for a
  full rupture stays below the slip needed to nucleate an event; they
  noted that the slip law's smaller fracture energy would favour full
  ruptures, and here that effect wins over the whole range. Their
  W/L_inf uses the aging-law nucleation length; the slip law nucleates
  at smaller sizes (Ampuero & Rubin 2008), so measured in its own
  nucleation length these faults are larger still.
- Two state variables (slip law): no partial ruptures up to W/L_inf 64
  (a/b 0.5), like the one-state slip law, with CV up to 0.12 and fewer
  events per run than the one-state slip law at the same W/L_inf (51
  against 66 at a/b 0.5, 64).

## Slip budget at the loading point (`slip_budget.py`)

Cattania's argument is a slip budget: an event nucleates once the
creeping region has slipped S_n since the previous one, and the whole
fault breaks once it has slipped S_full since the last full rupture, so
alpha = S_full/S_n events per cycle. run_antiplane now always writes
station time series (`stations.in` from gen_antiplane.py; for the
Cattania setup the first creeping cell below the velocity-weakening
part, `load`, plus the deepest velocity-weakening cell and the top cell;
written at every step above 1e-3 m/s and every 1/500 of the recurrence
estimate otherwise, about 15 MB for the slip-law runs). `slip_budget.py
[rundir]` reads the slip at `load` at the onset of each (merged) event
and reports, after the first quarter of each run, the median slip from a
full rupture to the next event (S_1, the first nucleation after a full
rupture), between full ruptures (S_full) and between any two events
(S_ev), in units of s* = pi (b-a) sigma L_inf / G (a scale, not their
estimate). It writes slip_budget.txt and slip_budget.png.

Test runs (a/b 0.5, W/L_inf 16 and 32, no series, 30 recurrence
estimates):

| law | W/L_inf | events per full rupture | S_1/s* | S_full/s* |
|---|---|---|---|---|
| aging | 16 | 1.62 | 137 | 172 |
| aging | 32 | 2.00 | 209 | 288 |
| slip | 16 | 1 | 104 | 104 |
| slip | 32 | 1 | 105 | 105 |
| two-state | 16 | 1 | 167 | 167 |
| two-state | 32 | 1 | 165 | 165 |

- With the slip law every event is a full rupture and the slip between
  events is the same at W/L_inf 16 and 32 (104 and 105 s*): events
  start whenever the loading point has slipped a fixed amount, as
  Cattania's S_n, and each one breaks the whole fault, i.e. S_full is at
  most S_n over this range. The same holds for two state variables, at
  a larger, again W-independent, slip (166 s*).
- With the aging law S_full grows with W (172 to 288 s*, a factor 1.67
  for a doubling of W, against 1.41 for their S_full proportional to W^1/2
  at constant fracture toughness), and so does S_1 (137 to 209 s*),
  i.e. here the first event after a full rupture does not come after a
  W-independent slip; the second event of a cycle follows after less
  slip (alpha = 2 at W/L_inf 32 with S_full/S_1 = 1.38), as expected
  when afterslip and the stress left by the partial rupture bring the
  next one forward (their discussion of partial ruptures modifying the
  stress field).
- If S_full scales as K_c W^1/2 (their eq. 3), the slip-law runs need a
  fracture toughness at least a factor 288/105 = 2.7 smaller than the
  aging-law runs at W/L_inf 32 to stay at one event per cycle, i.e. a
  fracture energy at least about 7 times smaller; this is an inference
  from their scaling, not a measurement of the fracture energy.

## Resolution check and slip budget at W/L_inf 64 (2026-11-13)

Runs at twice the cell density (L_b/8, `run_antiplane cattania X law 30
8 0.5 ...`, run on a separate machine; aging W/L_inf 16, slip W/L_inf 16
and 64, a/b 0.5) against the L_b/4 runs:

| law | W/L_inf | cells | events (full) | events per cycle | CV | S_1/s* | S_full/s* |
|---|---|---|---|---|---|---|---|
| aging | 16 | L_b/4 | 21 (13) | 1.62 | 0.273 | 137.0 | 172.2 |
| aging | 16 | L_b/8 | 21 (13) | 1.62 | 0.278 | 137.7 | 172.9 |
| slip | 16 | L_b/4 | 22 (22) | 1 | 0 | 104.1 | 104.1 |
| slip | 16 | L_b/8 | 22 (22) | 1 | 0 | 103.7 | 103.7 |
| slip | 64 | L_b/4 | 66 (66) | 1 | 0 | - | - |
| slip | 64 | L_b/8 | 66 (66) | 1 | 0 | 137.5 | 137.5 |

(the L_b/4 run at W/L_inf 64 was made before station output was added,
so it has no slip budget.) Doubling the cell density changes the event
counts, the events per cycle and the slip budget by less than 1 percent,
and the slip law stays at one full rupture per event at W/L_inf 64, so
these results are not an effect of the cell size.

At W/L_inf 64 the slip at the loading point between slip-law events is
137.5 s*, larger than the 104 to 105 s* at W/L_inf 16 and 32. The
monitor shows no slip-rate transients above 1e-6 m/s between events (the
maximum stays near 1e-9 m/s outside the first 10 and last 2 percent of
each interval), so this is not a series of failed nucleations. The slip
measured between onsets includes the afterslip of the preceding event,
which grows with the size of that event, so this part of the budget is
not W-independent; separating afterslip from interseismic creep at the
loading point would be needed to compare with Cattania's S_n directly.

## W/L_inf 128 and 100-cycle runs (2026-11-16)

Runs made on a separate machine (a/b 0.5 unless noted, L_b/4, no series):

| law | W/L_inf | cycles | events (full) | events per full-rupture cycle | Cattania estimate | CV |
|---|---|---|---|---|---|---|
| aging | 32 | 30 | 32 (16) | 2.00 | 2.55 | 0.529 |
| aging | 32 | 100 | 106 (53) | 2.00 | 2.55 | 0.517 |
| aging, a/b 0.625 | 64 | 30 | 59 (20) | 2.95 | 3.60 | 0.600 |
| aging, a/b 0.625 | 64 | 100 | 198 (66) | 3.00 | 3.60 | 0.585 |
| aging | 128 | 30 | 90 (30) | 3.00 | 5.09 | 0.770 |
| slip | 128 | 30 | 114 (114) | 1 | 5.09 | 0.000 |

- The 100-cycle runs reproduce the 30-cycle values (2.00 and 3.00 events
  per cycle against 2.00 and 2.95; CV within 0.02), so the plateaus are
  not a short-run effect.
- With the aging law the number of events per cycle reaches 3 at
  W/L_inf 64 (a/b 0.625) and 128 (a/b 0.5), against 5.1 from Cattania's
  estimate at 128; the steps of one event per cycle need roughly a
  factor 4 in W/L_inf here (2 from about 16, 3 from about 64 to 128),
  while 0.45 (W/L_inf)^1/2 gains one event per factor of about 2.
- With the slip law all 114 events at W/L_inf 128 are full ruptures,
  every 1.02 yr (CV 0.000).

Slip budget at the loading point (in s* = pi (b-a) sigma L_inf / G; the
slip-law station file was thinned to every 10th line for transfer):

| law | W/L_inf | S_ev (any two events) | S_1 (full rupture to next event) | S_full (between full ruptures) |
|---|---|---|---|---|
| aging | 16 | 104 | 137 | 172 |
| aging | 32 | 209 | 209 | 288 |
| aging | 128 | 101 | 410 | 605 |
| slip | 16 | 104 | 104 | 104 |
| slip | 32 | 105 | 105 | 105 |
| slip | 64 | 138 | 138 | 138 |
| slip | 128 | 161 | 161 | 161 |

- Aging law: S_full grows with W, by a factor 2.1 from W/L_inf 32 to 128,
  close to the factor 2 of Cattania's S_full proportional to W^1/2;
  the median slip between any two events at W/L_inf 128 (101 s*) is
  close to the slip-law value at small W (104 s*), as their W-independent
  S_n would have it.
- Slip law: one full rupture per event at all W, with the slip between
  events growing slowly (104 to 161 s* from W/L_inf 16 to 128) and far
  less than the aging law's S_full (161 against 605 s* at 128). If both
  follow their S_full proportional to K_c W^1/2, the slip-law runs need a
  fracture toughness smaller by a factor of at least 3.8 at W/L_inf
  128, a fracture energy smaller by a factor of at least about 14 (an
  inference from their scaling, not a measurement).

Restarts: both W/L_inf 128 runs were restarted from checkpoints. The
catalogs show no repeated or missing events at the restart (merged
intervals of at least 9.6 days for the aging run and a constant 1.02 yr
for the slip run). A monitor line cut off by the interruption, with the
restart marker appended to it, made the monitor unreadable;
plot_antiplane.read_monitor now skips such lines.

I/O: the monitor file of the slip-law run at W/L_inf 128 had 5.8 million
lines (870 MB), because the monitor is triggered by relative state
changes of 1e-4 (-rdx_monitor). run_antiplane now sets -rdx_monitor 0.1;
for the slip-law run at W/L_inf 16 this reduces the monitor from 41 MB
to 85 kB and leaves the event statistics and slip budget unchanged.

## Distributions, full-rupture threshold and creeping-region extent (2026-11-16)

`cattania_checks.py rundir ...` (aging-law runs of the Cattania setup)
writes cattania_checks.txt and cattania_distributions.png: rupture-length
survival functions (their Figure 3a) and normalized interevent-time
densities (their Figure 4a), and the events per full-rupture cycle for
full-rupture thresholds of 0.9, 0.8 and 0.7 W.

- Full-rupture threshold: the events per cycle are the same for 0.9, 0.8
  and 0.7 W in all 13 runs checked (W/L_inf 8 to 128, a/b 0.5 to 0.75).
  The partial ruptures are at most 0.67 W long and the full ones longer
  than W (rupture lengths include the slipping part of the creeping
  region), so the definition of a full rupture is not the reason for
  the difference from Cattania's estimate.
- Rupture lengths: each run has one or two partial-rupture lengths, not
  a distribution. Relative to W they shrink with W/L_inf (about 0.4 to
  0.6 W at W/L_inf 8 to 16, about 0.3 W at 32 to 64, 0.15 and 0.24 W at
  128); in units of L_inf they grow, from about 6 to 8 L_inf at W/L_inf
  16 to 19 to 31 L_inf at 128. The truncated power law with slope -1/2
  that Cattania finds needs many events per cycle (more than 10, at
  W/L_inf of 10^2 to 10^3 in their runs); the runs here reach 3.
- Interevent times: a few discrete values per run (repeating patterns of
  two or three events), with the shortest normalized interval falling
  from about 0.5 to 0.02 between W/L_inf 16 and 128. The Omori-like
  power law at short times in their Figure 4a for W/L_inf 415 is not
  reached.

Creeping-region extent (`run_creep_extent`; their paper does not state
it; the other runs here use W):

| a/b | W/L_inf | creeping region | events (full) | events per cycle | CV |
|---|---|---|---|---|---|
| 0.5 | 32 | 0.5 W | 34 (17) | 2.00 | 0.21 |
| 0.5 | 32 | 1 W | 32 (16) | 2.00 | 0.53 |
| 0.5 | 32 | 3 W | 30 (15) | 2.00 | 0.71 |
| 0.75 | 16 | 1 W | 25 (12) | 2.08 | 0.45 |
| 0.75 | 16 | 3 W | 21 (21) | 1.00 | 0.00 |

- At a/b 0.5 and W/L_inf 32 the extent leaves the number of events per
  cycle unchanged but raises the CV from 0.21 to 0.71, i.e. a larger
  creeping region gives more clustered sequences, in line with
  Cattania's explanation of clustering by afterslip.
- At a/b 0.75 and W/L_inf 16 a creeping region of 3 W removes the partial
  ruptures entirely, so the onset of partial ruptures depends on this
  unstated parameter and moves further from their 5 +- 2 for a deeper
  creeping region. The runs at W/L_inf 6 and 8 with 3 W (in
  run_creep_extent) were not finished in this session. Single runs.

## Cattania's Supporting Information and their own settings (2026-11-16)

Their supporting text S1 gives the setup: Fdra (radiation damping
mu/(2 cs)), aging law, velocity-weakening part of depth W over a
velocity-strengthening part of depth W (W_vs = W, as in gen_antiplane.py),
loaded by slip at Vpl = 1e-9 m/s at the bottom of the velocity-
strengthening part (as the backslip here), sigma 50 MPa, dc 0.1 mm, b =
0.01 or 0.02 with a varied; earthquakes are slip above 0.1 m/s; cells
with min(L_inf, L_b)/dx >= 7.7 (half that resolution in the creeping
part); spin-up removed by inspection. The shear modulus and the wave
speed are not given (L_inf and L_b scale with the shear modulus, so the
dimensionless results should not depend on it). They also report that the
mean number of ruptures per cycle does not change for creeping regions
of 0, 1, 2, 5, 8 and 12 W, and that partial ruptures between 0.65 W and
W should be absent because the stress intensity factor grows with crack
length there (their Fig. S3).

Runs with their event threshold (0.1 m/s, passed as `-vel_event 0.1`
after the eighth argument of run_antiplane) and their resolution criterion
(L_b/8, i.e. min(L_inf, L_b)/dx >= 8 for a/b >= 0.44), against the
L_b/4, 1e-3 m/s runs:

| a/b | W/L_inf | events per cycle, their settings | events per cycle, L_b/4 and 1e-3 m/s | CV, their settings / ours |
|---|---|---|---|---|
| 0.5 | 8 | 1.00 | 1.00 | 0.000 / 0.000 |
| 0.5 | 16 | 1.62 | 1.62 | 0.278 / 0.273 |
| 0.5 | 32 | 2.00 | 2.00 | 0.531 / 0.529 |
| 0.75 | 8 | 1.31 | 1.31 | 0.170 / 0.171 |
| 0.75 | 11 | 1.54 | 1.46 | 0.128 / 0.124 |

The event threshold and the resolution change the events per cycle by
at most 0.08; the partial-rupture lengths measured at 0.1 m/s are
shorter (e.g. 0.20 against 0.57 W at a/b 0.75, W/L_inf 8). All partial
ruptures in these and the earlier runs are at most 0.67 W long,
consistent with their energy-balance argument. Our aging-law values lie
among their simulation points in their Figure 2b for W/L_inf up to 64 and at
the low edge of them at 128 (an overlay on their figure, not included in
the repository); the larger differences reported above were against their
fitted estimate 0.45 (W/L_inf)^1/2, not against their simulations.

Their statement that the creeping-region extent does not change the mean
number of ruptures per cycle agrees with the a/b 0.5, W/L_inf 32 runs
here, but not with the a/b 0.75, W/L_inf 16 runs (2.08 events per cycle
with 1 W, 1.00 with 3 W); that pair lies close to the onset of partial
ruptures and is a single run each, so it may be sensitive to the initial
state, which has not been tested.

Remaining differences from their setup: their Figure 2b combines many a/b
and both values of b, while the runs here use b = 0.02 and a/b 0.5 to
0.75; their results for large W/L_inf (Figures 3 and 4, a/b 0.75 up to
W/L_inf 415) need about 5000 to 17000 cells at their resolution, beyond
the dense single-core runs used here.

## Their settings for the aging, slip and two-state slip laws (2026-11-17)

`run_cattania_si.py [rundir] [maxcells] [ncycles] [laws]` runs the
Cattania setup with the settings of their S1 for all three laws, keeping
everything else the same: events above 0.1 m/s, cells with
min(L_inf, L_b)/dx = 7.7 (`gen_antiplane.py --cmin 7.7`; two state
variables keep G dc2/(b2 sigma)/32), b = 0.02 and 0.01
(`gen_antiplane.py --b`), a/b = 0.3, 0.5, 0.625, 0.75 and W/L_inf = 1 to
32, cost-ordered and restartable. `plot_cattania_si.py [rundir]` draws
cattania_si.png (their Figures 2a, 2b and 4b, one column per law; circles
b = 0.02, diamonds b = 0.01) and writes cattania_si.txt.

At the 0.1 m/s threshold the length above the threshold of a system-size
event can be shorter than W (0.75 W for b = 0.01, a/b 0.75, W/L_inf 8),
so a full rupture is now at least 0.9 W or 0.9 times the longest event
of the run if none reaches W (plot_antiplane.stats); results of runs
whose longest events exceed W are unchanged.

Results (2026-11-17, all 130 runs up to 1300 cells, run on a separate
machine; W/L_inf up to 32 except a/b 0.75 with the aging and slip laws
and a/b 0.625 and 0.75 with two state variables, which exceed 1300 cells
at the largest W/L_inf):

W/L_inf interval in which partial ruptures begin (between neighbouring
grid points; "none" up to the largest W/L_inf run):

| a/b | aging, b 0.02 | aging, b 0.01 | slip, b 0.02 / 0.01 | two-state, b 0.02 / 0.01 |
|---|---|---|---|---|
| 0.3 | 16 to 32 | 16 to 32 | none to 32 / 32 | none to 32 / 32 |
| 0.5 | 8 to 16 | 8 to 16 | none to 32 / 32 | none to 32 / 32 |
| 0.625 | 8 to 16 | 8 to 16 | none to 16 / 32 | none to 8 / 8 |
| 0.75 | 4 to 8 | 8 to 16 | none to 16 / 16 | none to 8 / 8 |

- Aging law: no events at W/L_inf 1 for any a/b and b (as in their Figure
  2a), periodic full ruptures from W/L_inf 2, and about 2 events per
  full-rupture cycle at W/L_inf 32 for all a/b and both b (1.94 to 2.06),
  inside the range of their simulations (their Figure 2b has 2 events per
  cycle from about 8 to 100). The onset of partial ruptures moves to
  larger W/L_inf as a/b decreases (4 to 8 at a/b 0.75, b 0.02, to 16 to
  32 at a/b 0.3); b changes it only at a/b 0.75 (8 to 16 with b 0.01).
  CV at W/L_inf 32 is 0.18 to 0.70.
- Slip law: no partial ruptures in any of the 45 runs, up to W/L_inf 32;
  seismic events already at W/L_inf 1 for a/b >= 0.5 (b 0.02) and >=
  0.625 (b 0.01), where the aging law has none; CV up to 0.17, from
  irregular timing of full ruptures.
- Two state variables (slip law): no partial ruptures in any of the 40
  runs, up to W/L_inf 32 at a/b 0.3 and 0.5 and 8 at 0.625 and 0.75;
  seismic at W/L_inf 1 for a/b >= 0.625; CV up to 0.11.

With everything else as in Cattania's S1, the slip laws (one or two
state variables) therefore shift the onset of seismic events to smaller
W/L_inf and remove partial ruptures over the whole range tested, which
for the aging law covers the onset of partial ruptures at every a/b and
b.

## Extending the slip-law parameter space (`run_slip_space.py`, `plot_slip_space.py`)

`run_slip_space.py` runs the Cattania setup with their S1 settings (as
run_cattania_si.py) over any combination of laws, b, a/b, W/L_inf and,
for two state variables, the ratios dc1/dc2 (`--rho`, default 0.048) and
b2/b1 (`--b2b1`, default 0.84; both also new options of gen_antiplane.py),
cost-ordered and restartable, optionally with MPI (`--np`; a 2-rank run
reproduced the serial catalog exactly). `plot_slip_space.py` plots, per
a/b, the events per full-rupture cycle, the CV of the interevent times
and the number of distinct rupture lengths against W/L_inf for every law
variant found, and writes slip_space.txt.

Directions not covered so far, where the slip law might become more
complex: smaller a/b (where L_inf < L_b, so that runs stay cheap up to
large W/L_inf: 7.7 cells per L_inf, about 4000 cells at W/L_inf 256),
larger W/L_inf at a/b 0.5 and 0.75, a/b close to 1, and other ratios of
the two state variables. First runs (b 0.02, slip law, W/L_inf 16): a/b
0.1, 0.2, 0.3 give periodic full ruptures (one rupture length, CV 0).

## Distinct rupture lengths and repeat period (2026-11-18)

plot_antiplane.stats, used by all plot scripts here, now also returns
`nlen`, the number of distinct rupture lengths (sorted lengths, relative
to W or to the longest event if none reaches W, split where neighbours
differ by more than 0.05), and `period`, the smallest p such that over
the second half of the event sequence (at least 3 p values) the
interevent times repeat after p events to within 1 percent of their
mean and the rupture lengths to within 1 percent of the length scale; 0
if no p up to 16 does. plot_slip_space.py, plot_cattania_si.py and
plot_cattania_space.py write both columns (plot_slip_space.py also plots
the period); tables written earlier do not have them, so they have to be
regenerated from the run directories. Tested on synthetic sequences
(period 4 found, random sequence 0, alternating partial and full
ruptures 2) and on the aging-law runs of run_cattania_si.py up to
W/L_inf 16 available here: periodic full ruptures have period 1; the
partial-rupture runs have periods 2 to 5 (e.g. b 0.01, a/b 0.625,
W/L_inf 16: 2; b 0.02, a/b 0.5, W/L_inf 16: 5); b 0.01, a/b 0.3,
W/L_inf 16 (all full ruptures, CV 0.07) has no period up to 16. With the
slip law at a/b 0.3, b 0.02, the W/L_inf 32 and 64 runs have period 4
(full ruptures of slightly different length and timing).

## Failed runs counted as finished (fixed 2026-11-18)

/usr/bin/time also writes its "wall" line when rsf_solve fails or is
killed (after "Command exited with non-zero status" or "Command
terminated by signal"), so runs that stopped at once were taken as
complete by the drivers (and skipped on restart) and by the plot scripts
(and listed with 0 or 1 events). All drivers and plot scripts now use
the same test (plot_antiplane.run_finished; done_run in the bash drivers):
the log ends with "wall" and the last three lines contain neither of
those messages. Runs that failed are therefore rerun on the next start
of the driver. The Python drivers also no longer stop when a run leaves
an empty log.

## Final slip-law study (`run_slip_final`)

`run_slip_final [np] [rundir]` runs `run_slip_space.py --plan final` (104
runs, Cattania setup with their S1 settings) and writes the summary with
plot_slip_space.py:

- slip law, b 0.02, a/b 0.1, 0.2, 0.3, 0.4, 0.5, W/L_inf 16 to 256; a/b
  0.625 to 128 and 0.75 to 64;
- slip law, b 0.01, a/b 0.3 and 0.5, W/L_inf 16 to 256;
- aging law at the same settings as reference, b 0.02, a/b 0.1 to 0.5,
  W/L_inf 16 to 128;
- two state variables, b 0.02, a/b 0.3 and 0.5, W/L_inf 16 to 128, and at
  a/b 0.5, W/L_inf 4 to 32, dc1/dc2 = 0.048, 0.2, 0.5 and b2/b1 = 0.5,
  0.84, 2.

The largest runs have about 5000 cells. Before running, every existing run
directory is classified: finished runs are skipped, runs stopped by a
signal are continued from rsf_checkpoint.bin (the earlier log is kept as
rsf_solve.log.<n>), runs with a non-zero exit status, an empty log or no
checkpoint are deleted and run again, and runs that are the working
directory of a running rsf_solve are left alone (`--dry` lists this
without running). Tested here on a finished, a killed (continued from
its checkpoint at 4.8 yr) and a failed run (rerun from the start).

## Several drivers at once (2026-11-28)

run_slip_space.py (and so run_slip_final) now checks the state of each
run again just before starting it and claims it through a lock file
<run>.lock next to the run directory, holding the driver's pid (a lock
whose driver no longer runs is taken over). Two or more drivers on the
same directory therefore share the runs instead of starting the same
run twice or deleting a run another driver is working on. Tested with
two drivers and a stand-in for rsf_solve: each of three runs was made
once, and no lock files were left.

## Two-state runs under-resolved at small a/b (fixed 2026-12-08)

The two-state cell rule, G dc2/(b2 sigma)/32, does not depend on L_inf.
At a/b 0.3 it gave cells of 1.6 m for L_inf 1.95 m, about 1.2 cells per
L_inf (at a/b 0.5: 0.64 m for 3.8 m, about 6 cells per L_inf). The
two-state run at a/b 0.3, W/L_inf 128 (308 cells) then ran for two days
at full CPU load without writing a single checkpoint. With --cmin,
gen_antiplane.py now also limits the two-state cell size to L_inf/cmin,
and run_slip_space.py and run_cattania_si.py pass --cmin 7.7 for all
laws (a/b 0.3: 0.25 m cells; a/b 0.5: 0.50 m; one-state runs and runs
without --cmin are unchanged). The two-state results reported above for
a/b 0.3 (W/L_inf up to 64) and those of cattania_si.txt at a/b 0.3 were
made with the old rule and should be redone; at a/b 0.5 the old cells
were about 20 percent larger than the new ones.

## MPI hang with wall-clock checkpoints (fixed in rsf_solve, 2026-12-10)

Several 16-rank runs stopped producing output for days while all ranks
stayed at 100 percent CPU. Stack traces of a hung run showed 13 ranks in
the monitor's VecNorm and 3 in rsf_write_checkpoint: with
-rsf_checkpoint_wall each rank compared its own wall clock with the
interval, so ranks could decide differently on the same step, and those
that started the (collective) checkpoint waited for the others forever.
rsf_output.c now decides on rank 0 and broadcasts the decision
(rsf_checkpoint_if_due). Test here, two-state setup, 4 MPI ranks, a
checkpoint every second: the previous code hung in one of two runs, the
fixed code finished all five runs with 20 to 23 checkpoints each and the
same catalog. Runs that "hung" earlier (no new output, no checkpoint)
were this deadlock; they can be rerun as they are.

## Final slip-law study: results (2026-12-12)

All 104 runs of `run_slip_final` (Cattania setup with their S1 settings;
table in slip_space.txt; single runs, 30 recurrence estimates each).
W/L_inf interval in which partial ruptures begin (between grid points
16, 32, 64, 128, 256), and the same in units of L_b = G dc/(b sigma)
(L_inf/L_b = 1/(pi (1 - a/b)^2)):

| a/b | aging, b 0.02 | slip, b 0.02 | slip, b 0.01 |
|---|---|---|---|
| 0.1 | 32 to 64 (W/L_b 13 to 25) | none to 256 (101) | - |
| 0.2 | 16 to 32 (8 to 16) | none to 256 (127) | - |
| 0.3 | 16 to 32 (10 to 21) | none to 256 (166) | 128 to 256 (83 to 166) |
| 0.4 | at or below 16 (14) | 128 to 256 (113 to 226) | - |
| 0.5 | at or below 16 (20; 8 to 16 in the earlier sweep) | 128 to 256 (163 to 326) | 128 to 256 (163 to 326) |
| 0.625 | - | 64 to 128 (145 to 290) | - |
| 0.75 | - | none to 64 (326) | - |

- With the slip law, partial ruptures do occur, but at W/L_inf 64 to 256,
  about 8 to 16 times larger than with the aging law at the same a/b.
  In units of L_b the intervals are W/L_b of about 10 to 25 for the
  aging law and about 80 to 330 for the slip law. (Corrected 2026-12-21:
  an earlier version concluded that the slip-law onsets group in W/L_b.
  With the finer W/L_inf steps of the regime diagrams no single W/L_b
  lies in all slip-law intervals. W/L_nuc of about 120 did at 7.7 cells
  per length, but not with finer cells, which move the onset at a/b 0.5
  and 0.625 to larger W, see the resolution test below.) With b 0.01 the slip
  law has partial ruptures at a/b 0.3 and W/L_inf 256, where b 0.02 has
  none, so b (with the creeping region's a - b fixed at +0.005) shifts
  the onset somewhat.
- Above the onset the slip law gives 1.5 to 2 events per full-rupture
  cycle with periods 2 to 6 (CV 0.56 to 0.68). Before it, the full
  ruptures of the slip law are often not periodic in the simple sense:
  periods 3, 4, 11 and 14 occur (a/b 0.2 to 0.3 at W/L_inf 32 to 256,
  CV up to 0.19).
- The aging law has about 2 events per cycle at W/L_inf 32 to 128 (3 at
  a/b 0.5, W/L_inf 128); the sequences that did not repeat at W/L_inf 64
  (a/b 0.1, 0.2) repeat with period 2 at 128.
- Two state variables (corrected 2026-12-21: not all of these runs are
  resolved. Those at a/b 0.3, W/L_inf 16, 32 and 64 still had the old
  cells, about 1.2 per L_inf; those at a/b 0.5 have 1.3 to 1.7 cells per
  L_b1 = G dc1/(b1 sigma); the ratio variants with dc1/dc2 0.048 and 0.2
  at b2/b1 0.5 are also too coarse, see check_runs.py): no partial
  ruptures up to W/L_inf 128 (a/b 0.3, 0.5) and 32 (ratio variants dc1/dc2 0.048 to
  0.5, b2/b1 0.5 to 2), with periods up to 3 (CV up to 0.12); with the
  stiffness-matched dc1 (see above) the two-state runs at W/L_inf 128 are
  at W/L_b 83 (a/b 0.3) and 163 (a/b 0.5), i.e. below or at the start of
  the range where the one-state slip law begins to have partial
  ruptures.

## Regime diagrams for the three laws (`run_phase_diagram`)

`run_phase_diagram [ncpus] [rundir]` runs everything needed for regime
diagrams of the Cattania setup with their S1 settings, in the layout of their
Figure 2a, for the aging law, the slip law and two state variables:
W/L_inf = 1, 1.4, 2, 2.8, ... 512 (steps of about 2^(1/2)) against a/b =
0.1, 0.2, 0.3, 0.4, 0.5, 0.625, 0.75, 0.875 with b = 0.02 (aging up to
W/L_inf 128, slip law and two state variables up to 512), plus the slip
law with b = 0.01 at a/b 0.3 and 0.5 from W/L_inf 16 to 512; runs above
8000 cells are left out (399 runs in a new directory; the runs of the
final slip-law study are reused). run_phase_diagram.py keeps ncpus cores
busy: each run gets min(16, cells/125) MPI ranks, the largest runs are
started first and smaller ones fill the remaining cores, and runs are
claimed through lock files as in run_slip_space.py (restartable;
interrupted runs continue from their checkpoints). At the end
plot_slip_space.py writes slip_space.txt and plot_phase_diagram.py the
figures phase_diagram.png (W/L_inf against a/b, one panel per law),
phase_diagram_Lb.png (the same against W/L_b) and the onset table
phase_diagram_onsets.txt. plot_phase_diagram.py also reads a
slip_space.txt table instead of run directories. Tested here with a
stand-in for rsf_solve (concurrent starts never exceeded the given cores,
no locks left by finished runs).

run_phase_diagram.py now also accepts --order small (third argument of
run_phase_diagram) to start the smallest runs first, and counts the cores
of rsf_solve processes it did not start itself (other drivers, or runs
still going from an earlier start) as busy, so it can be restarted while
earlier runs continue. In the first run of the full plan the largest
runs (two state variables, W/L_inf 512, 7886 cells, 16 ranks) took about
3 days each (250,933 s).

## Checkpoints of long two-state runs and stopped runs (fixed 2026-12-17)

Large two-state runs (W/L_inf 362 to 512) ran for three days without
writing a checkpoint, so an interrupted run had to start over. rsf_solve
defers a checkpoint while an event is in progress, and decided that from
the event tracker's flag, which flips at every detected crossing of
-vel_event; after a missed crossing it stayed set and every checkpoint
was deferred. The deferral now uses the current maximum slip rate
(rsf_global_max_slip_rate in rsf_output.c). In addition, a run stopped
by a signal exits with a non-zero status (PETSc catches the signal), and
the drivers counted that as a failure and deleted the run even when it
had a checkpoint. run_slip_space.py and run_phase_diagram.py now continue
any unfinished run that has a checkpoint, and move runs without one to
<run>.failed.<n> instead of deleting them. Tests (two-state, a/b 0.5,
W/L_inf 16, 4 MPI ranks, checkpoint every second): 20 checkpoints and
the same catalog as a run without checkpoints; a run stopped with
SIGTERM after 20 s was continued from its checkpoint at 3.1 yr and gave
the same event onsets as the uninterrupted run.

plot_phase_diagram.py also writes <o>_Lnuc.png with W/L_nuc on the x axis,
L_nuc = max(L_inf, 1.3774 L_b) (the two aging-law nucleation half-lengths
of Rubin and Ampuero 2005, equal at a/b 0.52; an earlier version switched
at a/b 0.3781, where the two differ by a factor of 1.7), and an onset
column in W/L_nuc; with the interim results the aging-law onset brackets
lie between W/L_nuc 5.7 and 15 for all a/b from 0.1 to 0.875. The W/L_b labels sit inside the panels, the b = 0.01
diamonds are offset from the b = 0.02 circles, plot_slip_space.py has one
legend for all series and shared y axes per row, and runs without events
no longer produce warnings about empty catalogs.

plot_phase_diagram.py also writes <o>_collapse_Lnuc.png and
<o>_collapse_Lb.png: events per full-rupture cycle and CV against W/L_nuc
and W/L_b, all a/b of one law in a panel (colour a/b; b 0.01 dashed), with
the onset brackets as bars, to see in which length the onset of each law
lines up. plot_slip_space.py gives every series its own style (fixed
colours for the main laws, grey shades with distinct markers and dashed
lines for the two-state ratio variants) and writes W/L_inf in
slip_space.txt with %g instead of rounding it to an integer (1.4, 2.8 and
5.7 were written as 1, 3 and 6 before).

## Resolution test and run checks (`run_convergence`, `check_runs.py`)

The onset of partial ruptures with the slip law was found with 7.7 cells
per min(L_inf, L_b).
`run_convergence [ncpus] [convdir] [refdir]` repeats 18 runs with 15.4
cells: the slip law on both sides of its onset (b 0.02, a/b 0.4 and
0.625; b 0.01, a/b 0.3), the aging law likewise (a/b 0.1, 0.5, 0.75),
and two-state cases, those with at least 4 cells per L_b1 = G dc1/(b1
sigma). It then compares runs of the same name one to one
(convergence.txt). The slip-law onset and the two-state periods above 1
depend on this test (results below): with
--cmin 7.7 alone the two-state runs have about 1.7 and 1.3 cells per
L_b1 at a/b 0.5 and 0.75.

New options: gen_antiplane.py --c1min (cells per L_b1) and --ic_amp
(amplitude of the initial perturbation); run_phase_diagram.py --plan
convergence, --cmin, --c1min, --seed, --ic_amp, --xmax and --redo_coarse.
run_phase_diagram.py now compares existing runs with the requested
settings: finished runs with coarser cells, another seed or another
amplitude are listed and left alone, unfinished ones are not continued
with a different number of cells, and --redo_coarse moves coarser runs
to superseded/ and repeats them. `check_runs.py rundir` lists finished
runs with coarse cells and runs in which no event reaches 0.9 W.

Tested with short runs (W/L_inf up to 4, 12 recurrence estimates, one
process): change of cell size, seed, redo and comparison.

run_phase_diagram.py --only NAME ... runs selected cases of a plan, and
--rsf_opts="..." passes more options to rsf_solve, here the compressed
interaction matrix (-use_hmatrix 3 -hacapk_ztol 1e-6 or 1e-2 in the runs
below). For new runs see the rules in ../../test_hmatrix/README.md; the
tests for this geometry are in ../../test_hmatrix/hmat_backend_evaluation.md
(speed, storage, event statistics; script test_hmat/run_hmat_check).

### Results of the resolution test (interim, 2026-12-22)

Definitions as above: partial ruptures are present if there are more than
1.05 events per full-rupture cycle, a full rupture is at least 0.9 W, and
the first quarter of a run is discarded. "In progress" means the run had
not reached its stop time and only the time covered was compared by eye;
such entries are provisional.

- Aging law: the six pairs (7.7 and 15.4 cells) agree. The onset brackets
  stand: W/L_inf 32 to 45 at a/b 0.1, 11 to 16 at 0.5, 5.7 to 8 at 0.75.
- Slip law, W/L_inf bracket of the onset:

| b | a/b | 7.7 cells | 15.4 cells | W/L_nuc at 15.4 cells | state at 15.4 cells |
|---|---|---|---|---|---|
| 0.01 | 0.3 | 181 to 256 | 181 to 256 | 85 to 121 | both finished |
| 0.02 | 0.4 | 181 to 256 | 181 to 256 | 116 to 164 | both finished |
| 0.02 | 0.5 | 128 to 181 | 181 to 256 | 167 to 237 | both finished |
| 0.02 | 0.625 | 90 to 128 | 128 to 181 | 128 to 181 | both finished |

- At a/b 0.5 and 0.625 the onset at 7.7 cells is therefore too low. At
  a/b 0.625, W/L_inf 128, three initial perturbations at 7.7 cells
  (seed 1, 0.1 percent; seeds 2 and 3, 50 percent) all give alternating
  partial and full ruptures from about 5 yr on, and two at 15.4 cells
  (seeds 1 and 2) give only full ruptures after start-up. The cell size,
  not the initial condition, thus makes the difference (but see "Two states
  near the onset" below: with 15.4 cells both can matter). A run with 30.8
  cells has only full ruptures after start-up as well.
- At a/b 0.3 (b 0.01) runs with 30.8 cells agree: W/L_inf 181 finished
  with full ruptures only, 256 finished with partial ruptures (219 events,
  2.01 per full rupture, as with 15.4 cells).
- No single value of W/L_nuc lies in all four brackets, so the onset at
  W/L_nuc of about 120 inferred from the 7.7-cell runs is not supported.
  A bracket is an interval of the W/L_inf grid, not an error bar.
- Not tested at higher resolution: the slip-law runs at a/b 0.1, 0.2,
  0.3 (b 0.02), 0.5 (b 0.01) and 0.75.
- Initial conditions (seed 2, 50 percent, 7.7 cells, slip_ic2): the six
  aging and four finished slip-law cases have the same classification as
  the runs with seed 1.
- Two state variables: five pairs finished, no partial ruptures at either
  resolution, but the repeat period changed in three of them (a/b 0.5,
  W/L_inf 23: 4 to 0; 45: 3 to 7; a/b 0.75, W/L_inf 4: 2 to 3). These
  periods are numerical and not a result.
- Compressed (HACApK) and dense matrices give the same events and the
  same classification, including a case with partial ruptures (a/b 0.3,
  b 0.01, W/L_inf 256, 218 events in both). hmmvp (1e-3, block-relative)
  gives 219 events and 2.01 events per full rupture there (dense: 2.00).

Follow-up runs started on 2026-12-22, results to be added: the slip-law
grid up to W/L_inf 362 with 15.4 cells (slip_half, together with the
slip-law runs in slip_conv_h), and two-state runs at a/b 0.5 with b2/b1 1,
for which both the critical stiffness and the fracture energy equal those
of the one-state slip law (two_r0.2 and two_r0.048, named after dc1/dc2;
see ../../test_slider/two_state/README.md). run_phase_diagram.py
--gen_opts="--b2_b1 1 --rho 0.2" passes these ratios to gen_antiplane.py;
existing runs are not checked for them, so use a separate --dir.

The slip law needs finer cells than L_b suggests, because its smallest
length shrinks with the velocity jump at the rupture tip (Ampuero &
Rubin 2008). Agreement at doubled resolution is necessary, not
sufficient.

plot_phase_diagram.py marks runs in which no event reaches 0.9 W with
open squares (aging law, a/b 0.875, W/L_inf 1.4 and 2; shown as periodic
full ruptures before) and under-resolved runs, as flagged by
check_runs.py, with grey crosses. The latter are not used for the onsets
and the collapse figures; this removes all two-state runs at a/b 0.5 and
above. The onset bars in the collapse figures are labelled with a/b.

### Removed runs and the check of cell sizes (2026-12-22)

178 run directories were removed: runs with too few cells and two-state
runs whose parameters are not comparable to the one-state laws (b1/a and
fracture energy far from 1, or dc1 not resolved). removed_runs.txt lists
each with the reason and its params.txt; earlier sections still quote some
of them.

check_runs.py computes the cells per length from the input files and flags
runs with fewer than 5.9 cells per min(L_inf, L_b) (coarse), slip-law runs
with fewer than 14 (coarse_slip), and two-state runs with fewer than 3 per
L_b1 (coarse1). run_phase_diagram.py refuses to start such runs unless
--coarse_ok is given, and plot_phase_diagram.py leaves them out of the
onsets. The slip-law limit follows from the resolution test: 7.7 cells
give a wrong onset at a/b 0.5 and 0.625. The slip-law runs with 7.7 cells
in slip_space are kept until the runs in slip_half replace them.

## What controls the onset of partial ruptures (`energy_balance.py`, `tip_budget.py`, 2026-12-25)

This replaces an earlier version that compared the slip deficit of runs with
full ruptures only with S = C (W/L_b)^(1/2), found C of 48 (aging law) and 21
(slip law), and concluded that the slip law meets twice the resistance of its
fracture energy, possibly from a uniform stress. That was wrong: the stress
intensity was that of another geometry, and beyond the onset the first event
comes at a different slip deficit than in runs with full ruptures only.

    ./update_figures            # phase_diagram* and energy_balance.*, runs at least 30 percent complete
    ./update_figures 1          # finished runs only
    ./tip_budget.py rundir      # needs a run with an all-cell series

**Slip needed for a full rupture.** For a stress-free crack from depth W up
to depth h below a free surface, with slip S imposed at and below W, the
stress intensity at the upper tip is (exact; checked with a dislocation
calculation to 1.5 percent)

    K = mu S/(pi W)^(1/2) pi/(2 F(k) (E k^2)^(1/2)),  E = h/W, k^2 = 1 - E^2

This is eq. 12 of Cattania's (2019) Supporting Information. It is smallest at h =
0.34 W, so that a rupture can reach the surface if S exceeds

    S_c/dc = 0.876 (2 pi g W/L_b)^(1/2),  g = Gc/(b sigma dc)

i.e. their eq. 3 with a free-surface factor phi = 0.62. They give 0.71 (minimum of
1.4 instead of 1.61 times the value without free surface). The likely reason,
not confirmed, is that the elliptic integral was evaluated with k in place of k^2:
this gives 1.43 at a crack length of 0.645 W (they state 1.4 at 0.65 W) and
2.12 at 0.2 W, where their Fig. S3 shows about 2.15 and the exact value is
2.36. With 0.62, their estimate for the events per cycle becomes about 0.39
(W/L_inf)^(1/2) instead of 0.45.

**Plate motion since the last full rupture against S_c** (`load_slip.py`, medians per run of events
that follow a full rupture, separately for those that break the fault and those that stop). Full ruptures are those that slip the surface by
more than 5 dc.

| law | threshold of vpl t/S_c | correct, b 0.02 (fitted) | correct, not used in the fit |
|---|---|---|---|
| aging | 0.97 | 167 of 174 | 227 of 233, creeping zone with a - b 0.0015 (stop: 10 of 16) and 0.015 (stop: 53 of 53) |
| slip | 1.45 to 1.61 | 130 of 130 (8 that stop) | 1.45: 20 of 20 for b 0.01 (stop: 5 of 5); 11 of 14, creeping zone changed (stop: 3 of 3 for 0.015, 0 of 3 for 0.0015) |
| two-state | 1.89 | 95 of 95 (5 that stop) | none |

Most events break the whole fault, so the ruptures that stop are the real test. They are predicted for a - b of 0.005 and 0.015 but
not reliably for 0.0015, where some ruptures stop at up to 1.18 S_c (aging) and 1.85 S_c (slip): the threshold is not general.

For the aging law the threshold is that of the energy balance, S_c, without a fitted constant. For the
slip law S_c is about 5 times smaller at the same W/L_b (g mostly 9 to 26 instead of 360 to 430), but has to be exceeded by a
factor of 1.5 to 2. The slip at the top of the creeping zone, afterslip included, is a worse measure: its
threshold changes with the friction of the creeping zone (aging law 0.24, 0.40 to 0.51, 0.75 S_c for a - b 0.0015, 0.005, 0.015).

A test shows that the full rupture itself fails beyond the onset (`slip_profiles/cells`): slip-law runs at
W/L_inf 256 started from the state of a smaller fault with regular full
ruptures (a/b 0.5 from 128, a/b 0.4 from 181; the state is shifted with the
depth W). The first rupture stops at 0.69 W with S = 2.2 S_c at a/b 0.5, and at 0.96 W
with a mean slip of 86 dc at a/b 0.4, and partial ruptures follow.

**Stress intensity from its parts** (`ktip.py`, `tip_budget.py`; 55 runs near the onsets
repeated or continued with an all-cell series). K from plate
loading and the creeping part ("load"), from the stress change of the velocity-weakening part behind the tip, and from
radiation damping there, relative to the end of seismic slip (1e-2 m/s) of the last full rupture, against the need
(g + gd)^(1/2), the work of friction and of damping within 3 L_b behind the tip. Median and, in brackets,
quartiles over the runs, h/W 0.2 to 0.5, full ruptures:

| law | runs | load/need | (stress change + damping)/need |
|---|---|---|---|
| aging | 20 | 1.03 (0.97 to 1.08) | 0.02 (-0.03 to 0.08) |
| slip | 14 | 1.65 (1.56 to 1.81) | -0.60 (-0.83 to -0.52) |
| two-state | 4 | 1.62 (1.58 to 1.68) | -0.56 (-0.63 to -0.53) |

- Aging law: the stress behind the tip does not change over a cycle in its effect on K, as Cattania (2019) assumes, and
  loading alone has to supply the need.
- Slip law and two-state law: the drag of radiation damping behind the tip is not made up for by the drop in friction, and
  the load has to be about 1.6 times the need. The drag is measured, not predicted. The need itself is mostly work of
  damping (friction alone: 2.5 to 4.8, need 3 to 9). Whether the onset is the same with full elastodynamics is not known.
- With K from the measured slip of the creeping zone and no stress change behind the tip, K >= 0.87 g^(1/2) (aging, 33 of 36), 2.06 (slip, 22 of 22, 8
  that stop, no margin) separate full ruptures from those that stop; for the two-state law any value between 1.87 and 2.54.
  One of the three two-state runs that stop (a/b 0.75, W/L_inf 90) does not stop with cells half as large.
- An earlier version took the reference some 3.7 days later, after most of the afterslip, and found that stress change and load
  share the need for the aging law; the split between the two depends on this choice, their sum does not.
- On large faults slip-law ruptures turn into pulses (Ampuero & Rubin 2008).

**Friction of the creeping zone** (`creep_test.sh`, `creep_test.py`; a/b, b, L_inf and Gc unchanged): onset in W/L_inf

| law | a/b | a - b 0.0015 | 0.005 | 0.015 |
|---|---|---|---|---|
| aging | 0.1 | above 54 | 32 to 38 | 19 to 23 |
| aging | 0.2 | above 54 | 27 to 32 | 16 to 19 |
| aging | 0.3 | 45 to 54 | 19 to 23 | 16 to 19 |
| aging | 0.4 | 45 to 54 | 13.5 to 16 | 13.5 to 16 |
| aging | 0.5 | 32 to 38 | 11 to 13.5 | 13.5 to 16 |
| aging | 0.625 | 27 to 32 | 8 to 9.5 | 11 to 13.5 |
| aging | 0.75 | 19 to 23 | 5.7 to 6.7 | 16 to 19 |
| aging | 0.875 | 11 to 13.5 | 8 to 9.5 | 11 to 13.5 |
| slip | 0.5 | 128 to 152 | 181 to 215 | 128 to 152 |

With 30.8 cells the slip-law runs at W/L_inf 152 (a - b 0.0015 and 0.015) and 215 (0.005; first half of the run) have partial ruptures
as well. For 0.015 the order changes, from one to two full ruptures per partial one.

The onset is therefore not a property of the evolution law and a/b alone. For the
aging law it is lowest at 0.005 for a/b of 0.5 and more, for the slip law at a/b 0.5 it is highest there; neither is explained. The
difference between the laws depends on the creeping zone as well: at a/b 0.5 the slip-law onset is at 3 to 5, 13 to 20 and 8 to 11
times the W/L_inf of the aging law for a - b 0.0015, 0.005 and 0.015.

**Stress after full ruptures.** For W large compared with L_b the fault is left near
tau* = min over v of (tau_ss(v) + mu v/(2 cs)), reached at v* = (b-a) sigma 2 cs/mu: within 0.1 to 0.2 (b-a)
sigma for the slip law and the matched two-state law, for both b and for ten
times the damping; about 0.4 at a/b 0.875. The aging law approaches it at large W.

**Nucleation** is nearly the same for both laws. The creeping zone above W is, when an event starts,
(aging/slip law) 2.1/1.9, 2.9/2.5, 4.2/5.7, 7.2/8.1, 16/16, 53/48 L_b wide for a/b 0.2, 0.3,
0.5, 0.625, 0.75, 0.875, i.e. 2.3 to 4.8 L_inf (smallest faults with all-cell series).

**Cell size for the slip law.** Hawthorne & Rubin (2013) use at least 40 cells per
L_b for the slip law; nearly all of the drop in strength at the tip
takes place within 0.1 to 0.2 L_b here, 2 to 4 cells of the runs with 15.4 per L_b.
One mature state was continued with different cells (started from the same interpolated stress and slip
rate). For full ruptures 7.7 to 61.6 cells per L_b (a/b 0.625, W/L_inf 32) and 7.7 to
30.8 (a/b 0.5, 128 and 181) give event times within 0.4 percent, slip within 1 percent, and the K sum within about 5 percent.
At a/b 0.5, W/L_inf 256 the first rupture stops with 7.7, 15.4 and 30.8 cells, at 0.60,
0.69 and 0.72 W with 100 to 105 dc of mean slip.

**Dependence on the initial state near the onset** (slip law; runs of 3 to 12 yr started
from a regular state or from an alternating one, a partial followed by a full rupture;
"standard" is the usual start at steady state):

| a/b | W/L_inf | cells per L_b | started regular or standard | started alternating |
|---|---|---|---|---|
| 0.4 | 128, 181 | 17 | regular | regular |
| 0.4 | 256 | 17 | partial ruptures | partial ruptures |
| 0.4 | 256 | 35 | first event stops | partial ruptures |
| 0.5 | 90, 128 | 15.4 | regular | regular |
| 0.5 | 181 | 7.7 | alternating | alternating |
| 0.5 | 181 | 15.4 | regular | alternating (4 cycles) |
| 0.5 | 181 | 30.8 | first event full | regular after one cycle |
| 0.5 | 181 | 61.6 | not run | second rupture after the partial one full, as with 30.8 |
| 0.5 | 256 | 15.4 | partial ruptures | partial ruptures |
| 0.5 | 256 | 30.8 | first event stops | partial ruptures |
| 0.625 | 90 | 15.4 | regular | regular |
| 0.625 | 128 | 15.4 | regular | alternating (2 cycles) |
| 0.625 | 128 | 30.8 | regular (71 yr) | alternating (2 cycles) |
| 0.625 | 128 | 61.6 | not run | alternating (1 cycle, same lengths and times) |

- The onsets at W/L_inf 181 to 256 for a/b 0.4 and 0.5 hold with 30.8 cells and do not depend on the start there.
- At a/b 0.5, W/L_inf 181 the alternating state exists only with 15.4 or fewer cells per L_b.
- At a/b 0.625, W/L_inf 128 both states exist with all cell sizes tried: next to the onset the initial
  state decides. The onset from the standard start is then the upper end of a range that begins between 90 and 128.
- The aging law (a/b 0.5, W/L_inf 8 and 11, 15.4 cells) returns to full ruptures from an alternating
  state, and 16 started from the regular state of 11 has partial ruptures at once: no such range found.
- 15.4 cells per L_b are therefore not always enough within one size step (a factor of 2^(1/2)) of the onset. Not
  tested: a/b 0.1 to 0.3, 0.75 and 0.875 from other states or with more cells (0.3 with b 0.01: 30.8 cells agree).

**Fracture energy** measured at the surface cell: aging law g 390 to 411 for a/b 0.1
to 0.875 just below the onset, 0.93 to 0.99 of ln(r)^2/2; slip law 9 to 26, 0.97 to
1.15 of ln(r), r = v theta_i/dc, the forms of Ampuero & Rubin (2008). In the runs with an all-cell series g varies little
with depth above 0.6 W.

**Checks with 30.8 cells and other starting states, a/b 0.2, W/L_inf 512** (2026-12-26). Slip law: partial ruptures from event 19 on,
as with 15.4 cells (alternating since, run not finished), and from an alternating state (5 events). Two-state law: 120 full ruptures from the standard start,
where 15.4 cells alternate from event 21 on; alternating for 5 cycles from an alternating state (refine_checkpoint.py
continues a run on other cells). The two-state sequence there depends on the starting state (other_starts.txt).

**One-to-one comparison with Cattania (2019) Fig. 2a**, creeping part with a - b equal to b - a of the locked part as in their SI, section 6
(results in report/report.md, section 3.1):

- Their L_inf is 1.32 times ours for mu 30 GPa, i.e. it contains 40 GPa. With their W in m and mu 30 GPa (their W/L_inf times 4/3 in our units) the
  cycle times at a/b 0.75 agree with their Fig. S4 (W/L_inf 13: 2.38 yr, theirs 2.29); with equal W/L_inf, for mu 30 or 40 GPa, they are 1.92 yr.
  That their simulations have 30 GPa and only L_inf has 40 is inferred from this, not stated by their.
- Their W in m, 75 of 88 cases finished: same kind of sequence in 69 of 73 with events, the other four at the onset; earthquakes per cycle within
  25 percent in 28 of 36 cases with partial ruptures in both, median ratio 1.01.
- The number of earthquakes per cycle jumps from 2 to more in their size interval in 4 of 9 series, one step earlier in 2 (b 0.02), one step
  later in 3 (b 0.01). Shear wave speeds of 3000 and 1732 m/s do not change this where tested; the cause is open.
- Scripts: bench_mu.sh and bench_cattania.sh (runs), bench_cattania.py (bench_cattania.txt, .png), bench_mu.py (bench_mu.txt: modulus, wave speed
  and cycle times), bench_variants*.sh and bench_variants.py (other settings, for equal W/L_inf and mostly a - b 0.005 in the creeping part).

**Two state variables, matched to the slip law** (b2/b1 and dc1/dc2 chosen for the
same critical stiffness and fracture energy; two_r0.2, two_matched, two_grid, two_fine_*): the onsets are in the same
intervals as those of the slip law for a/b 0.3 to 0.625 (phase_diagram_onsets.txt). At a/b 0.2 the sequence at W/L_inf 512
depends on the starting state (above); at 0.75 there are only full ruptures up to 90, larger faults were not run.
dc1/dc2 0.2 needs b2/b1 4 at a/b 0.3, 13/7 at 0.4, 5/11 at 0.625 and 1/7 at 0.75 (formula in gen_antiplane.py and
b1 dc1 + b2 dc2 = b dc). The right panel of the regime diagrams shows only matched runs.

**Other work.** Hawthorne & Rubin (2013) use the same kind of budget
for slow slip events and find smaller stress drops for the slip law. Ampuero & Rubin (2008) find smaller nucleation
zones and nucleation as an accelerating pulse for the slip law. Yun & Fialko (2025, doi
10.1029/2025JB031270) find fewer partial ruptures with the slip law in one pair of
heterogeneous models and give the slower growth of its fracture energy as the likely
reason. Here it makes full ruptures easy, but does not set the onset.

**Open:** why the slip law needs 2 to 3 times S_c (a condition for a pulse to keep going in
the low stress of a large fault is the likely form, not derived), and the slip-law onset
with full elastodynamics.

plot_phase_diagram.py now accepts several run directories (finest cells win)
and, with --progress F, runs that have covered the fraction F of their length;
--two names the directories for the runs with two state variables.
energy_balance.py keeps the measured breakdown energy of finished runs in
breakdown.npz in the run directory.
