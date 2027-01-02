# Partial ruptures on a 2-D antiplane fault

At what size does a uniform velocity-weakening fault stop breaking as a whole? Quasi-dynamic earthquake cycles for the aging law, the slip
law and a slip law with two state variables, fully dynamic runs for the aging law, a benchmark against Cattania (2019), and an energy
balance.

- **Results:** [report/report.md](report/report.md) (or report.pdf); more detail and tests in [RESULTS.md](RESULTS.md).
- **This file:** setup, definitions, how to repeat the work, and what each script does.
- **State of the work and open points:** [HANDOFF.md](HANDOFF.md).

## Setup and definitions

Vertical fault from the free surface, velocity weakening to depth W, velocity strengthening to 2 W ("creeping part"), loaded by slip at the
plate rate below. Shear modulus 30 GPa, wave speed 3464 m/s, normal stress 50 MPa, dc 0.1 mm, b 0.02 (or 0.01), plate rate 1e-9 m/s. The
creeping part has a - b = 0.005 in the onset maps, and b - a of the locked part in the benchmark.

| quantity | definition |
|---|---|
| L_b | mu dc/(b sigma) |
| L_inf | L_b/(pi (1 - a/b)^2) |
| L_nuc | max(L_inf, 1.3774 L_b), the two nucleation half-lengths of Rubin & Ampuero (2005) for the aging law |
| earthquake | max slip rate above 0.1 m/s; events less than one hour apart are merged |
| full rupture | slips the surface by more than 5 dc (fully dynamic runs: at least 0.9 W long) |
| N | earthquakes per full rupture, the first quarter of the run left out |
| partial ruptures | N > 1.05 |
| onset | between the largest W/L_inf with full ruptures only and the smallest with partial ones |

Cells: at least 7.7 per min(L_inf, L_b) for the aging law and 15.4 for the slip law (its onsets at a/b 0.5 and 0.625 were one step too small
with 7.7), and at least 3 per L_b1 with two state variables. run_phase_diagram.py refuses coarser runs unless `--coarse_ok` is given. Next to
an onset 15.4 cells are not always enough either; onset_quality.txt lists the cells behind each onset. removed_runs.txt lists runs that
were deleted because they were too coarse or not comparable.

## How to repeat it

    runs/start_sets.py all --dry                     # list missing runs of the maps and the benchmark; without --dry: start them (restartable)
    ./gen_antiplane.py cattania 16 --a_over_b 0.5 --cmin 15.4 --out test_run    # input of a single run
    fd_check/run_fd.sh 15 1 4 <rsf_solve> a0.5_23_c8v1    # one fully dynamic run, made in the current directory
    ./check_runs.py rundir ...                       # cell size and state of the runs
    ./update_figures                                 # all tables and figures, about two minutes
    report/make_report [host with LaTeX]             # report.md and report.pdf

Time steps: `5dp` with `-rtol 1e-7` since 2026-12-31, `3bs` with 1e-5 before, which is good enough with a creeping part and the
aging law (57 runs repeated; three slip-law runs are still going), but not for the uniform fault of Wu & Chen ([accuracy/README.md](accuracy/README.md)).

rsf_solve and mpirun are taken from the PATH or from ../config.sh. Larger faults use the hmmvp H-matrix, `--rsf_opts="-use_hmatrix 4 -hmmvp_tol 1e-9"`.
Runs until 2026-12-30 had a tolerance of 1e-3, which can produce partial ruptures that the dense matrix does not have; the runs next to
an onset are being repeated (choice of the matrix: [../../test_hmatrix/README.md](../../test_hmatrix/README.md)). The sets of runs and their settings are in one table, `runs/sets.txt`
([runs/README.md](runs/README.md)). Run directories, logs and papers are not in git. The scripts need numpy, scipy and matplotlib.

## Scripts

Each script describes itself (`-h` or the text at its top). Shared code is in the first group only.

| group | script | what it does |
|---|---|---|
| shared | antiplane.py | reads runs, finds and classifies events, statistics; holds the definitions above |
| | run_sets.py | the run directories behind the maps |
| | crack_tip.py | stress intensity at the tip of a crack; ruptures of an all-cell series |
| | bench_common.py | published values and agreement measures for the benchmark |
| runs | gen_antiplane.py | input of one run |
| | runs/start_sets.py, runs/sets.txt | the sets of runs: starts them, and checks existing ones against the table |
| | run_phase_diagram.py | starts many runs side by side, restarts interrupted ones; used by start_sets.py |
| | map_state.py, refine_checkpoint.py | input of a run that starts from the state of another one, or with other cells |
| checks | check_runs.py | cell size, comparison of two directories |
| | onset_quality.py | events, late partial ruptures and cells behind each onset |
| | onsets_of.py | sequences and onsets of any run directory |
| | start_table.py | runs from other starting states |
| | exact_geometry.py | runs repeated with cells to all digits and a tight H-matrix (runs/exact_geometry.sh) against the original ones |
| maps | plot_phase_diagram.py | phase_diagram*.png, phase_diagram_onsets.txt |
| theory | energy_balance.py | breakdown work and the slip S_c needed for a full rupture |
| | nucleation_length.py, onset_theory.py | width of the creeping zone at nucleation, onsets predicted from it |
| | first_events.py, load_slip.py | plate motion before each first event after a full rupture, against S_c; medians per run |
| | tip_budget.py, tip_table.py, ktip.py | stress intensity at the tip from its parts, table over all runs; from the creep below only |
| | creep_work.py | breakdown work for the three values of a - b of the creeping part |
| | report_checks.py | accuracy of K, merging of events, time of afterslip, early partial ruptures, unequal intervals |
| benchmark | bench_cattania.py, bench_mu.py | against Fig. 2a (cattania_fig2a.txt: values read from it) and Fig. S4 |
| | bench_test.py, bench_abshift.py, bench_sizes.py, bench_early.py, bench_late.py | one change at a time; sizes in between; early and late cycles |
| | bench_seas.py | SEAS BP1-QD and BP2-QD (runs/bench_seas.sh) |
| | bench_wuchen.py | Wu & Chen (2014) in a whole space (runs/wuchen_models.sh) |
| accuracy | accuracy/ | time steps, growth of errors, comparison of two versions of rsf_solve ([accuracy/README.md](accuracy/README.md)) |
| dynamic | fd_check/mkfd.py, fdfrom.py | input, from the standard start and from the state of another run |
| | fd_check/run_fd.sh, run1.sh | starts several runs, checks their cells and limits the memory; one run |
| | fd_check/fdev.py | events of dynamic runs |
| | fd_check/fd_table.py | fd_runs.txt (runs used in the maps), fd_versions.txt (two versions of the code compared) |
| | fd_check/compare_qd.py | dynamic and quasi-dynamic runs with the same input |
| report | report/ | report.tex, bench_text.tex, bench_app.tex (sources), tex2md.py, make_report |
| older | old/ | parameter maps and comparison with Wu & Chen (2014) of November 2026, history of the notes |

Input of dynamic runs comes from mkfd.py: gen_antiplane.py wrote 9 digits until 2026-12-30, and with rounded depths the dynamic code can find hundreds of
segments in place of one and fill the memory. The log must say `1 segments`. The code before 2026-12-24 could start a dynamic phase with a
wrong last slip rate; runs of the corrected version are called new_*.

`update_figures` runs the table and figure scripts in the order in which they use each other. Each script writes `<name>.txt` and, where there
is a figure, `<name>.png`. Results kept in the run directories: events.npz (events), breakdown.npz (breakdown work), times.npz and
vmax.npz (records of the all-cell series); they are renewed when the run is newer.
