# Checking rules for FD runs and comparisons, drawn from the mistakes made (2026-12-28)

What went wrong between 2026-12-19 and 12-28, sorted by the kind of mistake, and the check that would have caught it. The rules apply to any
comparison of two codes, meshes or settings, 3-D and Cascadia included.

## 1. The rules

1. **Prove that the change took place.** Read the varied quantity back from the output (time step, element size, end time, program), not from the input or the directory name, and put it in the table next to
   the result. If it is the same in both runs, there is no test. (`benchmarks/sem2dpack_bp3/audit_sem.py` does this for sem2dpack; ours prints its settings in the `rsf_fd_setup` lines of run.log.)
2. **Change one thing at a time, and say what changes with it.** Mesh, step, damping and window are often tied together.
3. **Write the definition of every number before comparing**: start and end time, depth range, node or cell average, sign, units, last valid time of each series. Compute it with one routine for both codes.
4. **Refine both sides, three sizes at least.** Two sizes that agree, or one code that agrees with an unrefined other, prove nothing. Report where each side is heading and whether that limit is known.
5. **Look at more than one quantity.** Slip alone hides errors that cancel; look at stress, normal stress and slip rate along the whole fault, and at the largest local difference, not only at the rms.
6. **Ask first whether the quantity can decide the question.** Disturb the start by the size of the known error; if the answer moves as much as the difference to be explained, use another quantity (here: the stress an event leaves,
   not the time of a later one).
7. **A cause is a claim that needs its own test**: switch the suspected cause off and see the effect vanish. Until then write "untested". A result in the right direction is not a confirmation.
8. **Test where the error would show**: smallest dip, shallowest element, strongest curvature, element at the floor, not only the convenient case. Exact solutions before other codes.
9. **Doubt the reference too.** Its mesh, damping, box and boundary conditions are choices. Compare it with exact statics of its own slip.
10. **Freeze what runs.** Private copy of the program for a series; never edit a script or rebuild a program in use; a fresh directory for each run; no wildcard deletes in shared places; count threads and memory before starting.
11. **No interim numbers as results.** Report when the run has ended, its return code and end time are checked, and the number has been computed again independently for anything that is to be published or acted upon.

## 2. The cases

| what happened | how it was found | rule |
|---|---|---|
| sem2dpack "half step" at 30 degrees had the normal step: the mesh generator already lowers the Courant number there; only the damping had changed (12-28) | input files compared before the report went out, after two interim messages | 1, 11 |
| 30 degree normal fault "moves towards ours with the mesh" was reported as evidence; a finer mesh did not continue it, the interval scatters by 15 yr (12-27) | third mesh, runs from disturbed states | 4, 6 |
| aging law "agrees to 0.42 percent" at 10 s: two errors of about 1 percent cancelled (12-28) | our time step reduced | 2, 4, 5 |
| event 2 of two codes compared with "before" records at different times (12-28) | slip deficit did not fit the interval | 3 |
| last value of one code repeated beyond its end time and compared (12-28) | differences grew only after 13 s | 3 |
| sem2dpack's growing elements next to the fault send waves back: 0.1 to 0.5 MPa and 1 to 5 cm; refining along the fault did not show it (12-27) | stress along the fault 3 to 7 s after the pulse | 4, 5, 9 |
| gap opening in sem2dpack made normal stress rough and moved event 2 by 23 yr (12-26) | normal stress against the exact statics of its own slip | 5, 9 |
| tables with a reflected head wave missing, windows cut too early, near-surface elements badly integrated: all invisible at 90 degrees, growing towards the shallow dips of Cascadia (12-20 to 12-24) | exact Laplace integral over random element pairs; dips of 30 and 15 degrees | 8 |
| flipping slip rate on a PD07 splay first explained by the second-order step, in fact the missing normal-stress floor (12-23) | the step order was switched, the flipping stayed | 7 |
| DWN tables "settled" from two agreeing settings, the third disagreed (12-24) | third setting | 4 |
| event 2 at 30 degrees: 0.97 m at two element sizes, 0.2 m when resolved (12-25) | third size, other time steps | 4 |
| Thomas et al.: period of 122 yr read from a traced figure was wrong; a figure compared with a run at another shear modulus (12-22, 12-23) | first two ruptures matched one by one | 3, 9 |
| splays turned by 180 degrees by the resampling tool, all PD06 and PD07 runs void (12-22) | initial stress plotted against position | 3, 8 |
| a run's log lost because its start script was edited while in use (12-27) | return code | 10 |
| 3-D TPV10 "agrees" with 3.14 against 3.07 m: with a wider surface patch the slip goes to 4.9 m; one setting that happened to fit (2026-10-25, found 12-28) | the patch width varied | 4, 5 |
| runs with hmmvp on several ranks stopped now and then with "load failed": the root removed the file before all ranks had read it; seen as chance failures (12-28) | the same start repeated 20 times on 2, 4, 8 ranks: 35 of 60 failed | 7, 10 |
| two runs lost without a message to memory; walter overloaded (12-22, 12-26) | load and memory looked at afterwards | 10 |

## 3. Before a result is reported

settings read back from the output; both runs complete (return code, end time); same definition and window; three sizes or "not converged" said; second quantity looked at; largest outlier looked at; cause tested or marked untested; number computed twice.

## Added 2027-01-02

- **Judge a run when it has ended, not when its first phase has.** s9535: "the splays do not break" was reported after the megathrust phase; splay 1 broke 11 hours and splay 2 5.7 years later in the same run.
- **A correlation is a reason for a test, not a result.** In 12 events the splays broke if and only if the megathrust event started deep. Exchanging megathrust and splay states between runs (start_state.py --splays) showed that depth alone is not enough: the stress on the splays counts as much.
- **Look at the end of long runs separately.** Cycles can take more than 10,000 yr to settle; means over the first part depend on the time step.
- **After a change to a header, check that every object was rebuilt.** An object with an older struct reads wrong members without a message. The makefile now lists the headers for all of rsf_solve; the sign was a checkpoint file that had become smaller.
- **Time a change on an idle machine, alternating old and new.** On a shared one the same run took 32 and 58 s, and a speed-up of a third that was first noted did not exist.
- **Every process started by a script gets OMP_NUM_THREADS.** Eight ranks without it put a load of 400 on walter.
