#!/usr/bin/env python3
"""
run_phase_diagram.py [--ncpus N] [--dir slip_space] [options]: runs of gen_antiplane.py cattania for regime diagrams, W/L_inf against a/b,
for the aging law, the slip law and two state variables, started so that all N cores stay busy.

Scheduling: a run gets min(--maxnp, max(1, cells/--cells_per_rank)) MPI ranks. Runs are started largest first (--order) whenever enough
cores are free, and smaller ones fill the remaining cores. Cores used by rsf_solve processes that this driver did not start count as
busy. Each run is claimed by <run>.lock with the process id, so that several drivers can share a directory on one host; the lock does
not work between hosts. Finished runs are skipped, interrupted ones continue from their checkpoint, and those that failed without a
checkpoint are moved to <run>.failed.<n> and started again. Runs are named si_<law>_b<b>_ab<a/b>_X<W/L_inf>.

The plan (--plan grid) has W/L_inf from 1 to 512 in steps of about 2^(1/2) (SIZES), up to 128 for the aging law, a/b from 0.1 to 0.875
(RATIOS) and b 0.02, and b 0.01 for the slip law at a/b 0.3 and 0.5. --plan convergence is the resolution test: pairs of runs on both
sides of the onset of partial ruptures and two-state cases with periods above 1 (CONVERGENCE); use it with --cmin and --c1min and a
separate --dir. --x, --list and --only choose other or fewer runs. Under-resolved runs (check_runs.py) are not started.
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

import antiplane as pa
import check_runs as cr

HERE = os.path.dirname(os.path.abspath(__file__))
SIZES = (1, 1.4, 2, 2.8, 4, 5.7, 8, 11, 16, 23, 32, 45, 64, 90, 128, 181, 256, 362, 512)
RATIOS = (0.1, 0.2, 0.3, 0.4, 0.5, 0.625, 0.75, 0.875)
LARGEST = {"aging": 128, "slip": 512, "two": 512}
COST = {"aging": 1.0, "slip": 2.0, "two": 4.0}      # relative time per cell, for the order of the runs
# law, b, a/b, W/L_inf values
CONVERGENCE = (("slip", 0.02, 0.625, (90, 128)), ("slip", 0.02, 0.4, (181, 256)), ("slip", 0.01, 0.3, (181, 256)),
               ("aging", 0.02, 0.1, (32, 45)), ("aging", 0.02, 0.5, (11, 16)), ("aging", 0.02, 0.75, (5.7, 8)),
               ("two", 0.02, 0.3, (16, 32)), ("two", 0.02, 0.5, (23, 45)), ("two", 0.02, 0.75, (4, 11)))
WAIT_S = 5                                          # time between looks at the running programs


def arguments():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--ncpus", type=int, default=os.cpu_count(), help="cores to use, on the whole host (default: all)")
    p.add_argument("--maxnp", type=int, default=16, help="most MPI ranks per run")
    p.add_argument("--cells_per_rank", type=int, default=125)
    p.add_argument("--maxcells", type=int, default=0, help="leave out larger runs (default 8000, 10000 for the convergence plan)")
    p.add_argument("--laws", nargs="+", default=["aging", "slip", "two"])
    p.add_argument("--cycles", type=float, default=30.0, help="run length in recurrence estimates (gen_antiplane.py)")
    p.add_argument("--dir", default="slip_space")
    p.add_argument("--order", choices=("large", "small"), default="large", help="start the largest (default) or the smallest runs first")
    p.add_argument("--plan", choices=("grid", "convergence"), default="grid")
    p.add_argument("--xmax", type=float, default=512.0, help="leave out larger W/L_inf")
    p.add_argument("--x", nargs="+", type=float, default=[], help="these W/L_inf instead of those of the plan (grid only)")
    p.add_argument("--list", default="", help="file with a/b, b and W/L_inf in the first three columns: these runs instead of the plan")
    p.add_argument("--only", nargs="+", default=[], help="only these runs of the plan, by directory name")
    p.add_argument("--cmin", type=float, default=7.7, help="cells per min(L_inf, L_b); slip law: 15.4 or more")
    p.add_argument("--c1min", type=float, default=0.0, help="two state variables: cells per L_b1")
    p.add_argument("--seed", type=int, default=1, help="seed of the initial perturbation; other values need another --dir")
    p.add_argument("--ic_amp", type=float, default=1e-3, help="relative amplitude of the initial perturbation; likewise")
    p.add_argument("--rsf_opts", default="", help='more options for rsf_solve as one string, --rsf_opts="-use_hmatrix 4 -hmmvp_tol 1e-9"; '
                   "existing runs are not checked for them")
    p.add_argument("--gen_opts", default="", help='likewise for gen_antiplane.py, --gen_opts="--b2_b1 1 --rho 0.2"')
    p.add_argument("--checkpoint_wall", type=float, default=120.0, help="seconds between checkpoints")
    p.add_argument("--coarse_ok", action="store_true", help="also start runs that check_runs.py flags as under-resolved")
    p.add_argument("--redo_coarse", action="store_true",
                   help="move runs with cells more than 2 percent larger than requested to <dir>/superseded and run them again "
                        "(default: listed and left alone)")
    p.add_argument("--dry", action="store_true", help="list the runs and their ranks only")
    a = p.parse_args()
    tolerance = re.search(r"-hmmvp_tol\s+(\S+)", a.rsf_opts)
    if tolerance and float(tolerance.group(1)) > 1.2e-6:
        print("run_phase_diagram.py: WARNING: -hmmvp_tol %s stores the matrix in single precision, which can give false partial ruptures; "
              "use 1e-9 (../../test_hmatrix/README.md)" % tolerance.group(1), file=sys.stderr)
    if a.maxcells <= 0:
        a.maxcells = 10000 if a.plan == "convergence" else 8000
    return a


def programs():
    """rsf_solve and mpirun, from ../config.sh if there is one"""
    found = {"rsf_solve": "rsf_solve", "mpirun": "mpirun"}
    config = os.path.join(HERE, "..", "config.sh")
    if os.path.exists(config):
        for line in open(config):
            name, _, value = line.partition("=")
            if name in found:
                found[name] = value.strip().strip('"')
    return found["rsf_solve"], found["mpirun"]


def plan(a):
    """sorted (law, b, a/b, W/L_inf)"""
    if a.list:
        cases = [tuple(float(q) for q in w[:3]) for w in pa.read_table(a.list)]
        jobs = [(law, b, ab, x) for law in a.laws for ab, b, x in cases]
    elif a.plan == "convergence":
        jobs = [(law, b, ab, x) for law, b, ab, sizes in CONVERGENCE for x in sizes if law in a.laws]
    else:
        sizes = a.x or SIZES
        jobs = [(law, 0.02, ab, x) for law in a.laws for ab in RATIOS for x in sizes if a.x or x <= LARGEST[law]]
        if "slip" in a.laws:
            jobs += [("slip", 0.01, ab, x) for ab in (0.3, 0.5) for x in sizes if 16 <= x <= 512]
    jobs = {j for j in jobs if j[3] <= a.xmax}
    return sorted(j for j in jobs if not a.only or pa.run_name(*j) in a.only)


def write_input(a, job, out):
    """input of a run in the directory out; returns the number of cells"""
    law, b, ab, x = job
    subprocess.run(["python3", os.path.join(HERE, "gen_antiplane.py"), "cattania", "%g" % x, "--law", law, "--b", "%g" % b,
                    "--a_over_b", "%g" % ab, "--cmin", "%g" % a.cmin, "--c1min", "%g" % a.c1min, "--seed", "%i" % a.seed,
                    "--ic_amp", "%g" % a.ic_amp, "--out", out] + a.gen_opts.split(), stdout=subprocess.DEVNULL, check=True)
    p = pa.params(out)
    return int(p["nvw"] + p["nvs"])


def mismatch(d, new):
    """how the existing run d differs from the input in the directory new: "" (same, finished with finer cells, or no run), "coarse", or
    "other" (seed or amplitude, or unfinished with finer cells: it cannot be continued with another number of cells)"""
    if not os.path.exists(os.path.join(d, "params.txt")):
        return ""
    p, q = pa.params(d), pa.params(new)
    # runs made before these were written used seed 1 and 0.001
    if (p.get("seed", 1), p.get("ic_amp", 1e-3)) != (q["seed"], q["ic_amp"]):
        return "other"
    if p["ds"] > 1.02 * q["ds"]:
        return "coarse"
    return "other" if p["ds"] < 0.98 * q["ds"] and not pa.run_finished(d) else ""


def status(d):
    """new, finished, killed (has a checkpoint to continue from) or failed. PETSc catches signals and exits with a non-zero status, so
    that an interrupted run looks like one that failed"""
    if not os.path.isdir(d):
        return "new"
    if pa.run_finished(d):
        return "finished"
    log = os.path.join(d, "rsf_solve.log")
    started = os.path.exists(log) and os.path.getsize(log) > 0
    return "killed" if started and os.path.exists(os.path.join(d, "rsf_checkpoint.bin")) else "failed"


def running_dirs():
    """working directory of each rsf_solve process (rank) on this host"""
    out = []
    for pid in filter(str.isdigit, os.listdir("/proc")):
        try:
            cmd = open("/proc/%s/cmdline" % pid, "rb").read().split(b"\0")
            if os.path.basename(cmd[0].decode(errors="ignore")) == "rsf_solve":
                out.append(os.path.realpath(os.readlink("/proc/%s/cwd" % pid)))
        except OSError:                     # ended in the meantime, or of another user
            continue
    return out


def lock(d):
    """claim the run d; False if a living process has it. The lock of a process that has ended is removed"""
    fn = d + ".lock"
    for _ in range(2):
        try:
            fd = os.open(fn, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            os.write(fd, b"%i\n" % os.getpid())
            os.close(fd)
            return True
        except FileExistsError:
            try:
                os.kill(int(open(fn).read().split()[0]), 0)
                return False
            except (ValueError, IndexError, ProcessLookupError):
                os.remove(fn)
            except PermissionError:
                return False
    return False


def unlock(d):
    os.remove(d + ".lock")


def set_aside(d, target):
    """rename d to target.<n> with the next free n"""
    os.rename(d, "%s.%i" % (target, len(glob.glob(target + ".*")) + 1))


def say(text, stamp=False):
    print((time.strftime("%m-%d %H:%M") + "  " if stamp else "") + text, flush=True)


def redo_coarse(a, d, new):
    """set aside the run d with cells larger than those in new; False if another process has it"""
    say("%-36s has %.3g m cells, %.3g m requested: %s" %
        (d, pa.params(d)["ds"], pa.params(new)["ds"], "to be redone" if a.dry else "moved to superseded/"))
    if a.dry:
        return True
    if not lock(d):
        return False
    os.makedirs("superseded", exist_ok=True)
    set_aside(d, os.path.join("superseded", d))
    unlock(d)
    return True


def runs_to_do(a):
    """[(directory, job, cells, ranks)] of the runs that are not finished and not running, in the order in which they are started"""
    busy = set(running_dirs())
    todo = []
    with tempfile.TemporaryDirectory() as tmp:
        for job in plan(a):
            d = pa.run_name(*job)
            if os.path.realpath(d) in busy:
                continue
            n = write_input(a, job, tmp)
            if n > a.maxcells:
                continue
            cells, cells1, flags = cr.resolution(tmp)
            if flags and not a.coarse_ok:
                say("%-36s under-resolved, not started: %.1f cells per min(L_inf, L_b)%s (%s)" %
                    (d, cells, ", %.1f per L_b1" % cells1 if cells1 == cells1 else "", ",".join(flags)))
                continue
            difference = mismatch(d, tmp)
            if difference == "coarse" and a.redo_coarse:
                if not redo_coarse(a, d, tmp):
                    continue
            elif difference:
                say("%-36s %s, left alone: %s" % (d, status(d), "coarser cells than requested (--redo_coarse)" if difference == "coarse"
                                                  else "made with other settings, use another --dir"))
                continue
            elif status(d) == "finished":
                continue
            todo.append((d, job, n, min(a.maxnp, a.ncpus, max(1, n // a.cells_per_rank))))
    todo.sort(key=lambda run: (run[2] * COST[run[1][0]] * run[1][3] ** 0.5, run), reverse=a.order == "large")
    return todo


def launch(a, d, job, ranks, restart):
    """write the input and start the run in the background; returns the process and its log file"""
    write_input(a, job, d)
    t = pa.params(d)["t_est_yr"]
    rsf_solve, mpirun = programs()
    cmd = ["/usr/bin/time", "-f", "wall %e s"] + (mpirun.split() + ["-np", str(ranks)] if ranks > 1 else [])
    cmd += [rsf_solve] + open(os.path.join(d, "run.opts")).read().split()
    cmd += ["-stop_time_yr", repr(a.cycles * t), "-rtol", "1e-5", "-ts_rk_type", "3bs", "-dt_monitor_yr", repr(t / 20), "-rdx_monitor", "0.1",
            "-rsf_catalog", "-vel_event", "0.1", "-rsf_stations", "stations.in", "-rsf_station_dt_yr", repr(t / 500), "-rsf_station_vdense", "1e-3",
            "-rsf_checkpoint_wall", repr(a.checkpoint_wall)] + a.rsf_opts.split()
    if restart:
        cmd += ["-rsf_restart", "rsf_checkpoint.bin"]
    log = open(os.path.join(d, "rsf_solve.log"), "w")
    return subprocess.Popen(cmd, cwd=d, stdout=log, stderr=subprocess.STDOUT), log


def start(a, d, job, ranks):
    """start or continue the run d; returns its state before, the process and the log file, None if it is running or finished elsewhere"""
    if os.path.realpath(d) in running_dirs() or not lock(d):
        say("%-36s running elsewhere, left alone" % d)
        return None
    before = status(d)
    if before == "finished":
        unlock(d)
        return None
    if before == "killed":
        log = os.path.join(d, "rsf_solve.log")
        shutil.copy(log, "%s.%i" % (log, len(glob.glob(log + ".*")) + 1))
    elif before == "failed":
        set_aside(d, d + ".failed")         # kept for inspection
    return (before,) + launch(a, d, job, ranks, before == "killed")


def finish(d, log):
    """report on a run that has ended"""
    log.close()
    unlock(d)
    tail = open(log.name).read().splitlines()[-1:]
    say("%s %-36s %s" % ("done  " if status(d) == "finished" else "FAILED", d, tail[0] if tail else "(empty log)"), True)


def main():
    a = arguments()
    if a.list:
        a.list = os.path.abspath(a.list)
    os.makedirs(a.dir, exist_ok=True)
    os.chdir(a.dir)
    todo = runs_to_do(a)
    say("%i runs to do on %i cores (%s first):" % (len(todo), a.ncpus, "largest" if a.order == "large" else "smallest"))
    for d, _, n, ranks in todo:
        say("  %-36s %-8s %5i cells, %2i ranks" % (d, status(d), n, ranks))
    if a.dry:
        return
    running = {}                            # directory -> process, log file, ranks
    while todo or running:
        mine = set(os.path.realpath(d) for d in running)
        elsewhere = sum(d not in mine for d in running_dirs())
        free = a.ncpus - sum(ranks for _, _, ranks in running.values()) - elsewhere
        for run in list(todo):
            d, job, _, ranks = run
            if ranks > free:
                continue
            todo.remove(run)
            started = start(a, d, job, ranks)
            if started is None:
                continue
            before, process, log = started
            running[d] = process, log, ranks
            free -= ranks
            say("started %-36s %2i ranks (%s), %i cores free, %i waiting" % (d, ranks, before, free, len(todo)), True)
        for d, (process, log, _) in list(running.items()):
            if process.poll() is not None:
                del running[d]
                finish(d, log)
        time.sleep(WAIT_S)
    say("PHASE_DIAGRAM_DONE")


if __name__ == "__main__":
    main()
