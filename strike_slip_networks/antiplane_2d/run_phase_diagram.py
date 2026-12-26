#!/usr/bin/env python3
"""
run_phase_diagram.py [--ncpus N] [--dir slip_space] [options]: the runs for
regime (phase) diagrams of the Cattania setup (her S1 settings, as
run_slip_space.py) for the aging law, the slip law and two state
variables, W/L_inf from 1 to 512 in steps of about 2^(1/2) against a/b
from 0.1 to 0.875, run concurrently so that all N cores are busy.

Scheduling: every run gets np = min(--maxnp, max(1, cells/--cells_per_rank))
MPI ranks; runs are started largest first (or smallest first with
--order small) whenever enough cores are free, and other runs fill the
remaining cores. Cores used by rsf_solve processes this driver did not
start (other drivers, or runs still going from an earlier start) are
counted as busy. Before each start the state of the run is checked again
and the run is claimed through <run>.lock, so other drivers on the same
directory (also run_slip_space.py) are not disturbed. Finished runs are
skipped, runs stopped by a signal are continued from their checkpoint,
runs stopped without a checkpoint are moved to <run>.failed.<n> (kept
for inspection) and run again. Directory names si_<law>_b<b>_ab<a/b>_X<X> as in
run_slip_space.py, so existing runs are reused.

Plan (per law the W/L_inf range brackets the onset of partial ruptures
found so far, see README.md, with a margin; runs above --maxcells cells
are left out):
  W/L_inf 1 1.4 2 2.8 4 5.7 8 11 16 23 32 45 64 90 128 181 256 362 512
  a/b     0.1 0.2 0.3 0.4 0.5 0.625 0.75 0.875, b 0.02
  aging   W/L_inf up to 128
  slip    W/L_inf up to 512
  two     W/L_inf up to 512 (dc1/dc2 0.048, b2/b1 0.84)
  plus b 0.01 for the slip law at a/b 0.3 and 0.5, W/L_inf 16 to 512

  --ncpus N          cores to use (default: all, os.cpu_count())
  --maxnp 16         most MPI ranks per run
  --cells_per_rank 125
  --maxcells 8000
  --laws aging slip two
  --cycles 30
  --dir slip_space
  --order large      start the largest (default) or the smallest runs first
  --xmax 512         leave out larger W/L_inf (all laws)
  --plan grid        grid: the plan above; convergence: the resolution test,
                     pairs of runs on both sides of the onset of partial
                     ruptures (slip and aging law) and two-state cases
                     that gave periods above 1 (see CONV below); use with
                     --cmin and --c1min and a separate --dir
  --cmin 7.7         cells per min(L_inf, L_b)
  --c1min 0          two state variables: cells per L_b1 (gen_antiplane.py)
  --seed 1           seed and relative amplitude of the initial velocity
  --ic_amp 0.001     perturbation; use a separate --dir for other values
  --x X ...          these W/L_inf instead of those of the plan (grid only)
  --list FILE        aging-law, slip-law, ... runs (--laws) at the a/b, b and
                     W/L_inf in the first three columns of FILE instead of
                     those of the plan
  --only NAME ...    only these runs of the plan, by directory name
  --rsf_opts ""      more options for rsf_solve, given as one string with =,
                     e.g. --rsf_opts="-use_hmatrix 3 -hacapk_ztol 1e-6"
                     (compressed interaction matrix, for large runs); use a
                     separate --dir, existing runs are not checked for it
  --gen_opts ""      likewise for gen_antiplane.py, e.g. the ratios of the two
                     state variables, --gen_opts="--b2_b1 1 --rho 0.2"
  --coarse_ok        also start runs that check_runs.py flags as under-resolved
                     (slip law: use --cmin 15.4; two state variables: --c1min);
                     without it they are listed and not started
  --redo_coarse      move runs whose cells are more than 2 percent larger
                     than now requested to <dir>/superseded and run them
                     again (without it they are listed and left alone)
  --dry              list the runs and their ranks without running
"""
import argparse
import glob
import os
import shutil
import subprocess
import time

import check_runs

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--ncpus", type=int, default=os.cpu_count())
p.add_argument("--maxnp", type=int, default=16)
p.add_argument("--cells_per_rank", type=int, default=125)
p.add_argument("--maxcells", type=int, default=0, help="0: 8000 for the grid, 10000 for the convergence plan")
p.add_argument("--laws", nargs="+", default=["aging", "slip", "two"])
p.add_argument("--cycles", type=float, default=30.0)
p.add_argument("--dir", default="slip_space")
p.add_argument("--dry", action="store_true")
p.add_argument("--checkpoint_wall", type=float, default=120.0)
p.add_argument("--order", choices=("large", "small"), default="large",
               help="start the largest (default) or the smallest runs first")
p.add_argument("--plan", choices=("grid", "convergence"), default="grid")
p.add_argument("--xmax", type=float, default=512.0)
p.add_argument("--cmin", type=float, default=7.7)
p.add_argument("--c1min", type=float, default=0.0)
p.add_argument("--seed", type=int, default=1)
p.add_argument("--ic_amp", type=float, default=1e-3)
p.add_argument("--only", nargs="+", default=[])
p.add_argument("--x", nargs="+", type=float, default=[])
p.add_argument("--list", default="")
p.add_argument("--rsf_opts", default="")
p.add_argument("--gen_opts", default="")
p.add_argument("--redo_coarse", action="store_true")
p.add_argument("--coarse_ok", action="store_true")
a = p.parse_args()
if a.maxcells <= 0:
    a.maxcells = 10000 if a.plan == "convergence" else 8000
sdir = os.path.dirname(os.path.abspath(__file__))
FAC = {"aging": 1.0, "slip": 2.0, "two": 4.0}
XS = (1, 1.4, 2, 2.8, 4, 5.7, 8, 11, 16, 23, 32, 45, 64, 90, 128, 181, 256, 362, 512)
ABS = (0.1, 0.2, 0.3, 0.4, 0.5, 0.625, 0.75, 0.875)
if a.x:
    XS = tuple(a.x)
if a.list:
    LIST = [tuple(float(q) for q in line.split()[:3]) for line in open(a.list) if line.strip() and line[0] != "#"]
XMAX = {"aging": 128, "slip": 512, "two": 512}
# convergence plan: (law, b, a/b, W/L_inf values)
CONV = (("slip", 0.02, 0.625, (90, 128)), ("slip", 0.02, 0.4, (181, 256)), ("slip", 0.01, 0.3, (181, 256)),
        ("aging", 0.02, 0.1, (32, 45)), ("aging", 0.02, 0.5, (11, 16)), ("aging", 0.02, 0.75, (5.7, 8)),
        ("two", 0.02, 0.3, (16, 32)), ("two", 0.02, 0.5, (23, 45)), ("two", 0.02, 0.75, (4, 11)))
rsf_solve, mpirun = "rsf_solve", "mpirun"
cfg = os.path.join(sdir, "..", "config.sh")
if os.path.exists(cfg):
    for line in open(cfg):
        if line.startswith("rsf_solve="):
            rsf_solve = line.split("=", 1)[1].strip().strip('"')
        if line.startswith("mpirun="):
            mpirun = line.split("=", 1)[1].strip().strip('"')


def plan():
    if a.list:
        return sorted((law, b, ab, x) for law in a.laws for ab, b, x in LIST if x <= a.xmax)
    if a.plan == "convergence":
        return sorted((law, b, ab, x) for law, b, ab, xs in CONV for x in xs if law in a.laws and x <= a.xmax)
    jobs = []
    for law in a.laws:
        for ab in ABS:
            for x in XS:
                if x <= XMAX[law] or a.x:
                    jobs.append((law, 0.02, ab, x))
    if "slip" in a.laws:
        for ab in (0.3, 0.5):
            for x in XS:
                if 16 <= x <= 512:
                    jobs.append(("slip", 0.01, ab, x))
    return sorted(set(j for j in jobs if j[3] <= a.xmax))


def name(law, b, ab, x):
    return "si_%s_b%g_ab%g_X%g" % (law, b, ab, x)


def gen(law, b, ab, x, out):
    cmd = ["python3", os.path.join(sdir, "gen_antiplane.py"), "cattania", "%g" % x, "--law", law, "--b", "%g" % b,
           "--a_over_b", "%g" % ab, "--cmin", "%g" % a.cmin, "--c1min", "%g" % a.c1min, "--seed", "%i" % a.seed,
           "--ic_amp", "%g" % a.ic_amp, "--out", out] + a.gen_opts.split()
    w = subprocess.run(cmd, capture_output=True, text=True).stdout.split()
    return int(w[w.index("VW") - 1]) + int(w[w.index("VS") - 1])


def settings(d):
    """cell size, seed and perturbation amplitude of the input in d (runs
    made before these were written used seed 1 and 0.001), None if unknown"""
    try:
        w = open(os.path.join(d, "params.txt")).read().split()
    except OSError:
        return None
    v = dict(zip(w[::2], w[1::2]))
    return float(v["ds"]), int(v.get("seed", 1)), float(v.get("ic_amp", 1e-3))


def mismatch(d, ref):
    """how the existing run d differs from what is requested now (input in
    ref): '' (same, or finer cells), 'coarse' or 'other'"""
    s, r = settings(d), settings(ref)
    if s is None:
        return ""
    if s[1:] != r[1:]:
        return "other"
    if s[0] > 1.02 * r[0]:
        return "coarse"
    # a finished run with finer cells is kept, an unfinished one cannot be
    # continued with another number of cells
    return "other" if s[0] < 0.98 * r[0] and status(d) != "finished" else ""


def running_dirs():
    out = set()
    for pid in os.listdir("/proc"):
        if not pid.isdigit():
            continue
        try:
            cmd = open("/proc/%s/cmdline" % pid, "rb").read().split(b"\0")
            if cmd and os.path.basename(cmd[0].decode(errors="ignore")) == "rsf_solve":
                out.add(os.path.realpath(os.readlink("/proc/%s/cwd" % pid)))
        except OSError:
            continue
    return out


def status(d):
    if not os.path.isdir(d):
        return "new"
    try:
        lines = open(os.path.join(d, "rsf_solve.log")).read().splitlines()
    except OSError:
        return "failed"
    if not lines:
        return "failed"
    tail = lines[-3:]
    if tail[-1].startswith("wall") and not any("non-zero status" in t or "terminated by signal" in t for t in tail):
        return "finished"
    # stopped before the end, by a signal or an error (PETSc catches signals
    # and exits with a non-zero status): continue from the checkpoint if
    # there is one, otherwise start again
    return "killed" if os.path.exists(os.path.join(d, "rsf_checkpoint.bin")) else "failed"


def lock(d):
    fn = d + ".lock"
    for attempt in range(2):
        try:
            fd = os.open(fn, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            os.write(fd, b"%i\n" % os.getpid())
            os.close(fd)
            return True
        except FileExistsError:
            try:
                pid = int(open(fn).read().split()[0])
                os.kill(pid, 0)
                return False
            except (ValueError, IndexError, ProcessLookupError):
                os.remove(fn)
            except PermissionError:
                return False
    return False


def start(d, job, np_, restart):
    """generate the input and launch the run in the background"""
    law, b, ab, x = job
    gen(law, b, ab, x, d)
    t = float(open(os.path.join(d, "params.txt")).read().split("t_est_yr")[1].split()[0])
    opts = open(os.path.join(d, "run.opts")).read().split()
    opts += ["-stop_time_yr", repr(a.cycles * t), "-rtol", "1e-5", "-ts_rk_type", "3bs", "-dt_monitor_yr",
             repr(t / 20), "-rdx_monitor", "0.1", "-rsf_catalog", "-vel_event", "0.1", "-rsf_stations", "stations.in",
             "-rsf_station_dt_yr", repr(t / 500), "-rsf_station_vdense", "1e-3", "-rsf_checkpoint_wall",
             repr(a.checkpoint_wall)] + a.rsf_opts.split()
    if restart:
        opts += ["-rsf_restart", "rsf_checkpoint.bin"]
    cmd = ["/usr/bin/time", "-f", "wall %e s"]
    if np_ > 1:
        cmd += mpirun.split() + ["-np", str(np_)]
    log = open(os.path.join(d, "rsf_solve.log"), "w")
    return subprocess.Popen(cmd + [rsf_solve] + opts, cwd=d, stdout=log, stderr=subprocess.STDOUT), log


os.makedirs(a.dir, exist_ok=True)
os.chdir(a.dir)
busy = running_dirs()
todo = []
for job in plan():
    d = name(*job)
    if a.only and d not in a.only:
        continue
    if os.path.realpath(d) in busy:
        continue
    tmp = "/tmp/phase_ncells_%i" % os.getpid()
    n = gen(*job, tmp)
    if n > a.maxcells:
        continue
    c, c1, bad = check_runs.resolution(tmp)
    if bad and not a.coarse_ok:
        print("%-36s under-resolved, not started: %.1f cells per min(L_inf, L_b)%s (%s)" %
              (d, c, ", %.1f per L_b1" % c1 if c1 == c1 else "", ",".join(bad)), flush=True)
        continue
    mm = mismatch(d, tmp)
    if mm == "coarse" and a.redo_coarse:
        print("%-36s has %.3g m cells, %.3g m requested: %s" % (d, settings(d)[0], settings(tmp)[0],
              "to be redone" if a.dry else "moved to superseded/"), flush=True)
        if not a.dry:
            if not lock(d):
                continue
            os.makedirs("superseded", exist_ok=True)
            k = len(glob.glob(os.path.join("superseded", d + ".*")))
            os.rename(d, os.path.join("superseded", "%s.%i" % (d, k + 1)))
            os.remove(d + ".lock")
    elif mm:
        print("%-36s %s, left alone: %s" % (d, status(d), "coarser cells than requested (--redo_coarse)"
              if mm == "coarse" else "made with other settings, use another --dir"), flush=True)
        continue
    elif status(d) == "finished":
        continue
    np_ = min(a.maxnp, a.ncpus, max(1, n // a.cells_per_rank))
    todo.append((n * FAC[job[0]] * job[3] ** 0.5, d, job, n, np_))
todo.sort(reverse=(a.order == "large"))
print("%i runs to do on %i cores (%s first):" % (len(todo), a.ncpus, "largest" if a.order == "large" else "smallest"),
      flush=True)
for cost, d, job, n, np_ in todo:
    print("  %-36s %-8s %5i cells, %2i ranks" % (d, status(d), n, np_), flush=True)
if a.dry:
    raise SystemExit
running = {}                            # d -> (process, log, np, job)


def ranks_elsewhere():
    """rsf_solve processes not started by this driver (other drivers, or
    runs left over from an earlier start of this one), so that the cores
    they use are not handed out again"""
    mine = set(os.path.realpath(d) for d in running)
    n = 0
    for pid in os.listdir("/proc"):
        if not pid.isdigit():
            continue
        try:
            cmd = open("/proc/%s/cmdline" % pid, "rb").read().split(b"\0")
            if cmd and os.path.basename(cmd[0].decode(errors="ignore")) == "rsf_solve" and \
               os.path.realpath(os.readlink("/proc/%s/cwd" % pid)) not in mine:
                n += 1
        except OSError:
            continue
    return n


skip = set()
while todo or running:
    free = a.ncpus - sum(v[2] for v in running.values()) - ranks_elsewhere()
    for item in list(todo):
        cost, d, job, n, np_ = item
        if np_ > free:
            continue
        todo.remove(item)
        if os.path.realpath(d) in running_dirs() or not lock(d):
            print("%-36s running elsewhere, left alone" % d, flush=True)
            continue
        st = status(d)
        if st == "finished":
            os.remove(d + ".lock")
            continue
        if st == "killed":
            k = len(glob.glob(os.path.join(d, "rsf_solve.log.*")))
            shutil.copy(os.path.join(d, "rsf_solve.log"), os.path.join(d, "rsf_solve.log.%i" % (k + 1)))
        elif st == "failed":
            k = len(glob.glob(d + ".failed.*"))
            os.rename(d, "%s.failed.%i" % (d, k + 1))      # kept for inspection
        proc, log = start(d, job, np_, st == "killed")
        running[d] = (proc, log, np_, job)
        free -= np_
        print("%s  started %-36s %2i ranks (%s), %i cores free, %i waiting" %
              (time.strftime("%m-%d %H:%M"), d, np_, st, free, len(todo)), flush=True)
    for d in list(running):
        proc, log, np_, job = running[d]
        if proc.poll() is None:
            continue
        log.close()
        free += np_
        del running[d]
        os.remove(d + ".lock")
        tail = open(os.path.join(d, "rsf_solve.log")).read().splitlines()[-1:]
        print("%s  %s %-36s %s" % (time.strftime("%m-%d %H:%M"), "done  " if status(d) == "finished" else "FAILED",
                                    d, tail[0] if tail else "(empty log)"), flush=True)
    time.sleep(5)
print("PHASE_DIAGRAM_DONE", flush=True)
