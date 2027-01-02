#!/usr/bin/env python3
"""
start_sets.py directory ... [--cores N] [--dry | --check]: start the sets of runs of sets.txt (all: every set); finished runs are skipped
(run_phase_diagram.py). The dense matrix is used up to DENSE cells, the hmmvp H-matrix above.

--dry lists the runs that are missing. --check makes the input of each run again and compares it with the one in its directory: friction,
start and options have to be equal, the depths to the nine digits that were written until 2026-12-30. An old run may have one more cell at the
lower end of the creeping part, as the number of cells was rounded up after a rounding error.

The runs in these directories were made with an H-matrix tolerance of 1e-3 (some with HACApK) and the time steps of then, 3bs with 1e-5.
New runs get 1e-9, which matters next to an onset, and 5dp with 1e-7 (../../../test_hmatrix/README.md, ../accuracy/README.md). To repeat one
of the old runs with its own input use exact_geometry.sh.
"""
import argparse
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np

TOP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, TOP)
import antiplane as pa              # noqa: E402

DENSE, LARGEST = 1500, 60000        # cells
HMATRIX = "-use_hmatrix 4 -hmmvp_tol 1e-9"


def read_sets():
    """[(directory, law, cells, cells per L_b1, recurrences, seed, amplitude, generator options,
    solver options, [(a/b, b, W/L_inf)])]"""
    out = []
    for line in open(os.path.join(TOP, "runs", "sets.txt")):
        if line.startswith("#") or not line.strip():
            continue
        directory, law, cells, cells1, recurrences, start, options, solver, cases = (w.strip() for w in line.split("|"))
        seed, amplitude = ("1", "0.001") if start == "-" else start.split(",")
        runs = []
        for word in cases.split():
            head, sizes = word.split(":")
            b, ratios = head.split("@") if "@" in head else ("0.02", head)
            runs += [(ab, b, x) for ab in ratios.split(",") for x in sizes.split(",")]
        out.append((directory, law, cells, cells1, recurrences, seed, amplitude, "" if options == "-" else options,
                    "" if solver == "-" else solver, runs))
    return out


def start(one, cores, dry):
    """run_phase_diagram.py for one line of the table, small runs with the dense matrix first"""
    directory, law, cells, cells1, recurrences, seed, amplitude, options, solver, runs = one
    with tempfile.NamedTemporaryFile("w", suffix=".txt") as cases:
        cases.writelines("%s %s %s\n" % r for r in runs)
        cases.flush()
        command = [os.path.join(TOP, "run_phase_diagram.py"), "--dir", directory, "--laws", law, "--list", cases.name, "--xmax", "1000",
                   "--cmin", cells, "--c1min", cells1, "--cycles", recurrences, "--seed", seed, "--ic_amp", amplitude, "--ncpus", str(cores),
                   "--maxnp", "8", "--order", "small", "--gen_opts=" + options] + ["--dry"] * dry
        if not dry:
            subprocess.run(command + ["--maxcells", str(DENSE), "--rsf_opts=" + solver], check=True, cwd=TOP)
        subprocess.run(command + ["--maxcells", str(LARGEST), "--rsf_opts=" + HMATRIX + " " + solver], check=True, cwd=TOP)


def differences(one, run):
    """names of the input files of a run that differ from those made with the settings of the table"""
    directory, law, cells, cells1, _, seed, amplitude, options, _, _ = one
    ab, b, x = run
    old = os.path.join(TOP, directory, pa.run_name(law, float(b), float(ab), float(x)))
    if not os.path.isdir(old):
        return old, ["no such run"]
    with tempfile.TemporaryDirectory() as new:
        subprocess.run([os.path.join(TOP, "gen_antiplane.py"), "cattania", x, "--law", law, "--b", b, "--a_over_b", ab, "--cmin", cells, "--c1min",
                        cells1, "--seed", seed, "--ic_amp", amplitude, "--out", new] + options.split(), check=True, stdout=subprocess.DEVNULL)
        bad = [f for f, tolerance in (("geom.in", 1e-7), ("rsf.dat", 0), ("ic.in", 1e-9), ("stations.in", None), ("run.opts", None), ("law.in", 0))
               if not same(os.path.join(old, f), os.path.join(new, f), tolerance)]
    return old, bad


def same(old, new, tolerance):
    """equal files, or equal numbers within a relative tolerance; a file that is missing in both is equal"""
    if not (os.path.exists(old) and os.path.exists(new)):
        return os.path.exists(old) == os.path.exists(new)
    if tolerance is None:
        return open(old).read().split() == open(new).read().split()
    x, y = np.loadtxt(old, ndmin=1), np.loadtxt(new, ndmin=1)
    if len(x) == len(y) + 1:
        x = x[:-1]
    return x.shape == y.shape and bool(np.all(np.abs(x - y) <= tolerance * np.abs(y)))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("directory", nargs="+")
    p.add_argument("--cores", type=int, default=32, help="budget of the whole host (default 32)")
    p.add_argument("--dry", action="store_true")
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    table = read_sets()
    unknown = set(a.directory) - {one[0] for one in table} - {"all"}
    if unknown:
        p.error("not in sets.txt: " + " ".join(sorted(unknown)))
    chosen = [one for one in table if "all" in a.directory or one[0] in a.directory]
    if not a.check:
        for one in chosen:
            start(one, a.cores, a.dry)
        return 0
    jobs = [(one, run) for one in chosen for run in one[-1]]
    with ThreadPoolExecutor(min(16, a.cores)) as pool:
        results = list(pool.map(lambda job: differences(*job), jobs))
    bad = [(d, files) for d, files in results if files]
    for d, files in bad:
        print("%s: %s" % (os.path.relpath(d, TOP), ", ".join(files)))
    print("%i runs checked, %i differ" % (len(results), len(bad)))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
