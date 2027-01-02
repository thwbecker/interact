#!/usr/bin/env python3
"""
compare_programs.py old new directory [case ...]: two versions of rsf_solve on the same small quasi-dynamic problems, to show that a change of
the program leaves the results as they are. Takes about a minute on 14 cores; one line per case: numbers of events, relative differences of
the first and last event time, largest differences of the events (friction, stress drop, slip) and of a station up to the first event.

Fault: 30 km long in 150 cells, in-plane, a/b 0.67 in the middle 16 km, velocity strengthening outside. CASES has the five evolution laws, two state
variables, -imex, a dipping fault whose normal stress changes, the floor of the normal stress, the limit of the slip rate in the domain check, the
H-matrix and the default time steps. Without a case all are run, and two of them on three ranks too. Event times agree to about 1e-9 to 1e-6
between correct versions, as rounding errors grow little with a creeping part (README.md); equal programs on one rank give zeros.
"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

CELL, N = 200.0, 150                                        # m, cells
B, F0, V0, VPL, SIGMA = 0.015, 0.6, 1e-6, 1e-9, 50e6
COMMON = ("-rsf_file ../rsf.dat -rsf_ic_file ../ic.in -dc 0.016 -sigma_init 50e6 -v0 1e-6 -vpl 1e-9 -shear_modulus 3.24e10 -s_wave_speed 3464 "
          "-vel_event 1e-3 -dt_monitor_yr 5 -rsf_catalog -rsf_stations ../stations.in -rsf_station_dt_yr 1 -rsf_station_vdense 1e-4 -use_hmatrix 0 ")
FLAT = "-geom_file ../geom.in -full_space 1 "
DIP = "-geom_file ../geom_dip.in -calc_sigma_dot 1 "
EXPLICIT = "-rtol 1e-8 -f0 0.6 -stop_time_yr 190 "
IMEX = "-imex -rtol 1e-5 -f0 0.6 -stop_time_yr 100 "
CASES = {
    "aging": FLAT + EXPLICIT,
    "slip": FLAT + EXPLICIT + "-state_law 2",
    "prz": FLAT + IMEX + "-state_law 3",
    "sato": FLAT + EXPLICIT + "-state_law 4",
    "kato_tullis": FLAT + EXPLICIT + "-state_law 5",
    "two_state": FLAT + EXPLICIT + "-state_law 2 -rsf_two_state 1 -rsf_b2 0.005 -rsf_dc2 0.05",
    "imex": FLAT + IMEX,
    "dip": DIP + EXPLICIT,
    "dip_slip_law": DIP + EXPLICIT + "-state_law 2",
    "dip_imex": DIP + IMEX,
    "dip_floor": DIP + EXPLICIT + "-sigma_floor 4.9e7",
    "vmax": FLAT + EXPLICIT + "-domain_check_vmax 20",
    "hmatrix": FLAT + EXPLICIT + "-use_hmatrix 4",
    "default": FLAT + "-f0 0.6 -stop_time_yr 250",
}
PARALLEL = ("aging", "dip")                                 # also on three ranks


def write_input(top):
    """geometry (flat and dipping), friction, start and stations, shared by all cases"""
    x = (np.arange(N) + 0.5) * CELL - N * CELL / 2
    a = np.where(np.abs(x) < 8e3, 0.010, 0.020)
    v = VPL * np.where(np.abs(x) < 2e3, 1.5, 1.0)
    psi = F0 + B * np.log(V0 / VPL)
    tau = a * SIGMA * np.arcsinh(v / (2 * V0) * np.exp(psi / a))
    down, dip = (np.arange(N) + 0.5) * CELL, np.radians(30.0)
    with open(top + "/geom.in", "w") as f:
        f.writelines("%.6e 0 0 90 90 %.6e 0 0\n" % (q, CELL / 2) for q in x)
    with open(top + "/geom_dip.in", "w") as f:
        f.writelines("%.6e %.6e 0 120 90 %.6e 0 0\n" % (q * np.cos(dip), -q * np.sin(dip) - 1e3, CELL / 2) for q in down)
    with open(top + "/stations.in", "w") as f:
        f.write("mid 75\nedge 5\n")
    np.savetxt(top + "/rsf.dat", np.c_[a, np.full(N, B)], fmt="%.6f")
    np.savetxt(top + "/ic.in", np.c_[tau, v], fmt="%.10e")


def run(top, case, name, program, ranks):
    """run a case in top/<case>_<name>; True if it finished"""
    out = "%s/%s_%s" % (top, case, name)
    os.makedirs(out)
    done = subprocess.run(["mpirun", "-np", str(ranks), program] + (COMMON + CASES[case]).split(), cwd=out, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True, env=dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"))
    with open(out + "/log", "w") as f:
        f.write(done.stdout)
    if done.returncode:
        print(case, name, "stopped with", done.returncode, done.stdout[-400:])
    return done.returncode == 0


def compare(top, case, name1, name2):
    """print the differences between two runs of a case"""
    def table(name, file):
        return np.atleast_2d(np.loadtxt("%s/%s_%s/%s" % (top, case, name, file)))

    def largest(x, y, column):
        m = min(len(x), len(y))
        return np.abs(x[:m, column] - y[:m, column]).max()

    events1, events2 = table(name1, "rsf_events.dat"), table(name2, "rsf_events.dat")
    catalog1, catalog2 = table(name1, "rsf_catalog.dat"), table(name2, "rsf_catalog.dat")
    station1, station2 = table(name1, "fltst_mid.dat"), table(name2, "fltst_mid.dat")
    last = min(len(events1), len(events2)) - 1
    before = station1[station1[:, 0] < 0.98 * events1[0, 0]]
    series = [np.abs(np.interp(before[:, 0], station2[:, 0], station2[:, c]) - before[:, c]).max() for c in range(1, 6)]
    print("%-13s %s/%s events %i %i, time first %.1e last %.1e | friction %.1e drop %.1e slip %.1e | before the first event: slip %.1e log v %.1e "
          "stress [MPa] %.1e normal stress %.1e log theta %.1e" %
          ((case, name1, name2, len(events1), len(events2), abs(events1[0, 0] / events2[0, 0] - 1), abs(events1[last, 0] / events2[last, 0] - 1),
            largest(events1, events2, 5), largest(catalog1, catalog2, 7), largest(catalog1, catalog2, 5)) + tuple(series)))


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    old, new, top = (os.path.abspath(p) for p in sys.argv[1:4])
    cases = sys.argv[4:] or list(CASES)
    unknown = set(cases) - set(CASES)
    if unknown:
        sys.exit("unknown: %s; cases: %s" % (" ".join(unknown), " ".join(CASES)))
    os.makedirs(top)                                        # has to be a new directory
    write_input(top)
    jobs = [(c, name, program, 1) for c in cases for name, program in (("old", old), ("new", new))]
    pairs = [(c, "old", "new") for c in cases]
    if not sys.argv[4:]:
        jobs += [(c, "three_ranks", new, 3) for c in PARALLEL]
        pairs += [(c, "new", "three_ranks") for c in PARALLEL]
    with ThreadPoolExecutor(14) as pool:
        finished = dict(zip([j[:2] for j in jobs], pool.map(lambda j: run(top, *j), jobs)))
    for case, name1, name2 in pairs:
        if finished[case, name1] and finished[case, name2]:
            compare(top, case, name1, name2)
    return 0 if all(finished.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
