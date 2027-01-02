#!/usr/bin/env python3
"""
gen_antiplane.py model X [options]: input for rsf_solve for a single 2-D antiplane fault (mode III, out-of-plane slip), after two
published parameter studies.

  wuchen    Wu & Chen (2014, JGR 119, 4890), model A: uniform fault of length W, aging law, a 0.008, b 0.016, dc 0.1 mm, sigma 50 MPa,
            G 30 GPa, cs 3464 m/s, f0 0.6, v0 = vpl = 0.035 m/yr. The fault is "surrounded by a steady-slipping region", which in the
            backslip formulation means backslip at vpl on the fault cells only. Whole space (rsf_solve -full_space 1), or with
            --depth_W a half-space with the top of the fault at that depth. X = W/hc with hc = (2/pi) G dc/((b - a) sigma) = 4.77 m;
            the published regime boundaries are at W/h* = 1.2, 5.5, 33, 105 with h* = hc/(1 - a/b) = 2 hc here.
  cattania  Cattania (2019, GRL 46, 10384): vertical fault from the free surface, velocity weakening down to depth W (a - b = -0.005),
            velocity strengthening below (--vs_ab, default a - b = 0.005) to depth (1 + --vs_W) W, b 0.02, sigma 50 MPa, dc 0.1 mm,
            aging law, loaded by creep below (backslip at vpl on all cells). X = W/L_inf with L_inf = b G dc/(pi (b - a)^2 sigma).
            G, cs, vpl, v0 and the extent of the creeping part are not stated in the paper; here G 30 GPa, cs 3464 m/s,
            vpl = v0 = 1e-9 m/s, f0 0.6.

--law: slip law or PRZ law with otherwise identical parameters, or (two) two state variables with the slip law: b1 + b2 = b,
b2/b1 = --b2_b1 and dc1/dc2 = --rho (defaults: Gu et al. 1984, Becker 2000), and dc1 such that the critical stiffness of the spring
slider equals that with one state variable, so that X keeps its meaning.
--a_over_b: other a of the velocity-weakening part at fixed b, for maps in a/b (Wu & Chen varied a and b over their models A to E,
Cattania a/b at two values of b).

Cells: --cpl per L_b = G dc/(b sigma), or --cmin per min(L_inf, L_b). With two state variables G dc2/(b2 sigma)/(8 cpl), which does not
resolve the length of the first one, G dc1/(b1 sigma), unless --c1min is given.

Initial state: steady state at the plate rate, perturbed at random (--ic_amp, --seed). Writes geom.in, rsf.dat, ic.in, run.opts,
stations.in, params.txt (and law.in with --vs_law) in --out.
"""
import argparse
import math
import os
import sys

import numpy as np

YR = 365.25 * 86400.0
SIGMA, DC = 50e6, 1e-4
STATE_LAW = {"aging": 1, "slip": 2, "prz": 3}


def arguments():
    """options, with a and b of the creeping part (avs, bvs) worked out"""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("model", choices=("wuchen", "cattania"))
    p.add_argument("X", type=float, help="W/hc (wuchen) or W/L_inf (cattania)")
    p.add_argument("--law", choices=("aging", "slip", "prz", "two"), default="aging", help="state evolution law")
    p.add_argument("--a_over_b", type=float, default=0.0,
                   help="a/b of the velocity-weakening part (b fixed); 0: value of the paper (0.5 Wu & Chen model A, 0.75 Cattania)")
    p.add_argument("--b", type=float, default=0.0, help="b of the velocity-weakening part (default: wuchen 0.016, model A; cattania 0.02, the study also used 0.01)")
    p.add_argument("--f0", type=float, default=0.6,
                   help="friction at v0. At constant normal stress it has no effect on slip (default 0.6); rsf_solve before 2027-01-01 needs f0/a well below 600")
    p.add_argument("--cpl", type=float, default=4.0, help="cells per L_b")
    p.add_argument("--cmin", type=float, default=0.0,
                   help="if > 0, cells per min(L_inf, L_b) instead of --cpl (Cattania used 7.7 or more); with two state variables the "
                        "cell size is also limited to L_inf/cmin")
    p.add_argument("--c1min", type=float, default=0.0,
                   help="two state variables: if > 0, at least this many cells per L_b1 = G dc1/(b1 sigma), the length of the first (short "
                        "dc) state variable")
    p.add_argument("--vs_law", default="", choices=["", "aging", "slip"],
                   help="cattania: evolution law of the creeping part if it differs from --law (aging or slip); writes law.in for "
                        "rsf_solve -state_law_file")
    p.add_argument("--vs_ab", default="0.005",
                   help="cattania: a - b of the creeping part (default 0.005, the published value at a/b 0.75, b 0.02); mirror: b - a of "
                        "the velocity-weakening part")
    p.add_argument("--vs_b", default="0",
                   help="cattania: b of the creeping part (default: that of the velocity-weakening part); swap: a of the "
                        "velocity-weakening part (with --vs_ab mirror a and b are exchanged)")
    p.add_argument("--vs_W", type=float, default=1.0, help="cattania: extent of the creeping part / W")
    p.add_argument("--vs_cell", type=float, default=1.0,
                   help="cattania: cell size in the creeping part / that in the velocity-weakening part (default 1; the study used 2)")
    p.add_argument("--mu", type=float, default=30.0, help="shear modulus, GPa (default 30)")
    p.add_argument("--cs", type=float, default=3464.0, help="shear wave speed, m/s (default 3464)")
    p.add_argument("--depth_W", type=float, default=0.0,
                   help="wuchen: 0 (default): whole space; > 0: half-space, with the top of the fault at this depth / W")
    p.add_argument("--chc", type=float, default=0.0, help="wuchen: if > 0, cells per hc instead of --cpl")
    p.add_argument("--seed", type=int, default=1, help="random seed of the initial velocity perturbation")
    p.add_argument("--ic_amp", type=float, default=1e-3, help="relative amplitude of the initial velocity perturbation (below 1; default 0.001)")
    p.add_argument("--rho", type=float, default=0.048, help="two state variables: dc1/dc2 (default 0.048)")
    p.add_argument("--b2_b1", type=float, default=0.84, help="two state variables: b2/b1 (default 0.84)")
    p.add_argument("--out", default=".")
    a = p.parse_args()
    if a.vs_law and (a.model != "cattania" or a.law not in ("aging", "slip")):
        p.error("--vs_law needs cattania and --law aging or slip")
    if a.vs_b != "0" and a.law == "two":
        p.error("--vs_b is for one state variable")
    return a


def short(x):
    """x to 26 binary digits (1e-8), so that all multiples of half a cell are exact, and with them the distances between cells. Otherwise the
    rounding of the coordinates, 1e-13 of a cell, sets recurrence times and partial ruptures of uniform faults (accuracy/README.md)"""
    mantissa, exponent = math.frexp(x)
    return math.ldexp(round(mantissa * 2 ** 26), exponent - 26)


class Fault:
    """friction, lengths and cells of the fault"""

    def __init__(self, a):
        self.G = a.mu * 1e9
        if a.model == "wuchen":
            self.b = a.b if a.b > 0 else 0.016
            self.a = (a.a_over_b if a.a_over_b > 0 else 0.5) * self.b
            self.vpl = 0.035 / YR
            self.lscale = 2.0 / math.pi * self.G * DC / ((self.b - self.a) * SIGMA)
            self.W = a.X * self.lscale
            self.top = a.depth_W * self.W
            self.whole_space = a.depth_W == 0
            self.a_creep = self.b_creep = float("nan")      # no creeping part
        else:
            self.b = a.b if a.b > 0 else 0.02
            self.a = (a.a_over_b if a.a_over_b > 0 else 0.75) * self.b
            self.vpl = 1e-9
            self.lscale = self.l_inf()
            self.W = a.X * self.lscale
            self.top = 0.0
            self.whole_space = False
            self.vs_ab = self.b - self.a if a.vs_ab == "mirror" else float(a.vs_ab)
            self.vs_b = self.a if a.vs_b == "swap" else float(a.vs_b)
            self.b_creep = self.vs_b if self.vs_b > 0 else self.b
            self.a_creep = self.b_creep + self.vs_ab
        self.L_b = self.G * DC / (self.b * SIGMA)
        if a.law == "two":
            self.two_state_variables(a.rho, a.b2_b1)
        self.ds = self.cell_size(a)
        self.n_weak = max(2, int(math.ceil(self.W / self.ds)))
        self.ds = short(self.W / self.n_weak)
        self.W = self.n_weak * self.ds
        self.n_creep = 0 if a.model == "wuchen" else int(math.ceil(a.vs_W * self.W / (self.ds * a.vs_cell)))
        # rough recurrence estimate [yr] for the run length: stress drop of a few (b - a) sigma over the fault, slip ~ dtau W/G, at vpl
        self.t_est = 20.0 * (self.b - self.a) * SIGMA * self.W / self.G / self.vpl / YR

    def l_inf(self):
        return self.b * self.G * DC / (math.pi * (self.b - self.a) ** 2 * SIGMA)

    def two_state_variables(self, rho, b2_b1):
        """b1, b2, dc1, dc2: dc1 such that the critical stiffness of the spring slider, kappa_c a sigma/dc1 (Gu et al. 1984), equals
        (b - a) sigma/dc of one state variable. Eq. 10 of Becker (2000) lacks a plus sign before the root in print"""
        self.b1, self.b2 = self.b / (1.0 + b2_b1), b2_b1 * self.b / (1.0 + b2_b1)
        be1, be2 = self.b1 / self.a, self.b2 / self.a
        k0 = be1 - 1.0
        kc = (k0 + rho * (2 * be1 + (be2 - 1) * (2 + rho)) +
              math.sqrt(4 * rho ** 2 * (k0 + be2) + (k0 + rho ** 2 * (be2 - 1)) ** 2)) / (2 * (1 + rho))
        self.dc1 = kc * self.a * DC / (self.b - self.a)
        self.dc2 = self.dc1 / rho

    def cell_size(self, a):
        """largest cell size [m] that the options allow"""
        if a.model == "wuchen" and a.chc > 0:
            return self.lscale / a.chc
        if a.law != "two":
            return min(self.l_inf(), self.L_b) / a.cmin if a.cmin > 0 else self.L_b / a.cpl
        ds = self.G * self.dc2 / (self.b2 * SIGMA) / (8.0 * a.cpl)
        # at small a/b this rule alone gives only about one cell per L_inf (a/b 0.3: 1.6 m cells for L_inf 1.95 m)
        if a.cmin > 0 and a.model == "cattania":
            ds = min(ds, self.lscale / a.cmin)
        if a.c1min > 0:
            ds = min(ds, self.G * self.dc1 / (self.b1 * SIGMA) / a.c1min)
        return ds


def write_cells(f, a):
    """geom.in, rsf.dat and ic.in, from the top downwards"""
    v0, eta = f.vpl, f.G / (2.0 * a.cs)
    rng = np.random.default_rng(a.seed)
    with open(os.path.join(a.out, "geom.in"), "w") as geom, open(os.path.join(a.out, "rsf.dat"), "w") as rsf, \
         open(os.path.join(a.out, "ic.in"), "w") as ic:
        for j in range(f.n_weak + f.n_creep):
            weak = j < f.n_weak
            size = f.ds
            z = f.top + (j + 0.5) * f.ds
            if a.vs_cell != 1.0 and not weak:
                size = f.ds * a.vs_cell
                z = f.top + f.W + (j - f.n_weak + 0.5) * size
            aa, bb = (f.a, f.b) if weak else (f.a_creep, f.b_creep)
            # steady state at a slightly perturbed plate rate, which breaks the unstable uniform equilibrium
            v = f.vpl * (1.0 + a.ic_amp * rng.uniform(-1, 1))
            tau = SIGMA * aa * math.asinh(v / (2 * v0) * math.exp((a.f0 + bb * math.log(v0 / v)) / aa)) + eta * v
            geom.write("0 %.17e 0 0 -90 %.17e 0 0\n" % (-z, size / 2.0))      # all digits: rounding leaves gaps between the cells
            rsf.write("%.6f %.6f\n" % (aa, f.b1 if a.law == "two" else bb))
            ic.write("%.10e %.6e\n" % (tau, v))


def write_stations(f, a):
    """cells (from 0) for rsf_solve -rsf_stations: cattania: loading point (first creeping cell), deepest velocity-weakening cell and
    top cell; wuchen: both ends (the one that exceeds the event threshold first shows where a rupture starts)"""
    with open(os.path.join(a.out, "stations.in"), "w") as out:
        if a.model == "cattania":
            out.write("load %i\nvwbot %i\ntop 0\n" % (f.n_weak, f.n_weak - 1))
        else:
            out.write("end 0\nfar %i\n" % (f.n_weak - 1))


def write_options(f, a):
    """run.opts, and law.in if the creeping part has another law"""
    opts = ("-geom_file geom.in -rsf_file rsf.dat -rsf_ic_file ic.in -dc %.6e -sigma_init %.6e -f0 %g "
            "-v0 %.6e -vpl %.6e -shear_modulus %.6e -s_wave_speed %g" % (f.dc1 if a.law == "two" else DC, SIGMA, a.f0, f.vpl, f.vpl, f.G, a.cs))
    if a.law == "two":
        opts += " -state_law 2 -rsf_two_state 1 -rsf_b2 %.8e -rsf_dc2 %.8e" % (f.b2, f.dc2)
    elif a.law != "aging":
        opts += " -state_law %i" % STATE_LAW[a.law]
    if f.whole_space:
        opts += " -full_space 1"
    if a.vs_law:
        np.savetxt(os.path.join(a.out, "law.in"), np.r_[np.full(f.n_weak, STATE_LAW[a.law]), np.full(f.n_creep, STATE_LAW[a.vs_law])], fmt="%i")
        opts += " -state_law_file law.in"
    open(os.path.join(a.out, "run.opts"), "w").write(opts + "\n")


def write_params(f, a):
    """params.txt, read by antiplane.params: names and values; those of the creeping part only if they are not the default"""
    with open(os.path.join(a.out, "params.txt"), "w") as out:
        out.write("model %s law %s X %g W %.6e ds %.6e nvw %i nvs %i Lb %.6e lscale %.6e a %g b %g dc %g "
                  "vpl %.6e t_est_yr %.6e seed %i ic_amp %g\n" % (a.model, a.law, a.X, f.W, f.ds, f.n_weak, f.n_creep, f.L_b, f.lscale,
                                                                f.a, f.b, DC, f.vpl, f.t_est, a.seed, a.ic_amp))
        if a.vs_law:
            out.write("vs_law %s\n" % a.vs_law)
        if a.model == "cattania" and f.vs_ab != 0.005:
            out.write("vs_ab %g\n" % f.vs_ab)
        if a.model == "cattania" and f.vs_b > 0:
            out.write("vs_b %g\n" % f.vs_b)
        if a.vs_cell != 1.0:
            out.write("vs_cell %g\n" % a.vs_cell)
        if a.depth_W > 0:
            out.write("depth_W %g\n" % a.depth_W)
        if a.mu != 30.0 or a.cs != 3464.0:
            out.write("mu_GPa %g cs %g\n" % (a.mu, a.cs))


def main():
    a = arguments()
    f = Fault(a)
    os.makedirs(a.out, exist_ok=True)
    write_cells(f, a)
    write_stations(f, a)
    write_options(f, a)
    write_params(f, a)
    print("%s %s X %g: W %.1f m, %i VW + %i VS cells of %.3f m (L_b/%.1f), recurrence estimate %.3g yr" %
          (a.model, a.law, a.X, f.W, f.n_weak, f.n_creep, f.ds, f.L_b / f.ds, f.t_est))


if __name__ == "__main__":
    sys.exit(main())
