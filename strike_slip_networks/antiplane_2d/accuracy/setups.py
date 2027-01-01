"""
setups.py: four antiplane faults for the accuracy benchmark, which differ in one property at a time. The velocity-weakening part (length W,
a 0.008, b 0.016, sigma 50 MPa, dc 0.1 mm, G 30 GPa, plate rate 0.035 m/yr, as in Wu & Chen, 2014, model A) and the cells are the same.

    two      whole space, no creeping part: loaded at both ends
    two_vs   whole space, creeping parts of W/2 on both sides
    one      half-space, fault from the surface, no creeping part: loaded at the lower end only
    one_vs   half-space, creeping part of length W below

As a program: setups.py name W/hc law directory [cells per hc] writes the input of rsf_solve.
"""
import os
import sys

import numpy as np

G, CS, A, B, DC, SIGMA, F0 = 3e10, 3464.0, 0.008, 0.016, 1e-4, 5e7, 0.6
YR = 365.25 * 86400.0
VPL = 0.035 / YR
HC = 2 / np.pi * G * DC / ((B - A) * SIGMA)
NAMES = ("two", "two_vs", "one", "one_vs")
A_CREEP = 0.024                                             # a - b = 0.008 in the creeping parts


class Setup:
    def __init__(self, name, x, cells=20, a_over_b=A / B, b=B):
        weak = int(round(x * cells))
        a_weak = a_over_b * b
        hc = 2 / np.pi * G * DC / ((b - a_weak) * SIGMA)
        self.name, self.h, self.W = name, x * hc / weak, x * hc
        self.half_space = name.startswith("one")
        above = weak // 2 if name == "two_vs" else 0
        below = {"two": 0, "two_vs": weak // 2, "one": 0, "one_vs": weak}[name]
        self.n = above + weak + below
        self.weak = np.zeros(self.n, bool)
        self.weak[above:above + weak] = True
        self.z = (np.arange(self.n) + 0.5) * self.h         # depth, or distance from the end of the fault in the whole space
        self.a = np.where(self.weak, a_weak, A_CREEP)
        self.b = np.full(self.n, b)

    def kernel(self):
        """stress [Pa] at the cell centres for unit slip of each cell"""
        def pair(d):
            return G / (2 * np.pi) * (1 / (d - self.h / 2) - 1 / (d + self.h / 2))
        k = pair(self.z[:, None] - self.z[None, :])
        if self.half_space:
            k += pair(self.z[:, None] + self.z[None, :])      # image, pair() is even
        return k

    def start(self, seed=1, amplitude=1e-3):
        """slip rates of the start, steady state apart from this perturbation"""
        return VPL * (1 + amplitude * np.random.default_rng(seed).uniform(-1, 1, self.n))


def write(s, law, out):
    os.makedirs(out, exist_ok=True)
    v = s.start()
    tau = SIGMA * s.a * np.arcsinh(v / (2 * VPL) * np.exp((F0 + s.b * np.log(VPL / v)) / s.a)) + G / (2 * CS) * v
    with open(out + "/geom.in", "w") as f:
        f.writelines("0 %.17e 0 0 -90 %.17e 0 0\n" % (-z, s.h / 2) for z in s.z)
    np.savetxt(out + "/rsf.dat", np.c_[s.a, s.b], fmt="%.6f")
    np.savetxt(out + "/ic.in", np.c_[tau, v], fmt=("%.12e", "%.12e"))
    with open(out + "/run.opts", "w") as f:
        f.write("-geom_file geom.in -rsf_file rsf.dat -rsf_ic_file ic.in -dc %g -sigma_init %g -f0 %g -v0 %.12e -vpl %.12e -shear_modulus %g "
                "-s_wave_speed %g -state_law %i%s\n" % (DC, SIGMA, F0, VPL, VPL, G, CS, {"aging": 1, "slip": 2}[law],
                                                     "" if s.half_space else " -full_space 1"))


if __name__ == "__main__":
    write(Setup(sys.argv[1], float(sys.argv[2]), int(sys.argv[5]) if len(sys.argv) > 5 else 20), sys.argv[3], sys.argv[4])
