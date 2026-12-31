#!/usr/bin/env python3
"""
refine_checkpoint.py src new out years: continue the run src (rsf_checkpoint.bin) with the cells of the run new (same case, other cell
size); makes the directory out with the input files of new, the interpolated checkpoint and stop_yr (checkpoint time + years). For state
laws whose full state cannot be given by an initial stress and slip rate (two state variables); otherwise map_state.py. All values per
cell are interpolated linearly, the parts above and below W separately (a jumps there); cells beyond the outermost centres get the value
of the nearest one. Run with -rsf_restart rsf_checkpoint.bin.
"""
import os
import shutil
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import antiplane as pa              # noqa: E402

INPUT = ("geom.in", "rsf.dat", "ic.in", "params.txt", "run.opts", "stations.in")
# PETSc binary file with two vectors (class id, length, values; big endian): header and state
CELLS, VALUES, TIME = 2, 3, 7           # positions in the header: cells, values per cell, time [s]


def read_checkpoint(fn):
    """class ids, header, values [cell, value]"""
    x = open(fn, "rb").read()
    vectors, position = [], 0
    while position < len(x):
        class_id, n = np.frombuffer(x, ">i4", 2, position)
        vectors.append((class_id, np.frombuffer(x, ">f8", int(n), position + 8).astype(float)))
        position += 8 + 8 * int(n)
    if len(vectors) != 2 or len(vectors[1][1]) != int(vectors[0][1][CELLS]) * int(vectors[0][1][VALUES]):
        sys.exit("refine_checkpoint: unexpected layout of " + fn)
    (id1, header), (id2, state) = vectors
    return (id1, id2), header, state.reshape(int(header[CELLS]), int(header[VALUES]))


def write_checkpoint(fn, ids, header, state):
    with open(fn, "wb") as f:
        for class_id, v in zip(ids, (header, state)):
            f.write(np.array([class_id, v.size], ">i4").tobytes() + v.astype(">f8").tobytes())


def refine(state, p, q):
    """values on the cells of the run with parameters q, from those of p"""
    n1, n2 = len(state), int(q["nvw"] + q["nvs"])
    z1, z2 = (np.arange(n1) + 0.5) * p["ds"], (np.arange(n2) + 0.5) * q["ds"]
    above1, above2 = np.arange(n1) < p["nvw"], np.arange(n2) < q["nvw"]
    new = np.empty((n2, state.shape[1]))
    for old_part, new_part in ((above1, above2), (~above1, ~above2)):
        for k in range(state.shape[1]):
            new[new_part, k] = np.interp(z2[new_part], z1[old_part], state[old_part, k])
    return new


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    src, new, out, years = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
    p, q = pa.params(src), pa.params(new)
    ids, header, state = read_checkpoint(os.path.join(src, "rsf_checkpoint.bin"))
    if len(state) != int(p["nvw"] + p["nvs"]):
        sys.exit("refine_checkpoint: the checkpoint has another number of cells than " + src)
    if abs(p["W"] / q["W"] - 1) > 1e-5 or p["a"] != q["a"] or p["b"] != q["b"]:
        sys.exit("refine_checkpoint: %s and %s are not the same case" % (src, new))
    fine = refine(state, p, q)
    os.makedirs(out)
    for f in INPUT:
        shutil.copy(os.path.join(new, f), out)
    header[CELLS] = len(fine)
    write_checkpoint(os.path.join(out, "rsf_checkpoint.bin"), ids, header, fine)
    time = header[TIME] / pa.YR
    open(os.path.join(out, "stop_yr"), "w").write("%.6f\n" % (time + years))
    print(out, "cells", len(state), "->", len(fine), "values per cell", state.shape[1], "time %.3f yr" % time)
    for k in range(state.shape[1]):
        print("  value", k, "source min, max %.6g %.6g" % (state[:, k].min(), state[:, k].max()),
              "refined %.6g %.6g" % (fine[:, k].min(), fine[:, k].max()))


if __name__ == "__main__":
    main()
