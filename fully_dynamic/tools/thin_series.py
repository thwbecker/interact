#!/usr/bin/env python3
"""Thin all-cell series of finished rsf_solve runs (rsf_series.bin) in place, by the rule that run_case.sh uses for new runs: while
the largest slip rate is above vdense every n-th record is kept, otherwise the records stay as they are; the records on both sides of
each crossing of the event threshold are kept too, so that slip and timing of the events do not change.

usage: thin_series.py [--stride 20] [--vdense 1e-6] [--vevent 1e-3] file ...
The thinned file replaces the old one only once it is complete. Do not use it on the file of a running job, or on one from which a
run is to be restarted."""
import argparse
import os
import numpy as np

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("files", nargs="+")
p.add_argument("--stride", type=int, default=20)
p.add_argument("--vdense", type=float, default=1e-6)
p.add_argument("--vevent", type=float, default=1e-3)
o = p.parse_args()
CHUNK = 2000
for fn in o.files:
    hdr = np.fromfile(fn, np.int32, 3)
    if hdr[0] != 0x52534631:
        print(fn + ": not a series file, left alone")
        continue
    n, nf = int(hdr[1]), int(hdr[2])
    size = os.path.getsize(fn)
    nrec = (size - 12)//(8 + 4*nf*n)
    r = np.memmap(fn, dtype=[("t", "<f8"), ("f", "<f4", (nf, n))], mode="r", offset=12, shape=(nrec,))
    vmax = np.concatenate([r["f"][k:k+CHUNK, 0].max(1) for k in range(0, nrec, CHUNK)])     # log10 |v|
    keep = np.ones(nrec, bool)
    dense = vmax > np.log10(o.vdense)
    count = 0
    for k in np.nonzero(dense)[0]:
        count = count + 1 if k > 0 and dense[k-1] else 0
        keep[k] = count % o.stride == 0
    for v in (o.vevent, 0.5*o.vevent):                 # onset, and arrest at half of it (-vel_event_hyst)
        up = vmax > np.log10(v) + 1e-6
        cross = np.nonzero(up[1:] != up[:-1])[0]
        for m in (-1, 0, 1, 2):
            keep[np.clip(cross + m, 0, nrec - 1)] = True
    keep[-1] = True
    with open(fn + ".thin", "wb") as f:
        hdr.tofile(f)
        for k in range(0, nrec, CHUNK):
            r[k:k+CHUNK][keep[k:k+CHUNK]].tofile(f)
    want = 12 + int(keep.sum())*(8 + 4*nf*n)
    if os.path.getsize(fn + ".thin") != want:
        raise SystemExit(fn + ": thinned file has the wrong size, nothing replaced")
    del r
    os.replace(fn + ".thin", fn)
    print("%s: %d of %d records, %.2f to %.2f GB" % (fn, keep.sum(), nrec, size/1e9, want/1e9), flush=True)
