#!/usr/bin/env python3
"""plot_ap5576.py: speed and operator error of the H-matrix backends for the
2-D antiplane fault with 5576 cells (hmat_backend_evaluation.md). Errors and
storage are read from hmat_bAx.ap5576.dat; the times per step are the table
there. Writes hmat_ap5576.png."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK, SOFT, GRID = "#191919", "#666666", "#e4e4e4"
COL = {"HACApK": "#257de0", "HMMVP": "#f47230", "HTOOL": "#00b894"}
RANKS = (1, 4, 6, 12, 16, 24)
STEP = (("HACApK", "HACApK, 1e-6", (8.3, 2.2, 1.8, 1.4, 1.3, 1.5), "-"),
        ("HACApK", "HACApK, 1e-1", (6.2, 1.8, 1.4, 1.2, 1.1, 1.4), "--"),
        ("HMMVP", "hmmvp, 1e-3", (6.2, 1.7, 1.4, 1.0, 0.95, 1.0), "-"),
        ("HTOOL", "HTOOL, 1e-4", (14.4, 2.0, 1.3, 0.82, 0.65, 0.58), "-"))
DENSE_MS = 10.1
plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": INK, "xtick.color": SOFT,
                     "ytick.color": SOFT, "axes.edgecolor": SOFT})
fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5.2))
for k, lab, ms, ls in STEP:
    a.loglog(RANKS, ms, ls, color=COL[k], lw=2, marker="o", ms=7, mec="white", mew=1, label=lab)
a.plot(16, DENSE_MS, "s", color=INK, ms=8, label="dense (16 ranks only)")
a.annotate("dense 10.1 ms", (16, DENSE_MS), xytext=(-8, 7), textcoords="offset points", ha="right")
a.set_xticks(RANKS, [str(r) for r in RANKS])
a.set_yticks((0.5, 1, 2, 5, 10, 20), ("0.5", "1", "2", "5", "10", "20"))
a.minorticks_off()
a.set_xlabel("MPI ranks")
a.set_ylabel("time per step [ms]")
a.set_title("Speed in rsf_solve", loc="left")
a.legend(frameon=False, fontsize=9)
mode = {("HTOOL", 1): ("HTOOL", "-", "^"), ("HACApk", 3): ("HACApK, mode 3", "-", "o"),
        ("HACApk", 1): ("HACApK, mode 1", ":", "o"), ("HMMVP", 1): ("hmmvp, mode 1", "-", "D"),
        ("HMMVP", 3): ("hmmvp, mode 3", ":", "D")}
d = {}
for line in open("hmat_bAx.ap5576.dat"):
    w = line.split()
    if line.startswith("#") or len(w) < 7:
        continue
    d.setdefault((w[0], int(w[1])), []).append((float(w[6]), float(w[4]), w[2]))
for k, v in d.items():
    lab, ls, mk = mode[k]
    v.sort()
    c = COL["HACApK" if k[0] == "HACApk" else k[0]]
    b.semilogy([q[0] for q in v], [q[1] for q in v], ls, color=c, lw=2, marker=mk, ms=7, mec="white", mew=1, label=lab)
    for q in (v[0], v[-1]):
        b.annotate(q[2], (q[0], q[1]), xytext=(6, 5), textcoords="offset points", fontsize=8, color=SOFT)
b.set_xlabel("storage [MB] (dense: 237 MB)")
b.set_ylabel("relative error, coherent slip")
b.set_title("Accuracy against storage (labels: tolerance)", loc="left")
b.legend(frameon=False, fontsize=9)
b.set_xlim(2.5, 15.5)
for x in (a, b):
    x.grid(color=GRID, lw=0.7)
    x.set_axisbelow(True)
    x.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig("hmat_ap5576.png", dpi=150)
