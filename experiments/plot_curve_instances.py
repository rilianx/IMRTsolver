#!/usr/bin/env python3
"""Quality-time curve of each instance (small multiples), with the FMO time of each instance.

  python3 experiments/plot_curve_instances.py out.png name1=label1 ... [--exclude PREFIX] [--col N] [--title T] [--ncols C]

name may be <campaign>@<fmo dir> (adds the CPU time of the FMO + rounding of that instance). Mean over the seeds;
a point only when every seed has an admissible value. Time axis in log scale, GS axis per panel.
"""
import sys, os, statistics as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curve
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600"]
TEXT, GRID = "#1f1f1f", "#e3e3e3"
args = sys.argv[1:]; title = None; ncols = 5
def opt(k):
    global args
    if k not in args: return None
    v = args[args.index(k) + 1]; args = [a for j, a in enumerate(args) if a != k and (j == 0 or args[j-1] != k)]; return v
curve.EXCLUDE = opt("--exclude"); c = opt("--col"); curve.COL = int(c) if c else 9
title = opt("--title"); n = opt("--ncols"); ncols = int(n) if n else ncols
out, series = args[0], [a.split("=", 1) for a in args[1:]]
data = {name: curve.runs(name) for name, _ in series}
insts = sorted(set.intersection(*[set(R) for R in data.values()]))
times = sorted(set(curve.TIMES + [1.5, 7, 70, 80, 100, 150, 200, 270, 330, 375, 425, 475, 550, 650, 750]))
nrows = -(-len(insts) // ncols)
fig, axes = plt.subplots(nrows, ncols, figsize=(2.4 * ncols, 1.75 * nrows), dpi=150, sharex=True, squeeze=False)
for ax, inst in zip(axes.flat, insts):
    for i, (name, label) in enumerate(series):
        pts = []
        rs = data[name][inst]; end = max(p[-1][1] for p in rs)
        for t in times:
            if t > end * 1.05: break
            v = [curve.best_until(p, 1, t) for p in rs]
            if all(x == x and x < 0.5 for x in v): pts.append((t, st.mean(v)))
        if pts:
            xs, ys = zip(*pts); ax.plot(xs, ys, color=COLORS[i], linewidth=1.4, label=label)
    ax.set_xscale("log"); ax.set_title(inst, fontsize=7, color=TEXT, pad=2)
    ax.tick_params(labelsize=6, colors=TEXT); ax.grid(axis="y", color=GRID, linewidth=0.6)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
for ax in list(axes.flat)[len(insts):]: ax.axis("off")
h, l = axes[0][0].get_legend_handles_labels()
fig.legend(h, l, loc="upper right", ncol=len(series), frameon=False, fontsize=8)
fig.suptitle(title or "", x=0.01, ha="left", fontsize=10, color=TEXT)
fig.supxlabel("Tiempo de CPU total (s, escala log)", fontsize=8); fig.supylabel("GS (menor es mejor)", fontsize=8)
fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig(out); print("ok", out, len(insts), "instancias")
