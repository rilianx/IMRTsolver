#!/usr/bin/env python3
"""Plot of the quality-time curve of campaigns (uses experiments/curve.py).

  python3 experiments/plot_curve.py out.png name1=label1 name2=label2 ... [--title T] [--exclude INSTANCE_PREFIX] [--col N] [--xlog] [--xlabel L] [--band]

  name may be <campaign>@<fmo dir> (adds the FMO CPU time, see curve.py).
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curve
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#8a5cd6"]  # categorical slots 1-4 (validated)
TEXT, GRID = "#1f1f1f", "#e3e3e3"

args = sys.argv[1:]
title = "CERR (14 instancias × 5 semillas): calidad vs tiempo"
if "--title" in args: title = args[args.index("--title")+1]; args = [a for a in args if a not in ("--title", title)]
if "--exclude" in args:
    curve.EXCLUDE = args[args.index("--exclude")+1]; args = [a for a in args if a not in ("--exclude", curve.EXCLUDE)]
if "--col" in args:  # GS value column (only admissible values count): 7 = gs_oar, 8 = gs_oar with GS+HD
    curve.COL = int(args[args.index("--col")+1]); args = [a for k, a in enumerate(args) if a != "--col" and (k == 0 or args[k-1] != "--col")]
xlog = "--xlog" in args; args = [a for a in args if a != "--xlog"]
xlabel = "Tiempo de CPU de la búsqueda (s)"
if "--xlabel" in args: xlabel = args[args.index("--xlabel")+1]; args = [a for a in args if a not in ("--xlabel", xlabel)]
EN = os.environ.get("PLOT_LANG") == "en"  # English labels (paper)
band = "--band" in args; args = [a for a in args if a != "--band"]
out = args[0]
series = [a.split("=", 1) for a in args[1:]]
fig, ax = plt.subplots(figsize=(7, 4.2), dpi=200)
for spine in ("top", "right"): ax.spines[spine].set_visible(False)
for spine in ("left", "bottom"): ax.spines[spine].set_color("#9c9c9c")
ax.grid(axis="y", color=GRID, linewidth=0.8); ax.set_axisbelow(True)
times = [t for t in curve.TIMES]
for i, (name, label) in enumerate(series):
    off = 0.0
    if "@" in name:  # curve of the search alone, shifted by the mean FMO time (more points than per-instance offsets)
        off = curve.mean_offset(name); name = name.split("@")[0]
    R = curve.runs(name)  # cut the curve at the latest end time of the runs (no flat tail after the budget ends)
    end = max(p[-1][1] for rs in R.values() for p in rs)
    pts = [(t + off, v) for t, v in curve.curve(name, 1, times) if v is not None and t <= end * 1.05]
    xs, ys = zip(*pts)
    ax.plot(xs, ys, color=COLORS[i], linewidth=2, marker="o", markersize=4, label=label)
    if band:  # 95% confidence interval of the mean over the instances (mean over seeds per instance)
        import statistics as st
        lo_, hi_ = [], []
        for t in [x - off for x in xs]:
            v = [st.mean(curve.best_until(p, 1, t) for p in rs) for rs in R.values()]
            h = 1.96 * st.stdev(v) / len(v) ** 0.5; m = st.mean(v); lo_.append(m - h); hi_.append(m + h)
        ax.fill_between(xs, lo_, hi_, color=COLORS[i], alpha=0.18, linewidth=0)
ax.set_xlabel(xlabel, color=TEXT, fontsize=9)
ax.set_ylabel("Mean GS (lower is better)" if EN else "GS promedio (menor es mejor)", color=TEXT, fontsize=9)
ax.set_title(title, color=TEXT, fontsize=10, loc="left")
ax.tick_params(colors=TEXT, labelsize=8)
ax.legend(frameon=False, fontsize=8, loc="upper right")
if xlog: ax.set_xscale("log"); ax.set_xlim(0.4, max(times)*2)
else: ax.set_xlim(left=0, right=max(times)*1.25)
fig.tight_layout(); fig.savefig(out)
print("ok", out)
