#!/usr/bin/env python3
"""Quality-time curve per group of instances (e.g. per TRT patient), one panel per group.

  python3 experiments/plot_curve_groups.py out.png name1=label1 ... [--exclude PREFIX] [--col N] [--title T] [--prefix K]

Groups = first K characters of the instance name (default 6: TRT001, TRT002, ...). As plot_curve.py: mean over the
seeds of each instance, then over the instances of the group; <campaign>@<fmo dir> = curve of the search shifted
by the mean FMO time of the group; band = 95% CI of the mean over the instances; each curve ends at its last run.
"""
import sys, os, json, statistics as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curve
import matplotlib
EN = os.environ.get("PLOT_LANG") == "en"  # English labels (paper)
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#8a5cd6"]
TEXT, GRID = "#1f1f1f", "#e3e3e3"
args = sys.argv[1:]
def opt(k):
    global args
    if k not in args: return None
    v = args[args.index(k) + 1]; args = [a for j, a in enumerate(args) if a != k and (j == 0 or args[j-1] != k)]; return v
curve.EXCLUDE = opt("--exclude"); c = opt("--col"); curve.COL = int(c) if c else 9
title = opt("--title"); k = opt("--prefix"); K = int(k) if k else 6
out, series = args[0], [a.split("=", 1) for a in args[1:]]
data = {}
for name, _ in series:
    base, _, fmo = name.partition("@"); R = curve.runs(base); off = {}
    if fmo:
        for i in R:
            j = json.load(open(os.path.join(curve.RES, fmo, i + ".json"))); off[i] = j["cpu_fmo"] + j["cpu_round"]
    data[name] = (R, off)
groups = sorted({i[:K] for R, _ in data.values() for i in R})
n = len(groups); ncols = 2 if n > 1 else 1; nrows = -(-n // ncols)
fig, axes = plt.subplots(nrows, ncols, figsize=(5.2 * ncols, 3.4 * nrows), dpi=200, sharex=True, squeeze=False)
for ax, g in zip(axes.flat, groups):
    for c_, (name, label) in enumerate(series):
        R, off = data[name]; insts = [i for i in R if i[:g.__len__()] == g]
        if not insts: continue
        moff = st.mean(off[i] for i in insts) if off else 0.0
        end = max(p[-1][1] for i in insts for p in R[i])
        xs, ys, lo, hi = [], [], [], []
        for t in curve.TIMES:
            if t > end * 1.05: break
            v = []
            for i in insts:
                s = [curve.best_until(p, 1, t) for p in R[i]]
                if not all(x == x and x < 0.5 for x in s): break
                v.append(st.mean(s))
            else:
                m = st.mean(v); h = 1.96 * st.stdev(v) / len(v) ** 0.5 if len(v) > 1 else 0
                xs.append(t + moff); ys.append(m); lo.append(m - h); hi.append(m + h)
        if xs:
            ax.plot(xs, ys, color=COLORS[c_], linewidth=1.8, marker="o", markersize=3, label=label)
            ax.fill_between(xs, lo, hi, color=COLORS[c_], alpha=0.18, linewidth=0)
    ninst = len({i for R, _ in data.values() for i in R if i.startswith(g)})
    ax.set_xscale("log"); ax.set_title(f"{g} ({ninst} instances)" if EN else f"{g} ({ninst} instancias)", fontsize=9, color=TEXT, loc="left")
    ax.tick_params(labelsize=7, colors=TEXT); ax.grid(axis="y", color=GRID, linewidth=0.7); ax.set_axisbelow(True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color("#9c9c9c")
for ax in list(axes.flat)[n:]: ax.axis("off")
h, l = axes[0][0].get_legend_handles_labels()
fig.legend(h, l, loc="upper right", ncol=len(series), frameon=False, fontsize=8)
fig.suptitle(title or "", x=0.01, ha="left", fontsize=10, color=TEXT)
fig.supxlabel("Total CPU time (s, log scale; FMO + ILS includes the FMO)" if EN else "Tiempo de CPU total (s, escala log; FMO+ILS incluye la FMO)", fontsize=8, color=TEXT)
fig.supylabel("Mean GS (lower is better)" if EN else "GS promedio (menor es mejor)", fontsize=8, color=TEXT)
fig.tight_layout(rect=(0, 0, 1, 0.95)); fig.savefig(out); print("ok", out, groups)
