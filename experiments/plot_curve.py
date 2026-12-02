#!/usr/bin/env python3
"""Plot of the quality-time curve of campaigns (uses experiments/curve.py).

  python3 experiments/plot_curve.py out.png name1=label1 name2=label2 ...
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curve
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600"]  # categorical slots 1-4 (validated)
TEXT, GRID = "#1f1f1f", "#e3e3e3"

out = sys.argv[1]
series = [a.split("=", 1) for a in sys.argv[2:]]
fig, ax = plt.subplots(figsize=(7, 4.2), dpi=200)
for spine in ("top", "right"): ax.spines[spine].set_visible(False)
for spine in ("left", "bottom"): ax.spines[spine].set_color("#9c9c9c")
ax.grid(axis="y", color=GRID, linewidth=0.8); ax.set_axisbelow(True)
times = [t for t in curve.TIMES]
for i, (name, label) in enumerate(series):
    pts = [(t, v) for t, v in curve.curve(name, 1, times) if v is not None]
    xs, ys = zip(*pts)
    ax.plot(xs, ys, color=COLORS[i], linewidth=2, marker="o", markersize=4, label=label)
    ax.annotate(label, (xs[-1], ys[-1]), xytext=(6, 0), textcoords="offset points",
                va="center", fontsize=8, color=TEXT)
ax.set_xlabel("Tiempo de CPU de la búsqueda (s)", color=TEXT, fontsize=9)
ax.set_ylabel("gs_oar promedio (menor es mejor)", color=TEXT, fontsize=9)
ax.set_title("CERR (14 instancias × 5 semillas): calidad vs tiempo", color=TEXT, fontsize=10, loc="left")
ax.tick_params(colors=TEXT, labelsize=8)
ax.legend(frameon=False, fontsize=8, loc="upper right")
ax.set_xlim(left=0, right=max(times)*1.25)
fig.tight_layout(); fig.savefig(out)
print("ok", out)
