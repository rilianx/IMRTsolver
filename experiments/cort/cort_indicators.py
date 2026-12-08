#!/usr/bin/env python3
"""Indicators of the CORT case (one instance, several seeds): campaign A vs campaign B, mean (sd) over the seeds and
Mann-Whitney p; GS (gs_oar_cort), clinical indicators of the five structures, segments and MU of the saved plans.

  python3 experiments/cort/cort_indicators.py <campaign A>=label <campaign B>=label [--tex out.tex] [--png dvh.png]
Dose levels of the main indicator table scaled by 68/76 (prescription 68 Gy to PTV_68)."""
import os, sys, glob, statistics as st
import numpy as np
from scipy.stats import mannwhitneyu
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
from gscore import load_scores, gs_relu
from campaign import RES
from plan_stats import rows_of, stats as plan_stats

P = 68.0
def D(d, x): return float(np.percentile(d, 100 - x, method="lower"))
def V(d, g): return 100.0 * float(np.mean(d >= g))
_, SC = load_scores(os.path.join(HERE, "..", "..", "eval_functions", "cort", os.environ.get("CORT_GS", "gs_oar_cort2.txt")))
INST = os.environ.get("CORT_INST", "CORT")  # CORTm: the instance on matRad's dose engine
ROWS = rows_of(f"data/{INST}/{INST}.txt")
IND = [  # name, structure, function, lower is better (None: no direction)
    ("GS", None, lambda r: gs_relu(SC, r)[0], True),
    ("PTV D98", 2, lambda d: D(d, 98), False), ("PTV D95", 2, lambda d: D(d, 95), False),
    ("PTV D50", 2, lambda d: D(d, 50), None), ("PTV D2", 2, lambda d: D(d, 2), True),
    ("PTV HI", 2, lambda d: (D(d, 2) - D(d, 98)) / D(d, 50), True),
    ("PTV V107% (%)", 2, lambda d: V(d, 1.07 * P), True),
    ("Rectum Dmean", 1, lambda d: float(d.mean()), True),
    ("Rectum V45 (%)", 1, lambda d: V(d, 45), True), ("Rectum V58 (%)", 1, lambda d: V(d, 58), True),
    ("Rectum V63 (%)", 1, lambda d: V(d, 63), True), ("Rectum V67 (%)", 1, lambda d: V(d, 67), True),
    ("Bladder Dmean", 0, lambda d: float(d.mean()), True),
    ("Bladder V58 (%)", 0, lambda d: V(d, 58), True), ("Bladder V67 (%)", 0, lambda d: V(d, 67), True),
    ("Femoral heads Dmean", 3, lambda d: float(d.mean()), True),
    ("Femoral heads D2", 3, lambda d: D(d, 2), True), ("Femoral heads V30 (%)", 3, lambda d: V(d, 30), True),
    ("Body Dmean", 4, lambda d: float(d.mean()), True), ("Body V20 (%)", 4, lambda d: V(d, 20), True),
    ("Body V40 (%)", 4, lambda d: V(d, 40), True),
    ("Segments", "plan", lambda s: s[0], True), ("MU (intensity units)", "plan", lambda s: s[1], True),
]

def read_fm(f): return [np.array([float(x) for x in l.strip().strip(",").split(",")]) for l in open(f) if l.strip()]

def load(c):
    out = []
    for f in sorted(glob.glob(os.path.join(RES, c, f"{INST}-s*.fm"))):
        r = read_fm(f); pl = f[:-3] + ".plan"
        out.append((r, plan_stats(pl, ROWS) if os.path.exists(pl) else None))
    return out

def value(name, s, fn, run):
    r, pl = run
    if s is None: return fn(r)
    if s == "plan": return fn(pl) if pl else float("nan")
    return fn(r[s])

if __name__ == "__main__":
    a = sys.argv[1:]; tex = png = None
    if "--tex" in a: tex = a[a.index("--tex")+1]; a = [x for x in a if x not in ("--tex", tex)]
    if "--png" in a: png = a[a.index("--png")+1]; a = [x for x in a if x not in ("--png", png)]
    (ca, la), (cb, lb) = [x.split("=", 1) for x in a[:2]]
    A, B = load(ca), load(cb)
    print(f"CORT: {la} ({len(A)} seeds) vs {lb} ({len(B)} seeds); admissible {sum(gs_relu(SC, r)[1] for r, _ in A)}/{len(A)}, "
          f"{sum(gs_relu(SC, r)[1] for r, _ in B)}/{len(B)}")
    print(f"| indicator | {la} | {lb} | p |\n|---|---|---|---|")
    lines = []
    for name, s, fn, lower in IND:
        x = [value(name, s, fn, r) for r in A]; y = [value(name, s, fn, r) for r in B]
        p = mannwhitneyu(x, y).pvalue if len(set(x + y)) > 1 else 1.0
        sd = lambda v: st.stdev(v) if len(v) > 1 else 0.0
        print(f"| {name} | {st.mean(x):.2f} ({sd(x):.2f}) | {st.mean(y):.2f} ({sd(y):.2f}) | {p:.1e} |")
        fmt = "{:.3f}" if name in ("GS", "PTV HI") else "{:.1f}"
        pt = "<0.001" if p < 1e-3 else f"{p:.3f}" if p < 0.01 else f"{p:.2f}"
        lines.append(f"{name.replace('%', chr(92)+'%')} & {fmt.format(st.mean(x))} & {fmt.format(st.mean(y))} & {pt} \\\\")
    if tex:
        open(tex, "w").write("\n".join([r"\begin{table}[t]", r"\centering",
            r"\caption{Public CORT prostate case (PTV\_68, 68~Gy; " + f"{len(A)}" + r" seeds per method): GS, clinical "
            r"indicators (mean over seeds; dose levels of Table~\ref{tab:indicators} scaled by 68/76), segments and "
            r"monitor units. Mann--Whitney $p$ over the seeds. $z$ uses the retuned parameters scaled by 68/76.}",
            r"\label{tab:cort}", r"\small", r"\begin{tabular}{lrrl}", r"\toprule",
            f"indicator & {la} & {lb} & $p$ \\\\", r"\midrule"] + lines + [r"\bottomrule", r"\end{tabular}", r"\end{table}"]) + "\n")
        print("table:", tex)
    if png:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        COLORS = ["#257de0", "#f47230"]; TEXT, GRID = "#1f1f1f", "#e3e3e3"; grid = np.linspace(0, 80, 161)
        fig, axes = plt.subplots(1, 5, figsize=(13, 3.0), dpi=200, sharey=True)
        for ax, (s, t) in zip(axes, [(2, "PTV_68"), (1, "Rectum"), (0, "Bladder"), (3, "Femoral heads"), (4, "Body")]):
            for k, (R, lab) in enumerate([(A, la), (B, lb)]):
                c = np.array([[100.0 * np.mean(r[s] >= g) for g in grid] for r, _ in R])
                ax.plot(grid, c.mean(axis=0), color=COLORS[k], linewidth=2, label=lab)
                ax.fill_between(grid, c.min(axis=0), c.max(axis=0), color=COLORS[k], alpha=0.12, linewidth=0)
            ax.set_title(t, color=TEXT, fontsize=10, loc="left"); ax.set_xlabel("Dose (Gy)", color=TEXT, fontsize=9)
            ax.grid(color=GRID, linewidth=0.8); ax.set_axisbelow(True)
            for sp in ("top", "right"): ax.spines[sp].set_visible(False)
            for sp in ("left", "bottom"): ax.spines[sp].set_color("#9c9c9c")
            ax.tick_params(colors=TEXT, labelsize=8)
        axes[0].set_ylabel("Volume (%)", color=TEXT, fontsize=9); axes[0].legend(frameon=False, fontsize=8, loc="lower left")
        fig.tight_layout(); fig.savefig(png); print("figure:", png)
