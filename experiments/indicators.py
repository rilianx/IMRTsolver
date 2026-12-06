#!/usr/bin/env python3
"""Clinical indicators and DVH from the dose files (.fm) of campaigns run with --fm.

  python3 experiments/indicators.py <campaign A>[=label] <campaign B>[=label] [--png dvh.png] [--csv out.csv] [--exclude INSTANCE_PREFIX]

The .fm files have one line per organ (comma separated voxel doses): 0 = bladder, 1 = rectum, 2 = PTV.
Indicators are averaged over the seeds of each instance; A and B are compared instance by instance
(mean over instances, instances where B is better/worse, paired Wilcoxon test).
"""
import os, sys, glob, statistics as st
import numpy as np

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
PRESCRIPTION = 76.0

def D(d, x):      # dose received by at least x% of the volume
    return float(np.percentile(d, 100 - x, method="lower"))
def V(d, g):      # % of the volume receiving at least g Gy
    return 100.0 * float(np.mean(d >= g))

# (name, structure index, function, lower is better?)
INDICATORS = [
    ("PTV D98", 2, lambda d: D(d, 98), False),
    ("PTV D95", 2, lambda d: D(d, 95), False),
    ("PTV D50", 2, lambda d: D(d, 50), None),
    ("PTV D2", 2, lambda d: D(d, 2), True),
    ("PTV Dmax", 2, lambda d: float(d.max()), True),
    ("PTV HI=(D2-D98)/D50", 2, lambda d: (D(d, 2) - D(d, 98)) / D(d, 50), True),
    ("PTV V95% (72.2 Gy) %", 2, lambda d: V(d, 0.95 * PRESCRIPTION), False),
    ("PTV V107% (81.3 Gy) %", 2, lambda d: V(d, 1.07 * PRESCRIPTION), True),
    ("Rectum Dmean", 1, lambda d: float(d.mean()), True),
    ("Rectum V50 %", 1, lambda d: V(d, 50), True),
    ("Rectum V60 %", 1, lambda d: V(d, 60), True),
    ("Rectum V65 %", 1, lambda d: V(d, 65), True),
    ("Rectum V70 %", 1, lambda d: V(d, 70), True),
    ("Rectum V75 %", 1, lambda d: V(d, 75), True),
    ("Bladder Dmean", 0, lambda d: float(d.mean()), True),
    ("Bladder V65 %", 0, lambda d: V(d, 65), True),
    ("Bladder V70 %", 0, lambda d: V(d, 70), True),
    ("Bladder V75 %", 0, lambda d: V(d, 75), True),
    ("Bladder V80 %", 0, lambda d: V(d, 80), True),
]

def read_fm(f):
    return [np.array([float(x) for x in l.strip().strip(",").split(",")]) for l in open(f) if l.strip()]

def load(name):
    """instance -> list of dose distributions (one per seed)"""
    out = {}
    for f in sorted(glob.glob(os.path.join(RES, name, "*.fm"))):
        inst = os.path.basename(f).rsplit("-s", 1)[0]
        out.setdefault(inst, []).append(read_fm(f))
    return out

def indicators(runs):
    return {name: st.mean(fn(r[s]) for r in runs) for name, s, fn, _ in INDICATORS}

def dvh(d, grid):
    return np.array([100.0 * np.mean(d >= g) for g in grid])

if __name__ == "__main__":
    from scipy.stats import wilcoxon
    args = sys.argv[1:]; png = csv = None
    if "--png" in args: png = args[args.index("--png")+1]; args = [a for a in args if a not in ("--png", png)]
    if "--csv" in args: csv = args[args.index("--csv")+1]; args = [a for a in args if a not in ("--csv", csv)]
    excl = None
    if "--exclude" in args: excl = args[args.index("--exclude")+1]; args = [a for a in args if a not in ("--exclude", excl)]
    names = [a.split("=", 1)[0] for a in args[:2]]
    labels = [a.split("=", 1)[1] if "=" in a else a for a in args[:2]]
    A, B = load(names[0]), load(names[1])
    common = sorted(i for i in set(A) & set(B) if not (excl and i.startswith(excl)))
    IA = {i: indicators(A[i]) for i in common}; IB = {i: indicators(B[i]) for i in common}
    print(f"{len(common)} instances; {labels[0]} vs {labels[1]}")
    print(f"| indicator | {labels[0]} | {labels[1]} | {labels[1]} better/worse | p |")
    print("|---|---|---|---|---|")
    rows = []
    for name, _, _, lower in INDICATORS:
        a = [IA[i][name] for i in common]; b = [IB[i][name] for i in common]
        p = wilcoxon(a, b).pvalue if any(x != y for x, y in zip(a, b)) else 1.0
        if lower is None: bw = "-"
        else:
            better = sum((y < x) if lower else (y > x) for x, y in zip(a, b))
            worse = sum((y > x) if lower else (y < x) for x, y in zip(a, b))
            bw = f"{better}/{worse}"
        print(f"| {name} | {st.mean(a):.2f} | {st.mean(b):.2f} | {bw} | {p:.1e} |")
        rows.append((name, st.mean(a), st.mean(b), bw, p))
    if csv:
        with open(csv, "w") as f:
            f.write("indicator,A,B,B_better_worse,p\n")
            for r in rows: f.write(f"{r[0]},{r[1]:.4f},{r[2]:.4f},{r[3]},{r[4]:.3g}\n")
    if png:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        COLORS = ["#257de0", "#f47230"]; TEXT, GRID = "#1f1f1f", "#e3e3e3"
        grid = np.linspace(0, 90, 181)
        fig, axes = plt.subplots(1, 3, figsize=(10, 3.4), dpi=200, sharey=True)
        EN = os.environ.get("PLOT_LANG") == "en"  # English labels (paper)
        for ax, (s, title) in zip(axes, [(2, "PTV"), (1, "Rectum" if EN else "Recto"), (0, "Bladder" if EN else "Vejiga")]):
            for k, (R, lab) in enumerate([(A, labels[0]), (B, labels[1])]):
                curves = np.array([np.mean([dvh(r[s], grid) for r in R[i]], axis=0) for i in common])
                m = curves.mean(axis=0)
                ax.plot(grid, m, color=COLORS[k], linewidth=2, label=lab)
                ax.fill_between(grid, np.percentile(curves, 10, axis=0), np.percentile(curves, 90, axis=0),
                                color=COLORS[k], alpha=0.12, linewidth=0)
            ax.set_title(title, color=TEXT, fontsize=10, loc="left")
            ax.set_xlabel("Dose (Gy)" if EN else "Dosis (Gy)", color=TEXT, fontsize=9)
            ax.grid(color=GRID, linewidth=0.8); ax.set_axisbelow(True)
            for sp in ("top", "right"): ax.spines[sp].set_visible(False)
            for sp in ("left", "bottom"): ax.spines[sp].set_color("#9c9c9c")
            ax.tick_params(colors=TEXT, labelsize=8)
        axes[0].set_ylabel("Volume (%)" if EN else "Volumen (%)", color=TEXT, fontsize=9)
        axes[0].legend(frameon=False, fontsize=8, loc="lower left")
        fig.suptitle(f"Mean DVH ({len(common)} instances; band: 10-90 percentiles)" if EN else f"DVH promedio ({len(common)} instancias; banda: percentiles 10-90)", color=TEXT, fontsize=10, x=0.01, ha="left")
        fig.tight_layout(); fig.savefig(png); print("figure:", png)
