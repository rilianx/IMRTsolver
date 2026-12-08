#!/usr/bin/env python3
"""GS vs plan complexity (number of apertures/segments and MU) for the proposed method (at most L levels per station,
L = 3..7: results/lev<L>_*, L = 5: plans_v3_*, seed 1) and the real matRad with the objectives tuned on matRad (R61)
and L = 2..5 Xia levels (results/matrad_realr<L>_dao_*, matrad_realr_dao_*). Per instance the GS of each method is
interpolated linearly in the number of apertures (and in MU) and compared at fixed values, paired over instances.
TRT without TRT004 and without TRT005_08/_13 (matRad fails).   python3 experiments/complexity_curve.py [figdir]"""
import glob, json, os, sys, statistics as st
import numpy as np
from scipy.stats import wilcoxon
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plan_stats import rows_of, stats
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SETS = {"cerr": "experiments/cerr14.txt", "trt": "experiments/trt_test50.txt"}
def ours(ds):
    out = {}  # inst -> list of (apertures, MU, GS)
    for L, camp in [(3, "lev3"), (4, "lev4"), (5, "plans_v3"), (6, "lev6"), (7, "lev7")]:
        for inst in [l.strip() for l in open(os.path.join(ROOT, SETS[ds])) if l.strip()]:
            b = os.path.basename(inst)[:-4]; p = f"{R}/{camp}_{ds}/{b}-s1"
            if not os.path.exists(p + ".plan"): continue
            seg, mu, _, ok = stats(p + ".plan", rows_of(inst)); assert ok
            out.setdefault(b, []).append((seg, mu, float(open(p + ".conv").read().strip().split("\n")[-1].split(";")[9]), L))
    return out
def matrad(ds):
    out = {}
    for L, t in [(2, "realr2"), (3, "realr3"), (4, "realr4"), (5, "realr")]:
        for f in glob.glob(f"{R}/matrad_{t}_dao_{ds}/*.json"):
            j = json.load(open(f)); out.setdefault(j["instance"], []).append((j["segments"], j["mu"], j["gs"], L))
    return out
def interp(pts, k, x):
    p = sorted(pts, key=lambda q: q[k]); xs = [q[k] for q in p]; ys = [q[2] for q in p]
    return float(np.interp(x, xs, ys)) if xs[0] <= x <= xs[-1] else None
res = {}
for ds in ("cerr", "trt"):
    A, B = ours(ds), matrad(ds)
    insts = sorted(i for i in A if i in B and not i.startswith("TRT004"))
    res[ds] = (A, B, insts)
    print(f"\n{ds}: {len(insts)} instances")
    for name, D in (("proposed", A), ("matRad", B)):
        for L in sorted({q[3] for i in insts for q in D[i]}):
            q = [p for i in insts for p in D[i] if p[3] == L]
            print(f"  {name:8s} L={L}  apertures {st.mean(p[0] for p in q):5.1f}  MU {st.mean(p[1] for p in q):5.0f}  GS {st.mean(p[2] for p in q):+.4f}")
    for k, lab, xs in ((0, "apertures", (16, 20, 25, 30)), (1, "MU", (100, 150, 200))):
        for x in xs:
            pr = [(interp(A[i], k, x), interp(B[i], k, x)) for i in insts]; pr = [p for p in pr if None not in p]
            if len(pr) < 5: print(f"  at {lab}={x}: {len(pr)} instances in range of both"); continue
            a, b = zip(*pr); d = [y - z for y, z in zip(b, a)]
            print(f"  at {lab}={x}: n={len(pr)} proposed {st.mean(a):+.4f} matRad {st.mean(b):+.4f} "
                  f"matRad better {sum(v < 0 for v in d)}/{len(d)} p={wilcoxon(a, b).pvalue:.1e}")
if len(sys.argv) > 1:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    C, TEXT, GRID = {"proposed": "#257de0", "matRad": "#f47230"}, "#1f1f1f", "#e3e3e3"
    fig, axs = plt.subplots(2, 2, figsize=(7, 5.2), dpi=200)
    for r, ds in enumerate(("cerr", "trt")):
        A, B, insts = res[ds]
        for c, (k, xl) in enumerate(((0, "apertures (segments)"), (1, "MU (intensity units)"))):
            ax = axs[r][c]; ax.grid(color=GRID, linewidth=0.8); ax.set_axisbelow(True)
            for name, D in (("proposed", A), ("matRad", B)):
                Ls = sorted({q[3] for i in insts for q in D[i]})
                m = [(st.mean(p[k] for i in insts for p in D[i] if p[3] == L), st.mean(p[2] for i in insts for p in D[i] if p[3] == L)) for L in Ls]
                ax.plot(*zip(*m), color=C[name], marker="o", markersize=4, linewidth=2, label=name if name == "proposed" else "matRad DAO (tuned)")
                for L, (x, y) in zip(Ls, m): ax.annotate(str(L), (x, y), textcoords="offset points", xytext=(3, 3), fontsize=6, color=C[name])
            ax.set_xlabel(xl, fontsize=8, color=TEXT); ax.tick_params(labelsize=7)
            if c == 0: ax.set_ylabel(f"{ds.upper()}: mean GS", fontsize=8, color=TEXT)
            for s in ("top", "right"): ax.spines[s].set_visible(False)
    axs[0][0].legend(fontsize=7, frameon=False)
    fig.tight_layout(); fig.savefig(os.path.join(sys.argv[1], "complexity.pdf"))
