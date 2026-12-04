#!/usr/bin/env python3
"""Table of run_restarts.sh (FMO 10% sample, ILS seed 1, 50 000 ILS evaluations in total):
A = 1 FMO + ILS 50 000; B = best of 4 (FMO + ILS 12 500); C = 4 (FMO + ILS 2 500), best continued with ILS 40 000.
Per group: mean final GS, mean total CPU time (FMOs + ILS), and A/B/C wins over A; Wilcoxon B-A and C-A."""
import os, json, statistics as st
from scipy.stats import wilcoxon
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
def last(c, i):
    v = open(os.path.join(R, c, f"{i}-s1.conv")).read().strip().split("\n")[-1].split(";"); return float(v[9]), float(v[1])
def fmo(k, i):
    j = json.load(open(os.path.join(R, "fmo_s0.1" if k == 0 else f"fmo_s0.1_r{k}", i + ".json"))); return j["cpu_fmo"] + j["cpu_round"]
rows = {}
for ds, f in (("cerr", "cerr14.txt"), ("trt", "trt_test50.txt")):
    for i in [os.path.basename(l.strip())[:-4] for l in open(os.path.join(R, "..", f)) if l.strip()]:
        if i.startswith("TRT004"): continue
        g = i[:6] if i.startswith("TRT") else "CERR"
        a = last(f"curves0.1_fmo_{ds}", i); a = (a[0], a[1] + fmo(0, i))
        b = [last(f"rs_b{k}_{ds}", i) for k in range(4)]
        b = (min(x[0] for x in b), sum(x[1] for x in b) + sum(fmo(k, i) for k in range(4)))
        c1 = [last(f"rs_c1{k}_{ds}", i) for k in range(4)]; c2 = last(f"rs_c2_{ds}", i)
        c = (min([c2[0]] + [x[0] for x in c1]), c2[1] + sum(x[1] for x in c1) + sum(fmo(k, i) for k in range(4)))
        rows.setdefault(g, []).append((a, b, c)); rows.setdefault("TRT (40)" if g != "CERR" else "_", []).append((a, b, c))
print(f"{'grupo':9s} {'n':>2s} {'A gs':>8s} {'A t':>5s} {'B gs':>8s} {'B t':>5s} {'C gs':>8s} {'C t':>5s}  B<A  C<A  p(B)   p(C)")
for g, v in sorted(rows.items()):
    if g == "_": continue
    m = lambda k, j: st.mean(x[k][j] for x in v)
    dB = [x[1][0] - x[0][0] for x in v]; dC = [x[2][0] - x[0][0] for x in v]
    print(f"{g:9s} {len(v):2d} {m(0,0):8.4f} {m(0,1):5.0f} {m(1,0):8.4f} {m(1,1):5.0f} {m(2,0):8.4f} {m(2,1):5.0f}  "
          f"{sum(d < 0 for d in dB):3d} {sum(d < 0 for d in dC):4d}  {wilcoxon(dB).pvalue:.3f}  {wilcoxon(dC).pvalue:.3f}")
