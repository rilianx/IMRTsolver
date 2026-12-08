#!/usr/bin/env python3
"""Paper table of the CORT case: both GS versions (gs_*_cort.txt = v1, gs_*_cort2.txt = v2), proposed vs z.
  python3 experiments/cort/cort_table.py <out.tex>"""
import os, sys, statistics as st
from scipy.stats import mannwhitneyu
import cort_indicators as ci
from gscore import load_scores

def column_pair(ca, cb, gs):
    _, ci.SC = load_scores(os.path.join(ci.HERE, "..", "..", "eval_functions", "cort", gs))
    A, B = ci.load(ca), ci.load(cb); out = {}
    for name, s, fn, _ in ci.IND:
        x = [ci.value(name, s, fn, r) for r in A]; y = [ci.value(name, s, fn, r) for r in B]
        p = mannwhitneyu(x, y).pvalue if len(set(x + y)) > 1 else 1.0
        out[name] = (st.mean(x), st.mean(y), p)
    return out

V1 = column_pair("v3_cort", "z2_cort", "gs_oar_cort.txt")
V2 = column_pair("v3_cort2", "z2_cort2", "gs_oar_cort2.txt")
def f(name, v): return f"{v:.3f}" if name in ("GS", "PTV HI") else f"{v:.1f}"
def mark(name, a, b, p):  # bold the better value when p < 0.05
    lower = dict((n, l) for n, _, _, l in ci.IND)[name]
    sa, sb = f(name, a), f(name, b)
    if p < 0.05 and lower is not None and a != b:
        if (a < b) == lower: sa = r"\textbf{" + sa + "}"
        else: sb = r"\textbf{" + sb + "}"
    return sa, sb
lines = []
for name, *_ in ci.IND:
    a1, b1 = mark(name, *V1[name]); a2, b2 = mark(name, *V2[name])
    lab = name.replace("%", r"\%")
    if name == "GS": lab = "GS (own version)"
    lines.append(f"{lab} & {a1} & {b1} & & {a2} & {b2} \\\\")
tex = [r"\begin{table}[t]", r"\centering",
       r"\caption{Public CORT prostate case (PTV\_68, 68~Gy), mean over 10 seeds per method, with two versions of the GS: "
       r"v1 adds linear mean-dose terms for the femoral heads and the body; v2 keeps only the criteria of the main GS "
       r"(scaled by 68/76) and a hard constraint $D_5\le50$~Gy on the femoral heads. Bold: better value, Mann--Whitney "
       r"$p<0.05$ over the seeds. Dose levels of Table~\ref{tab:indicators} scaled by 68/76; MU in intensity units.}",
       r"\label{tab:cort}", r"\small", r"\begin{tabular}{lrrcrr}", r"\toprule",
       r"& \multicolumn{2}{c}{GS v1} & & \multicolumn{2}{c}{GS v2} \\ \cmidrule{2-3}\cmidrule{5-6}",
       r"indicator & proposed & $z$ & & proposed & $z$ \\", r"\midrule"] + lines + [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
open(sys.argv[1], "w").write("\n".join(tex) + "\n"); print("ok", sys.argv[1])
