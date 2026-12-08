#!/usr/bin/env python3
"""LaTeX table of the clinical indicators (paper): reads the CSVs of indicators.py (A = z, B = proposed) for CERR
and TRT and writes paper/tables/indicators.tex.
  python3 experiments/paper_indicators_tex.py <cerr.csv> <trt.csv> <out.tex>"""
import sys, csv, os
LABEL = os.environ.get("TAB_LABEL", "tab:indicators")
BNAME = os.environ.get("TAB_B", "proposed")
CAPTION = os.environ.get("TAB_CAPTION")
def rd(f): return {r["indicator"]: r for r in csv.DictReader(open(f))}
C, T = rd(sys.argv[1]), rd(sys.argv[2])
def p(x):
    x = float(x)
    return "<0.001" if x < 1e-3 else f"{x:.2f}" if x >= 0.01 else f"{x:.3f}"
cap = CAPTION or (r"Clinical indicators (mean over instances of the mean over seeds): $z$ (irace) vs.\ the proposed method; "
       r"``b/w'': instances where the proposed method is better/worse; paired Wilcoxon $p$. TRT without TRT004.")
out = [r"\begin{table}[t]", r"\centering", r"\caption{" + cap + "}",
       r"\label{" + LABEL + "}", r"\small", r"\begin{adjustbox}{max width=\linewidth}", r"\begin{tabular}{lrrlrrrl}", r"\toprule",
       r"& \multicolumn{3}{c}{CERR (14)} & & \multicolumn{3}{c}{TRT (40)} \\ \cmidrule{2-4}\cmidrule{6-8}",
       r"indicator & $z$ & " + BNAME + r" & b/w ($p$) & & $z$ & " + BNAME + r" & b/w ($p$) \\", r"\midrule"]
for name in C:
    a, b = C[name], T[name]
    lab = name.replace("%", r"\%").replace("V107\\% (81.3 Gy) \\%", "V107\\% (\\%)").replace("V95\\% (72.2 Gy) \\%", "V95\\% (\\%)")
    lab = lab.replace("HI=(D2-D98)/D50", "HI").replace(" \\%", " (\\%)")
    out.append(f"{lab} & {float(a['A']):.2f} & {float(a['B']):.2f} & {a['B_better_worse']} ({p(a['p'])}) & & "
               f"{float(b['A']):.2f} & {float(b['B']):.2f} & {b['B_better_worse']} ({p(b['p'])}) \\\\")
out += [r"\bottomrule", r"\end{tabular}", r"\end{adjustbox}", r"\end{table}"]
open(sys.argv[3], "w").write("\n".join(out) + "\n"); print("ok", sys.argv[3])
