#!/usr/bin/env python3
"""Ablation table: the GS+HD objective recomputed from the dose files (.fm) of each campaign, so variants with
other evaluators are comparable.

  python3 experiments/ablation_table.py <reference campaign>[=label] <campaign>[=label] ... [--exclude PREFIX] [--scores gs_oar_file (default GS+HD)]

Per campaign: non admissible runs, mean over instances of the seed mean of GS+HD (admissible runs; non admissible
runs count with their penalized value), instances better/worse than the reference, Wilcoxon p, mean time (s).
"""
import os, sys, glob, statistics as st
import numpy as np
from scipy.stats import wilcoxon
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")

SCORES = os.path.join(os.path.dirname(RES), "..", "eval_functions/hd/gs_oar_rDhighA15_0.5.txt")

def gs_hd(fm):
    import gscore as G
    _, sc = G.load_scores(SCORES)
    v, adm, _ = G.gs_relu(sc, fm)
    return v, adm

def load(name, excl):
    out = {}
    for f in sorted(glob.glob(os.path.join(RES, name, "*.fm"))):
        inst = os.path.basename(f).rsplit("-s", 1)[0]
        if excl and inst.startswith(excl): continue
        fm = [np.array([float(x) for x in l.strip().strip(",").split(",")]) for l in open(f) if l.strip()]
        t = float(open(f[:-3] + ".conv").read().strip().splitlines()[-1].split(";")[1])
        v, adm = gs_hd(fm)
        out.setdefault(inst, []).append((v, adm, t))
    return out

sys.path.insert(0, os.path.dirname(RES))
args = sys.argv[1:]; excl = None
if "--scores" in args: SCORES = args[args.index("--scores") + 1]; args = [a for a in args if a not in ("--scores", SCORES)]
if "--exclude" in args: excl = args[args.index("--exclude") + 1]; args = [a for a in args if a not in ("--exclude", excl)]
camps = [(a.split("=", 1) + [a])[:2] for a in args]
data = {n: load(n, excl) for n, _ in camps}
ref = data[camps[0][0]]
print("| variante | no adm. | GS+HD media | mediana | mejor/peor vs ref. | p | tiempo (s) |")
print("|---|---|---|---|---|---|---|")
for n, label in camps:
    D = data[n]; common = sorted(set(D) & set(ref))
    m = {i: st.mean(v for v, _, _ in D[i]) for i in common}
    mr = {i: st.mean(v for v, _, _ in ref[i]) for i in common}
    nonadm = sum(1 for i in D for _, a, _ in D[i] if not a); nr = sum(len(D[i]) for i in D)
    t = st.mean(t for i in D for _, _, t in D[i])
    a = [mr[i] for i in common]; b = [m[i] for i in common]
    if n == camps[0][0]: bw, p = "", ""
    else:
        bw = f"{sum(y < x for x, y in zip(a, b))}/{sum(y > x for x, y in zip(a, b))}"
        p = f"{wilcoxon(a, b).pvalue:.1e}" if any(x != y for x, y in zip(a, b)) else "1"
    print(f"| {label} | {nonadm}/{nr} | {st.mean(b):.4f} | {st.median(b):.4f} | {bw} | {p} | {t:.1f} |")
