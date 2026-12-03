#!/usr/bin/env python3
"""Table of BAO results: python3 experiments/bao_table.py <dir> [base config]
<dir>/<config>_<patient>_s<seed>.json (bao_search.py). Mean GS per patient and config, and the best angles;
for each config, better/worse runs than the base (paired by patient and seed) and the value at some budgets."""
import os, sys, glob, json, re
from collections import defaultdict
import numpy as np

d = sys.argv[1]; base = sys.argv[2] if len(sys.argv) > 2 else "fixed"
R = defaultdict(dict)
for f in glob.glob(os.path.join(d, "*.json")):
    m = re.match(r"(.+)_(CERR|TRT\d+|CORTP)_s(\d+)\.json", os.path.basename(f))
    R[m.group(1)][m.group(2), int(m.group(3))] = json.load(open(f))
confs = sorted(R, key=lambda c: (c != base, c)); pats = sorted({p for c in R for p, _ in R[c]})

def at(r, b):
    v = [e["value"] for e in r.get("log", []) if e["evals"] <= b]
    return min(v) if v else np.nan

print("| config | " + " | ".join(pats) + " | mean | better/worse vs " + base + " | 50k | 100k | time (s) |")
print("|" + "---|" * (len(pats) + 6))
for c in confs:
    row = [np.mean([r["value"] for (p, s), r in R[c].items() if p == q] or [np.nan]) for q in pats]
    common = [k for k in R[c] if k in R[base]]
    bw = sum(R[c][k]["value"] < R[base][k]["value"] for k in common), sum(R[c][k]["value"] > R[base][k]["value"] for k in common)
    print(f"| {c} | " + " | ".join(f"{v:.4f}" for v in row) + f" | {np.nanmean(row):.4f} | {bw[0]}/{bw[1]} | "
          f"{np.nanmean([at(r, 50000) for r in R[c].values()]):.4f} | {np.nanmean([at(r, 100000) for r in R[c].values()]):.4f} | "
          f"{np.mean([r['time'] for r in R[c].values()]):.0f} |")
print()
for c in confs:
    if c == base: continue
    print(c, "; ".join(f"{p} s{s}: {'-'.join(map(str, r['angles']))} ({r['value']:.4f})" for (p, s), r in sorted(R[c].items())))
