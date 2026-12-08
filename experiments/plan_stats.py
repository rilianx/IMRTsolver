#!/usr/bin/env python3
"""Deliverability statistics of the final plans saved with campaign.py --plan (run_plans.sh).

  python3 experiments/plan_stats.py <instances file> <campaign A> <campaign B> [--exclude PREFIX]

In the IBO model each station has at most 5 intensity levels and unimodal rows (a leaf pair per row), so the
plan of a station is delivered in step-and-shoot as nested segments, one per distinct positive intensity level
(segment k open where intensity >= level k, weight level_k - level_{k-1}). Per plan:
  segments = sum over stations of the number of distinct positive levels (checked: rows unimodal),
  MU       = sum over stations of the maximum intensity (sum of the segment weights, intensity units),
  open     = mean open area per segment (beamlets).
Averaged over seeds per instance; A vs B paired Wilcoxon over instances.
"""
import os, sys, statistics as st
import numpy as np
from scipy.stats import wilcoxon
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from campaign import coord_file, RES

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def rows_of(inst):
    """for each angle of the instance: list of rows, each a list of beamlet indices ordered by column"""
    angles = [int(a) for a in open(os.path.join(ROOT, inst)).readline().split()]
    files = dict(l.strip().split(";") for l in open(os.path.join(ROOT, coord_file(inst))) if l.strip())
    out = []
    for a in angles:
        xy = [tuple(map(float, l.split()[1:3])) for l in open(os.path.join(ROOT, files[str(a)])) if l.strip()]
        rows = {}
        for i, (x, y) in enumerate(xy): rows.setdefault(x, []).append((y, i))
        out.append([[i for _, i in sorted(r)] for _, r in sorted(rows.items())])
    return out

def unimodal(v):
    k = int(np.argmax(v))
    return all(v[j] <= v[j+1] for j in range(k)) and all(v[j] >= v[j+1] for j in range(k, len(v)-1))

def stats(plan, rows):
    seg = mu = area = 0; ok = True
    for line, rws in zip(open(plan), rows):
        I = np.array([int(x) for x in line.split()])
        levels = sorted(set(I[I > 0]))
        seg += len(levels); mu += int(I.max())
        area += sum(int((I >= l).sum()) for l in levels)
        ok &= all(unimodal(I[r]) for r in rws)
    return seg, mu, area / max(seg, 1), ok

def campaign(name, insts, cache):
    res = {}
    for inst in insts:
        b = os.path.basename(inst)[:-4]
        for s in (1, 2, 3):
            p = os.path.join(RES, name, f"{b}-s{s}.plan")
            if not os.path.exists(p): continue
            if inst not in cache: cache[inst] = rows_of(inst)
            res.setdefault(b, []).append(stats(p, cache[inst]))
    return res

if __name__ == "__main__":
    a = sys.argv[1:]; excl = None
    if "--exclude" in a: excl = a[a.index("--exclude")+1]; a = a[:a.index("--exclude")]
    insts = [l.strip() for l in open(a[0]) if l.strip()]
    cache = {}
    A, B = campaign(a[1], insts, cache), campaign(a[2], insts, cache)
    common = [i for i in A if i in B and not (excl and i.startswith(excl))]
    print(f"{len(common)} instances; {a[1]} vs {a[2]}; rows unimodal: "
          f"{all(r[3] for i in common for r in A[i]+B[i])}")
    print("| indicator | A | B | B lower/higher | p |\n|---|---|---|---|---|")
    for k, name in enumerate(["segments", "MU (intensity units)", "open area per segment (beamlets)"]):
        x = [st.mean(r[k] for r in A[i]) for i in common]; y = [st.mean(r[k] for r in B[i]) for i in common]
        lo = sum(q < p_ for p_, q in zip(x, y)); hi = sum(q > p_ for p_, q in zip(x, y))
        p = wilcoxon(x, y).pvalue if any(p_ != q for p_, q in zip(x, y)) else 1.0
        print(f"| {name} | {st.mean(x):.1f} | {st.mean(y):.1f} | {lo}/{hi} | {p:.1e} |")
