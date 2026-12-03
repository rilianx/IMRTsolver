#!/usr/bin/env python3
"""Summary of ILS traces (--ils-trace): how often a perturbation + local search improves, and when the search stalls.

  python3 experiments/ils_trace.py <label>=<glob of trace csv> [...]

Per run: ILS iterations, % of iterations that improve the best (search function), evaluations of the last
improvement (% of the budget), and the best objective (OF = gs_oar of the improving plans) reached at 10%, 25%,
50% and 100% of the budget.
"""
import sys, glob, csv, statistics as st

def load(f):
    rows = list(csv.DictReader(open(f), delimiter=";"))
    return [{k: float(v) for k, v in r.items()} for r in rows]

def summary(rows, budget):
    it = rows[1:]                                   # iteration 0 is the first local search (no perturbation)
    imp = [r for r in it if r["improved"]]
    best_of, cur = {}, None
    marks = [0.1, 0.25, 0.5, 1.0]
    for r in rows:
        if r["improved"]: cur = r["ls_OF"] if cur is None else min(cur, r["ls_OF"])
        for m in marks:
            if r["evals"] <= m * budget: best_of[m] = cur
    return dict(iters=len(it), pimp=100 * len(imp) / max(1, len(it)),
                last=100 * (imp[-1]["evals"] if imp else rows[0]["evals"]) / budget,
                ls_evals=st.median([b["evals"] - a["evals"] for a, b in zip(rows, rows[1:])]) if len(rows) > 1 else 0,
                **{f"OF@{int(m*100)}%": best_of.get(m) for m in marks})

if __name__ == "__main__":
    for arg in sys.argv[1:]:
        label, pat = arg.split("=", 1)
        runs = [load(f) for f in sorted(glob.glob(pat))]
        budget = max(r[-1]["evals"] for r in runs)
        S = [summary(r, budget) for r in runs]
        keys = list(S[0])
        print(f"## {label}: {len(S)} runs, budget {budget:.0f} evaluations (median over runs)")
        for k in keys:
            vals = [s[k] for s in S if s[k] is not None]
            print(f"  {k:10s} {st.median(vals):10.4f}")
