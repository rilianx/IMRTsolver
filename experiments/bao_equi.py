#!/usr/bin/env python3
"""Baseline for BAO: the best equidistant set of 5 angles with the same budget.

  python3 experiments/bao_equi.py <patient> <out.json> [--seed S] [--budget EVALS] [-j N] -- <solver args>

Runs the intensity ILS (from a uniform plan) on every equidistant set of 5 angles of the patient with budget/n
evaluations each (n sets: 14 for TRT/CERR, a, a+70, ..., a+280 with a = 0, 5, ..., 65; 12 for CORT, a, a+72, ...,
with a = 0, 6, ..., 66) and keeps the best (value of every set in the json).
"""
import os, sys, json, time, argparse
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bao_data as B
from bao_search import Search

def equi_sets(patient):
    if patient.startswith("CORT"): return [[a + 72 * k for k in range(5)] for a in range(0, 72, 6)]
    return [[a + 70 * k for k in range(5)] for a in range(0, 70, 5)]

if __name__ == "__main__":
    argv = sys.argv[1:]; k = argv.index("--"); argv, solver = argv[:k], argv[k + 1:]
    ap = argparse.ArgumentParser()
    ap.add_argument("patient"); ap.add_argument("out")
    ap.add_argument("--seed", type=int, default=1); ap.add_argument("-j", type=int, default=4)
    ap.add_argument("--budget", type=int, default=200000)
    a = ap.parse_args(argv)
    sets = equi_sets(a.patient); ne = a.budget // len(sets)
    import tempfile
    t0 = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        a.start = sets[0]
        S = Search(a, solver, tmp)
        with ThreadPoolExecutor(a.j) as ex:
            res = list(ex.map(lambda s: S.run(sorted(s), None, ne, a.seed)[0], sets))
    best = min(range(len(sets)), key=lambda i: res[i])
    json.dump(dict(patient=a.patient, seed=a.seed, budget=a.budget, evals_per_set=ne, time=time.time() - t0,
                   sets=[dict(angles=s, value=v) for s, v in zip(sets, res)],
                   angles=sorted(sets[best]), value=res[best]), open(a.out, "w"), indent=1)
    print(a.patient, "best", sets[best], f"{res[best]:.4f}", "first set", f"{res[0]:.4f}",
          "rank of the first set", sorted(res).index(res[0]) + 1, "/", len(sets), flush=True)
