#!/usr/bin/env python3
"""Multi-start ILS from perturbed roundings of the continuous FMO solution (same total ILS budget).

  python3 experiments/multistart.py <fmo_dir> <instances.txt> <out_dir> [-j N] [--budget B] [--k K] [--sigma S ...]

fmo_dir: output of fmo_baseline.py (<inst>.plan and the continuous fluence <inst>.x.npy).
Arms (per instance, budget B ILS evaluations in total):
  single:      1 ILS from the FMO plan, B evaluations
  seeds:       K ILS from the FMO plan (different seeds), B/K each; best
  noise<S>:    K ILS from roundings of x * exp(S * N(0,1)) (per beamlet), B/K each; best
  noise<S>+:   K ILS of B/(2K) from those roundings, then the best continues B/2
Writes <out_dir>/<inst>.json.
"""
import os, sys, json, time, argparse, tempfile
import numpy as np
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lower_bound as LB, gscore as G, fmo_baseline as F, station_kick as K

def rounding(x, rows, offsets, ev):
    """deliverable plan of the fluence x with the smallest scaling >= 1 that keeps it admissible"""
    lo, hi = 1.0, 1.0; y = F.deliverable(x, rows, offsets, hi)
    while not ev(y)[1] and hi < 3.0: lo, hi = hi, hi * 1.05; y = F.deliverable(x, rows, offsets, hi)
    if lo < hi:
        for _ in range(8):
            mid = (lo + hi) / 2; ym = F.deliverable(x, rows, offsets, mid)
            if ev(ym)[1]: hi, y = mid, ym
            else: lo = mid
    return y

def one(args):
    inst, fmo_dir, out_dir, B, k, sigmas = args
    name = os.path.basename(inst)[:-4]
    mats = LB.load(inst); _, scores = G.load_scores(os.path.join(K.ROOT, K.SCORES))
    ev = lambda v: G.gs_relu(scores, [M @ v for M in mats])
    _, rows = F.station_rows(inst)
    sizes = [sum(len(r) for r in rs) for rs in rows]; offsets = list(np.cumsum([0] + sizes)[:-1])
    x = np.load(os.path.join(fmo_dir, name + ".x.npy")); plan = os.path.join(fmo_dir, name + ".plan")
    tmp = tempfile.mkdtemp(dir=out_dir); res = dict(instance=name)
    run = lambda p, e, s, tag: K.ils(inst, p, e, s, os.path.join(tmp, tag + ".out.plan"))[0]
    res["single"] = run(plan, B, 1, "single")
    res["seeds_all"] = [run(plan, B // k, s, f"seed{s}") for s in range(1, k + 1)]
    res["seeds"] = min(res["seeds_all"])
    rng = np.random.default_rng(12345)
    for sg in sigmas:
        starts, gs0 = [], []
        for j in range(k):
            y = rounding(x * np.exp(sg * rng.standard_normal(len(x))), rows, offsets, ev)
            p = os.path.join(tmp, f"n{sg}_{j}.plan"); K.write_plan(p, y, offsets, sizes); starts.append(p); gs0.append(ev(y)[0])
        vals = [run(p, B // k, j + 1, f"n{sg}_{j}") for j, p in enumerate(starts)]
        res[f"noise{sg}_start"] = gs0; res[f"noise{sg}_all"] = vals; res[f"noise{sg}"] = min(vals)
        half = [run(p, B // (2 * k), j + 1, f"h{sg}_{j}") for j, p in enumerate(starts)]
        b = int(np.argmin(half))
        res[f"noise{sg}+"] = min(half[b], run(os.path.join(tmp, f"h{sg}_{b}.out.plan"), B // 2, 7, f"c{sg}"))
    json.dump(res, open(os.path.join(out_dir, name + ".json"), "w"), indent=1, default=float)
    print(name, " ".join(f"{a} {v:.4f}" for a, v in res.items() if isinstance(v, float)), flush=True)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("fmo_dir"); ap.add_argument("instances"); ap.add_argument("out_dir")
    ap.add_argument("-j", type=int, default=1); ap.add_argument("--budget", type=int, default=20000)
    ap.add_argument("--k", type=int, default=4); ap.add_argument("--sigma", type=float, nargs="+", default=[0.1, 0.3])
    a = ap.parse_args(); os.makedirs(a.out_dir, exist_ok=True)
    insts = [l.strip() for l in open(a.instances) if l.strip()]
    insts = [i for i in insts if not os.path.exists(os.path.join(a.out_dir, os.path.basename(i)[:-4] + ".json"))]
    with ProcessPoolExecutor(a.j) as ex:
        list(ex.map(one, [(i, a.fmo_dir, a.out_dir, a.budget, a.k, a.sigma) for i in insts]))
