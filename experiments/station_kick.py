#!/usr/bin/env python3
"""Escape from local optima of the ILS by re-optimizing one station in the continuous space ("station kick").

From a saved plan (a local optimum of the ILS, --output-plan), a kick fixes the other stations, solves the FMO LP
(fmo_baseline.solve_fmo) for the beamlets of one station only, makes it deliverable again (unimodal rows, <= 5
levels, smallest scaling >= 1 of the station that keeps the plan admissible) and the ILS continues from it.

  python3 experiments/station_kick.py <out_dir> <plan>... [-j N] [--rounds R] [--evals E] [--seed S]

For each plan (<dir>/<tag>_<instance>.plan; the instance is data/TRT00X/<instance>.txt or data/Equidistantes/...):
  base:  ILS from the plan with R*E evaluations
  kick:  R rounds; round r kicks station r mod 5 of the best plan and runs the ILS with E evaluations from it;
         the result is kept if it is better (gs_oar). Same total number of ILS evaluations as base.
Writes <out_dir>/<tag>_<instance>.json.
"""
import os, sys, json, time, argparse, subprocess, tempfile
import numpy as np
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lower_bound as LB, gscore as G, fmo_baseline as F
from campaign import coord_file

ROOT = LB.ROOT
SCORES = "eval_functions/hd/gs_oar_ptv_0.5.txt"
GS = ("--of=1 --sf=0 --targeted --min-delta=1e-5 --perturbation-size=4 --swap-candidates=11 "
      "--neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5 "
      "--evals=eval_functions/hd/gs_ils_ptv_0.5.txt," + SCORES).split()

def instance_of(plan):
    n = os.path.basename(plan)[:-5].split("_", 1)[1]
    return f"data/TRT00X/{n}.txt" if n.startswith("TRT") else f"data/Equidistantes/{n}.txt"

def read_plan(path): return [np.array(l.split(), dtype=float) for l in open(path) if l.strip()]
def write_plan(path, y, offsets, sizes):
    with open(path, "w") as f:
        for o, n in zip(offsets, sizes): f.write(" ".join(str(int(v)) for v in y[o:o + n]) + "\n")

def ils(inst, plan, evals, seed, out_plan):
    cmd = [os.path.join(ROOT, "AS"), f"--file-dep={inst}", f"--file-coord={coord_file(inst)}", f"--seed={seed}",
           f"--maxeval={evals}", f"--initial-plan={plan}", f"--output-plan={out_plan}"] + GS
    t = time.time(); r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    best = [l for l in r.stdout.splitlines() if "Best solution found" in l]
    if not best: raise RuntimeError(r.stdout[-500:] + r.stderr[-500:])
    return float(best[-1].split()[-1]), time.time() - t

def kick(y, s, mats, scores, rows, offsets, sizes, time_limit):
    o, n = offsets[s], sizes[s]
    cols = np.arange(o, o + n); other = np.setdiff1d(np.arange(len(y)), cols)
    fixed = [M[:, other] @ y[other] for M in mats]
    Ms = [M[:, cols] for M in mats]
    cover = {}
    for sc in scores:                 # voxels covered now by the plan (>= min): exact coverage, the plan stays feasible
        if sc["max"] <= 0:
            d = mats[sc["organ"]] @ y; cover[sc["organ"]] = np.where(d >= sc["min"] - 1e-6)[0]
    t = time.time(); xs, status = F.solve_fmo(scores, Ms, time_limit, fixed=fixed, cover=cover); t_lp = time.time() - t
    ev = lambda v: G.gs_relu(scores, [M @ v for M in mats])
    cont = y.copy(); cont[cols] = xs
    def station(scale):
        z = np.zeros(n)
        for r in rows[s]:
            idx = np.array(r); z[idx] = F.unimodal(np.minimum(scale * xs[idx], F.MAXI))
        v = y.copy(); v[cols] = F.quantize(z); return v
    lo, hi = 1.0, 1.0; v = station(hi)
    while not ev(v)[1] and hi < 3.0: lo, hi = hi, hi * 1.05; v = station(hi)
    if lo < hi:
        for _ in range(8):
            mid = (lo + hi) / 2; vm = station(mid)
            if ev(vm)[1]: hi, v = mid, vm
            else: lo = mid
    return v, dict(station=s, status=status, t_lp=t_lp, scale=hi, gs_cont=ev(cont)[0], gs_round=ev(v)[0])

def one(args):
    plan, out_dir, rounds, evals, seed, time_limit = args
    tag = os.path.basename(plan)[:-5]; inst = instance_of(plan)
    mats = LB.load(inst); _, scores = G.load_scores(os.path.join(ROOT, SCORES))
    _, rows = F.station_rows(inst)
    sizes = [sum(len(r) for r in rs) for rs in rows]; offsets = list(np.cumsum([0] + sizes)[:-1])
    y0 = np.concatenate(read_plan(plan))
    gs0 = G.gs_relu(scores, [M @ y0 for M in mats])[0]
    tmp = tempfile.mkdtemp(dir=out_dir)
    base, t_base = ils(inst, plan, rounds * evals, seed, os.path.join(tmp, "base.plan"))
    best, ybest, hist, t_kick = gs0, y0, [], 0.0
    for r in range(rounds):
        s = r % len(sizes)
        v, info = kick(ybest, s, mats, scores, rows, offsets, sizes, time_limit)
        kp = os.path.join(tmp, f"k{r}.plan"); write_plan(kp, v, offsets, sizes)
        val, t = ils(inst, kp, evals, seed + r, os.path.join(tmp, f"r{r}.plan"))
        info.update(gs_ils=val, t_ils=t); hist.append(info); t_kick += info["t_lp"] + t
        if val < best: best, ybest = val, np.concatenate(read_plan(os.path.join(tmp, f"r{r}.plan")))
    res = dict(plan=tag, start=gs0, base=base, t_base=t_base, kick=best, t_kick=t_kick, rounds=hist)
    json.dump(res, open(os.path.join(out_dir, tag + ".json"), "w"), indent=1, default=float)
    print(f"{tag} start {gs0:.4f} base {base:.4f} kick {best:.4f} "
          f"(kicks: {' '.join(f'{h['gs_round']:.3f}->{h['gs_ils']:.3f}' for h in hist)}) t {t_base:.0f}/{t_kick:.0f}s", flush=True)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir"); ap.add_argument("plans", nargs="+"); ap.add_argument("-j", type=int, default=1)
    ap.add_argument("--rounds", type=int, default=5); ap.add_argument("--evals", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=2); ap.add_argument("--time-limit", type=float, default=600)
    a = ap.parse_args(); os.makedirs(a.out_dir, exist_ok=True)
    todo = [p for p in a.plans if not os.path.exists(os.path.join(a.out_dir, os.path.basename(p)[:-5] + ".json"))]
    with ProcessPoolExecutor(a.j) as ex:
        list(ex.map(one, [(p, a.out_dir, a.rounds, a.evals, a.seed, a.time_limit) for p in todo]))

def dive(y, mats, scores, rows, offsets, sizes, time_limit, order=None):
    """LP diving: joint LP of all the stations (exact coverage of the voxels covered by y), then, station by station,
    make it deliverable (unimodal rows, <= 5 levels), fix it and re-solve the LP of the remaining stations"""
    cover = {sc["organ"]: np.where(mats[sc["organ"]] @ y >= sc["min"] - 1e-6)[0] for sc in scores if sc["max"] <= 0}
    ev = lambda v: G.gs_relu(scores, [M @ v for M in mats])
    order = order or list(range(len(sizes)))
    x = np.zeros_like(y); free = list(order); fixed_cols = np.zeros(len(y), bool); log = []
    while free:
        cols = np.concatenate([np.arange(offsets[s], offsets[s] + sizes[s]) for s in free])
        fixed = [M[:, fixed_cols] @ x[fixed_cols] for M in mats]
        t = time.time(); xs, status = F.solve_fmo(scores, [M[:, cols] for M in mats], time_limit, fixed=fixed, cover=cover)
        if status != "Optimal":
            xs, status = F.solve_fmo(scores, [M[:, cols] for M in mats], time_limit, fixed=fixed)
        x[cols] = xs; log.append(dict(free=list(free), status=status, t=time.time() - t, gs_cont=ev(x)[0]))
        s = free.pop(0); o, n = offsets[s], sizes[s]
        z = np.zeros(n)
        for r in rows[s]:
            idx = np.array(r); z[idx] = F.unimodal(np.minimum(x[o + idx], F.MAXI))
        x[o:o + n] = F.quantize(z); fixed_cols[o:o + n] = True
    # admissibility: smallest scaling >= 1 of the last station
    s = order[-1]; o, n = offsets[s], sizes[s]; xl = x[o:o + n].copy(); v = x.copy(); scale = 1.0
    while not ev(v)[1] and scale < 3.0:
        scale *= 1.02; v = x.copy(); v[o:o + n] = F.quantize(np.minimum(scale * xl, F.MAXI))
    log.append(dict(scale=scale, gs_round=ev(v)[0], adm=bool(ev(v)[1])))
    return v, log

def apertures(v):
    """nested apertures of a station intensity vector: (columns beamlets x apertures, weights)"""
    lv = np.unique(v[v > 0]); prev = 0.0; cols, w = [], []
    for l in lv: cols.append((v >= l).astype(float)); w.append(l - prev); prev = l
    return (np.array(cols).T if cols else np.zeros((len(v), 0))), np.array(w)

def dive2(y, mats, scores, rows, offsets, sizes, time_limit, order=None):
    """LP diving keeping the shapes: a rounded station keeps the shapes of its apertures (nested sets of its <= 5
    levels) but its aperture weights stay variables of the next LPs; the last problem (all stations as apertures)
    is solved with integer weights (MILP)"""
    import scipy.sparse as sp
    cover = {sc["organ"]: np.where(mats[sc["organ"]] @ y >= sc["min"] - 1e-6)[0] for sc in scores if sc["max"] <= 0}
    ev = lambda v: G.gs_relu(scores, [M @ v for M in mats])
    order = order or list(range(len(sizes)))
    shapes = {}                                   # station -> beamlets x apertures (0/1)
    log = []
    def build(free):
        """column map: (beamlet columns of the free stations, aperture blocks of the fixed ones) -> plan matrix T"""
        blocks = []
        for s in range(len(sizes)):
            o, n = offsets[s], sizes[s]
            if s in free:
                blocks.append(sp.csr_matrix((np.ones(n), (o + np.arange(n), np.arange(n))), shape=(len(y), n)))
            else:
                S = shapes[s]; r, c = np.nonzero(S)
                blocks.append(sp.csr_matrix((np.ones(len(r)), (o + r, c)), shape=(len(y), S.shape[1])))
        return sp.hstack(blocks).tocsc()
    free = list(order)
    while True:
        T = build(free); MT = [(M @ T).tocsr() for M in mats]
        last = not free
        integer = None
        upper = np.full(T.shape[1], F.MAXI)
        if last: integer = np.ones(T.shape[1], bool)
        t = time.time(); z, status = F.solve_fmo(scores, MT, time_limit, cover=cover, integer=integer, upper=upper)
        x = T @ z
        if last and status != "Optimal" and not np.isfinite(z).all(): break
        log.append(dict(free=list(free), status=status, t=time.time() - t, gs=ev(x)[0], adm=bool(ev(x)[1]), maxint=float(x.max())))
        if last: break
        s = free.pop(0); o, n = offsets[s], sizes[s]
        zz = np.zeros(n)
        for r in rows[s]:
            idx = np.array(r); zz[idx] = F.unimodal(np.minimum(x[o + idx], F.MAXI))
        shapes[s] = apertures(F.quantize(zz))[0]
    return np.rint(x), log
