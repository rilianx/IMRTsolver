#!/usr/bin/env python3
"""Strong two-stage comparator in the style of matRad (Wieser et al. 2017): quadratic-penalty fluence map optimization
+ intensity-level stratification and leaf sequencing (Xia & Verhey 1998) + normalization to the coverage.

  python3 experiments/matrad_baseline.py <instances.txt> <out_dir> [-j N] [--levels 5] [--fm] [--scores gs_oar_file]
         [--wb 1] [--wr 1] [--tb 50] [--tr 50] [--dref 76] [--whot 1] [--dhot 81.32] [--maxiter 500]
  python3 experiments/matrad_baseline.py --one <instance> [same options]   (prints the GS: irace target runner)

1. FMO: min  mean_PTV (d - dref)^2 + whot mean_PTV max(d - dhot, 0)^2 + wb mean_bladder max(d - tb, 0)^2
             + wr mean_rectum max(d - tr, 0)^2,  x >= 0   (matRad's squared deviation / squared overdosing objectives,
   normalized by the number of voxels), L-BFGS-B on all voxels, 0 <= x <= 28 (the maximum intensity of the model).
   Defaults: matRad's prostate weights (PTV 1000, OARs 300 -> wb = wr = 0.3). Optional matRad objectives aligned
   with the GS: + wbm mean_bladder d + wrm mean_rectum d (mean dose) + wdvh max-DVH of the rectum (V(ddvh) <= vdvh %:
   squared overdose above ddvh of the voxels colder than D_vdvh); upper bound --xmax (28 by default, 0 = none).
2. Sequencing: per beam, the fluence is stratified into `levels` equal steps of its maximum (Xia & Verhey; matRad's
   default photon sequencing); each level is a binary layer delivered with one segment per run of open beamlets
   needed in the worst row: segments = sum over layers of the maximum number of runs of a row.
2b. (--swo 1) Segment weight optimization, a simplified direct aperture optimization (matRad's DAO also moves the
   leaves): the sequenced segments are fixed and their weights re-optimized (w >= 0) with the objective of step 1.
3. Normalization: the sequenced plan is scaled by the smallest factor (bisection) that makes it admissible for the GS
   (D95 >= 72.2 Gy), as a planner normalizes a plan to the prescription.
Output: <out_dir>/<instance>.json (gs of the score file, admissibility, criteria, segments, MU = sum of the segment
weights, in the intensity units of the instance, times) and optionally <instance>-s1.fm (doses, as --output-fm).
"""
import os, sys, json, time, argparse
import numpy as np
import scipy.sparse as sp
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lower_bound as LB
import gscore as G
from fmo_baseline import station_rows, MAXI

def objective(mats, x, a):
    B, R, P = mats[0], mats[1], mats[2]
    nb, nr, npv = B.shape[0], R.shape[0], P.shape[0]
    dp, db, dr = P @ x, B @ x, R @ x
    e = dp - a.dref; h = np.maximum(dp - a.dhot, 0); ob = np.maximum(db - a.tb, 0); orr = np.maximum(dr - a.tr, 0)
    val = (e @ e + a.whot * (h @ h)) / npv + a.wb * (ob @ ob) / nb + a.wr * (orr @ orr) / nr
    g = 2 * (P.T @ (e + a.whot * h)) / npv + 2 * a.wb * (B.T @ ob) / nb + 2 * a.wr * (R.T @ orr) / nr
    wbm, wrm, wdvh = getattr(a, "wbm", 0.0), getattr(a, "wrm", 0.0), getattr(a, "wdvh", 0.0)
    if wbm or wrm:  # matRad's mean dose objectives (linear)
        val += wbm * db.mean() + wrm * dr.mean()
        g = g + wbm * np.asarray(B.sum(axis=0)).ravel() / nb + wrm * np.asarray(R.sum(axis=0)).ravel() / nr
    if wdvh:  # matRad's max DVH objective on the rectum: V(ddvh) <= vdvh %; squared overdose of the voxels between
        dv = np.quantile(dr, 1 - a.vdvh / 100)   # ddvh and the dose D_v of the vdvh % hottest
        o = np.where((dr > a.ddvh) & (dr < dv), dr - a.ddvh, 0.0)
        val += wdvh * (o @ o) / nr; g = g + 2 * wdvh * (R.T @ o) / nr
    return val, g

def fmo(mats, a):
    P = mats[2]; f = lambda x: objective(mats, x, a)
    n = P.shape[1]
    x0 = np.full(n, a.dref / max(1e-9, float((P @ np.ones(n)).mean())))
    r = minimize(f, x0, jac=True, method="L-BFGS-B", bounds=[(0, getattr(a, "xmax", MAXI) or None)] * n, options={"maxiter": a.maxiter})
    return r.x

def sequence(x, rows, offsets, levels):
    y = np.zeros_like(x); segs = 0; mu = 0.0
    for st, rws in enumerate(rows):
        idx = np.concatenate([np.array(r) for r in rws]) + offsets[st]
        m = x[idx].max()
        if m <= 0: continue
        step = m / levels
        q = np.rint(x[idx] / step) * step
        y[idx] = q; mu += q.max()
        local = {b: k for k, b in enumerate(idx - offsets[st])}
        for k in range(1, levels + 1):
            worst = 0
            for r in rws:
                o = (np.array([q[local[b]] for b in r]) >= k * step - 1e-9).astype(int)
                worst = max(worst, int(np.sum(np.diff(np.concatenate([[0], o])) == 1)))
            segs += worst
    return y, segs, mu

def segments_of(y, rows, offsets, levels):
    """aperture decomposition of the stratified fluence y: for each beam and level k, the binary layer y >= k*step is
    split into max_row(#runs) segments, segment j opening the j-th run of open beamlets of every row (one leaf pair per
    row). Returns the segment-beamlet incidence matrix S (beamlets x segments) and the weight of each segment (step)."""
    cols, w = [], []
    for st, rws in enumerate(rows):
        idx = np.concatenate([np.array(r) for r in rws]) + offsets[st]
        m = y[idx].max()
        if m <= 0: continue
        step = m / levels
        for k in range(1, levels + 1):
            runs = []
            for r in rws:
                rr, cur = [], []
                for b in r:
                    if y[b + offsets[st]] >= k * step - 1e-9 * m: cur.append(b + offsets[st])
                    elif cur: rr.append(cur); cur = []
                if cur: rr.append(cur)
                runs.append(rr)
            for j in range(max((len(rr) for rr in runs), default=0)):
                cols.append([b for rr in runs if j < len(rr) for b in rr[j]]); w.append(step)
    S = sp.csc_matrix((np.ones(sum(len(c) for c in cols)), (np.concatenate(cols).astype(int),
                       np.repeat(np.arange(len(cols)), [len(c) for c in cols]))), shape=(len(y), len(cols)))
    return S, np.array(w)

def segment_weights(mats, S, w0, a):
    """segment weight optimization (the aperture shapes fixed): the FMO objective as a function of the weights w >= 0"""
    ms = [sp.csr_matrix(M @ S) for M in mats]
    r = minimize(lambda w: objective(ms, w, a), w0, jac=True, method="L-BFGS-B", bounds=[(0, None)] * len(w0),
                 options={"maxiter": a.maxiter})
    return r.x

def run(inst, a, out_dir=None, fm=False):
    mats = LB.load(inst); _, scores = G.load_scores(a.scores)
    ev = lambda y: G.gs_relu(scores, [M @ y for M in mats])
    _, rows = station_rows(inst)
    offsets = np.cumsum([0] + [sum(len(r) for r in rs) for rs in rows])[:-1]
    t0 = time.process_time()
    x = fmo(mats, a); t1 = time.process_time()
    y, segs, _ = sequence(x, rows, offsets, a.levels)
    S, w = segments_of(y, rows, offsets, a.levels)  # apertures of the sequenced plan
    assert np.allclose(S @ w, y) and len(w) == segs
    if a.swo:  # segment weight optimization (simplified direct aperture optimization: shapes fixed)
        w = segment_weights(mats, S, w, a); w[w < 1e-6 * max(w.max(), 1e-12)] = 0
        y = S @ w; segs = int((w > 0).sum())
    mu = float(w.sum())  # MU: sum of the segment weights (intensity units; several segments per level count apart)
    lo, hi = 1.0, 1.0
    while ev(hi * y)[0] >= 0.5 and hi < 3.0: lo, hi = hi, hi * 1.05
    if lo < hi:
        for _ in range(12):
            mid = (lo + hi) / 2
            if ev(mid * y)[0] < 0.5: hi = mid
            else: lo = mid
    y = hi * y; mu *= hi
    gs, adm, vals = ev(y); t2 = time.process_time()
    res = dict(instance=os.path.basename(inst)[:-4], swo=bool(a.swo), gs=gs, adm=bool(adm), scale=hi, segments=segs, mu=mu,
               cpu_fmo=t1 - t0, cpu_total=t2 - t0, gs_continuous=ev(x)[0],
               criteria={f"{s['type']}{s['x']:g}_o{s['organ']}": v for s, v in zip(scores, vals)},
               params={k: getattr(a, k) for k in ("levels", "wb", "wr", "tb", "tr", "dref", "whot", "dhot", "maxiter", "swo", "wbm", "wrm", "wdvh", "ddvh", "vdvh", "xmax")})
    if out_dir:
        json.dump(res, open(os.path.join(out_dir, res["instance"] + ".json"), "w"), indent=1)
        if fm:
            with open(os.path.join(out_dir, res["instance"] + "-s1.fm"), "w") as f:
                for M in mats: f.write(",".join(f"{v:.4f}" for v in M @ y) + "\n")
    return res

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("instances", nargs="?"); ap.add_argument("out_dir", nargs="?"); ap.add_argument("--one")
    ap.add_argument("-j", type=int, default=4); ap.add_argument("--fm", action="store_true")
    ap.add_argument("--scores", default=os.path.join(LB.ROOT, "eval_functions/hd/gs_oar_ptv_0.5.txt"))
    ap.add_argument("--levels", type=int, default=5)
    for k, v in dict(wb=0.3, wr=0.3, tb=50.0, tr=50.0, dref=76.0, whot=1.0, dhot=81.32).items():
        ap.add_argument("--" + k, type=float, default=v)
    ap.add_argument("--maxiter", type=int, default=500)
    ap.add_argument("--swo", type=int, default=0, help="1: segment weight optimization after sequencing")
    ap.add_argument("--wbm", type=float, default=0.0, help="weight of the bladder mean dose (matRad mean dose objective)")
    ap.add_argument("--wrm", type=float, default=0.0, help="weight of the rectum mean dose")
    ap.add_argument("--wdvh", type=float, default=0.0, help="weight of the rectum max DVH objective V(ddvh) <= vdvh %%")
    ap.add_argument("--ddvh", type=float, default=75.0); ap.add_argument("--vdvh", type=float, default=15.0)
    ap.add_argument("--xmax", type=float, default=MAXI, help="fluence upper bound of the FMO (0: none)")
    a = ap.parse_args()
    if a.one:
        r = run(a.one, a); print(r["gs"]); sys.exit()
    os.makedirs(a.out_dir, exist_ok=True)
    insts = [l.strip() for l in open(a.instances) if l.strip()]
    from concurrent.futures import ProcessPoolExecutor
    def job(i):
        if os.path.exists(os.path.join(a.out_dir, os.path.basename(i)[:-4] + ".json")): return
        r = run(i, a, a.out_dir, a.fm)
        print(f"{r['instance']} gs {r['gs']:.4f} adm {r['adm']} scale {r['scale']:.3f} segs {r['segments']} mu {r['mu']:.1f} cpu {r['cpu_total']:.1f}s", flush=True)
    with ProcessPoolExecutor(a.j) as ex: list(ex.map(job, insts))
