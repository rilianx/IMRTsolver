#!/usr/bin/env python3
"""Convex baseline: fluence map optimization (FMO) of the GS+HD criteria + conversion to a deliverable plan.

  python3 experiments/fmo_baseline.py <instances.txt> <out_dir> [-j N] [--time-limit S]

1. FMO (LP, HiGHS): continuous fluences 0 <= x <= 28, objective = GS+HD of an admissible plan
     0.25 (Dmax_PTV/81.32 - 1) + 0.125 (Dmean_bladder/50 - 1) + 0.125 (Dmean_rectum/50 - 1) + 0.5 (Dhigh15_rectum/75 - 1)
   with the tumor coverage as the classical convex restriction of Romeijn et al. (2006): the mean dose of the 5%
   coldest PTV voxels (lower CVaR) >= 72.2 Gy, which implies D95 >= 72.2 Gy.
2. Deliverable plan with the intensity-based model of the solver: per station, each row (leaf pair) made unimodal
   (L2 unimodal regression, so every intensity level is a contiguous segment of the row) and the intensities
   quantized to at most 5 positive integer levels (1-D k-means). The fluence is scaled by the smallest factor
   >= 1 (bisection) such that the quantized plan is admissible (D95 >= 72.2).
Writes <out_dir>/<instance>.plan (input of the solver: --initial-plan) and <out_dir>/<instance>.json.
"""
import os, sys, json, time, argparse
import numpy as np
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lower_bound as LB
from campaign import coord_file
import highspy

ROOT = LB.ROOT
LEVELS, MAXI, DMIN = 5, 28, 72.2

def gs_hd(B, R, P, x):
    dP = np.sort(P @ x); dR = np.sort(R @ x); dB = B @ x
    d95 = dP[int((len(dP) - 1) * 0.05)]
    dhigh = dR[int((len(dR) - 1) * 0.85):].mean()
    v = 0.25 * (dP[-1] / 81.32 - 1) + 0.125 * (dB.mean() / 50 - 1) + 0.125 * (dR.mean() / 50 - 1) + 0.5 * (dhigh / 75 - 1)
    if d95 < DMIN - 1e-9: v = 1.0 + 0.5 * (DMIN / d95 - 1)
    return dict(gs_hd=v, D95=d95, Dmax=dP[-1], Bmean=dB.mean(), Rmean=dR.mean(), Dhigh=dhigh,
                RV75=100 * np.mean(dR >= 75), RV70=100 * np.mean(dR >= 70))

def solve_fmo(B, R, P, time_limit):
    import scipy.sparse as sp
    nb = P.shape[1]; nB, nR, nP = B.shape[0], R.shape[0], P.shape[0]
    kc = int((nP - 1) * 0.05) + 1                       # coldest voxels (D95 is the largest of them)
    iR = int((nR - 1) * 0.85); kh = nR - iR               # hottest rectum voxels (Dhigh15)
    inf = highspy.kHighsInf
    # variables: x (nb), zmax, eta, s (nR), zeta, u (nP)
    nvar = nb + 3 + nR + nP
    iz, ie, js, izeta, ju = nb, nb + 1, nb + 2, nb + 2 + nR, nb + 3 + nR
    c = np.zeros(nvar); lo = np.zeros(nvar); up = np.full(nvar, inf); up[:nb] = MAXI
    c[:nb] = 0.125 / 50 * np.asarray(B.mean(axis=0)).ravel() + 0.125 / 50 * np.asarray(R.mean(axis=0)).ravel()
    c[iz] = 0.25 / 81.32; c[ie] = 0.5 / 75; c[js:js + nR] = 0.5 / 75 / kh
    lo[ie] = -inf; lo[izeta] = -inf
    def ext(M): return sp.hstack([M, sp.csr_matrix((M.shape[0], nvar - nb))]).tocsr()
    def unit(n, col, v=1.0): return sp.csr_matrix((np.full(n, v), (np.arange(n), np.full(n, col))), shape=(n, nvar))
    def diag(n, j0, v): return sp.csr_matrix((np.full(n, v), (np.arange(n), j0 + np.arange(n))), shape=(n, nvar))
    blocks = [ext(P) - unit(nP, iz),                       # P x - zmax <= 0
              ext(R) - unit(nR, ie) + diag(nR, js, -1.0),  # R x - eta - s <= 0
              ext(P) + diag(nP, ju, 1.0) - unit(nP, izeta)]  # u >= zeta - P x
    rl = [-inf] * (nP + nR) + [0.0] * nP; ru = [0.0] * (nP + nR) + [inf] * nP
    row = np.zeros(nvar); row[izeta] = 1.0; row[ju:] = -1.0 / kc   # zeta - mean of the kc largest (zeta - d)+ >= 72.2
    blocks.append(sp.csr_matrix(row)); rl.append(DMIN); ru.append(inf)
    A = sp.vstack(blocks).tocsc()
    h = highspy.Highs(); h.setOptionValue("output_flag", False); h.setOptionValue("time_limit", time_limit)
    lp = highspy.HighsLp(); lp.num_col_, lp.num_row_ = nvar, A.shape[0]
    lp.col_cost_, lp.col_lower_, lp.col_upper_ = c, lo, up
    lp.row_lower_, lp.row_upper_ = np.array(rl), np.array(ru)
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_ = A.indptr, A.indices, A.data
    h.passModel(lp); h.run()
    return np.array(h.getSolution().col_value[:nb]), h.modelStatusToString(h.getModelStatus())

def station_rows(instance):
    """for each angle of the instance: list of rows, each a list of beamlet indices ordered along the leaf direction"""
    angles = [int(a) for a in open(os.path.join(ROOT, instance)).readline().split()]
    files = dict(l.strip().split(";") for l in open(os.path.join(ROOT, coord_file(instance))) if l.strip())
    coords = {}
    for a, f in files.items():
        coords[int(a)] = [tuple(map(float, l.split("\t")[1:3])) for l in open(os.path.join(ROOT, f)) if l.strip()]
    out = []
    for a in angles:
        rows = {}
        for b, (x, y) in enumerate(coords[a]): rows.setdefault(x, []).append((y, b))
        out.append([[b for _, b in sorted(r)] for _, r in sorted(rows.items())])
    return angles, out

def unimodal(v):
    """L2 unimodal regression (best mode by exhaustive search; isotonic up to the mode, antitonic after)"""
    def iso(z):  # pool adjacent violators, non-decreasing
        blocks = []
        for val in z:
            blocks.append([val, 1])
            while len(blocks) > 1 and blocks[-2][0] > blocks[-1][0]:
                a, b = blocks.pop(), blocks.pop()
                blocks.append([(a[0] * a[1] + b[0] * b[1]) / (a[1] + b[1]), a[1] + b[1]])
        return np.concatenate([np.full(n, m) for m, n in blocks]) if blocks else np.array([])
    best, bf = None, np.inf
    for m in range(len(v)):
        f = np.concatenate([iso(v[:m + 1]), iso(v[m + 1:][::-1])[::-1]]) if m + 1 < len(v) else iso(v)
        # the right part must not exceed the mode
        if m + 1 < len(v): f[m + 1:] = np.minimum(f[m + 1:], f[m])
        e = np.sum((f - v) ** 2)
        if e < bf: best, bf = f, e
    return best

def quantize(vals, k=LEVELS):
    """map values to <= k positive integer levels (1-D k-means on the positive values, monotone assignment)"""
    pos = vals[vals >= 0.5]
    if len(pos) == 0: return np.zeros_like(vals)
    cent = np.quantile(pos, np.linspace(0, 1, k + 2)[1:-1])
    for _ in range(50):
        lab = np.argmin(np.abs(pos[:, None] - cent[None, :]), axis=1)
        cent = np.array([pos[lab == j].mean() if np.any(lab == j) else cent[j] for j in range(len(cent))])
    levels = np.unique(np.clip(np.rint(cent), 1, MAXI))
    out = np.zeros_like(vals)
    m = vals >= 0.5
    out[m] = levels[np.argmin(np.abs(vals[m][:, None] - levels[None, :]), axis=1)]
    return out

def deliverable(x, rows_per_station, offsets, scale):
    y = np.zeros_like(x)
    for st, rows in enumerate(rows_per_station):
        o = offsets[st]
        z = np.zeros(sum(len(r) for r in rows))
        for r in rows:
            idx = np.array(r)
            z[idx] = unimodal(np.minimum(scale * x[o + idx], MAXI))
        y[o:o + len(z)] = quantize(z)
    return y

def one(args):
    inst, out_dir, time_limit = args
    name = os.path.basename(inst)[:-4]
    B, R, P = LB.load(inst)
    t0 = time.time(); x, status = solve_fmo(B, R, P, time_limit); t_fmo = time.time() - t0
    angles, rows = station_rows(inst)
    offsets = np.cumsum([0] + [sum(len(r) for r in rs) for rs in rows])[:-1]
    assert offsets[-1] + sum(len(r) for r in rows[-1]) == P.shape[1]
    t1 = time.time()
    lo, hi = 1.0, 1.0
    y = deliverable(x, rows, offsets, hi)
    while gs_hd(B, R, P, y)["gs_hd"] >= 0.5 and hi < 3.0:
        lo, hi = hi, hi * 1.05; y = deliverable(x, rows, offsets, hi)
    if lo < hi:
        for _ in range(8):
            mid = (lo + hi) / 2; ym = deliverable(x, rows, offsets, mid)
            if gs_hd(B, R, P, ym)["gs_hd"] < 0.5: hi, y = mid, ym
            else: lo = mid
    t_round = time.time() - t1
    with open(os.path.join(out_dir, name + ".plan"), "w") as f:
        for st in range(len(rows)):
            n = sum(len(r) for r in rows[st]); o = offsets[st]
            f.write(" ".join(str(int(v)) for v in y[o:o + n]) + "\n")
    res = dict(instance=name, status=status, t_fmo=t_fmo, t_round=t_round, scale=hi,
               fmo=gs_hd(B, R, P, x), rounded=gs_hd(B, R, P, y),
               levels=[int(len(np.unique(y[o:o + sum(len(r) for r in rows[s])][y[o:o + sum(len(r) for r in rows[s])] > 0])))
                       for s, o in enumerate(offsets)])
    json.dump(res, open(os.path.join(out_dir, name + ".json"), "w"), indent=1, default=float)
    print(name, status, f"fmo {res['fmo']['gs_hd']:.4f} rounded {res['rounded']['gs_hd']:.4f} scale {hi:.3f} "
          f"t {t_fmo:.0f}+{t_round:.0f}s", flush=True)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("instances"); ap.add_argument("out_dir"); ap.add_argument("-j", type=int, default=1)
    ap.add_argument("--time-limit", type=float, default=1800)
    a = ap.parse_args(); os.makedirs(a.out_dir, exist_ok=True)
    insts = [l.strip() for l in open(a.instances) if l.strip()]
    insts = [i for i in insts if not os.path.exists(os.path.join(a.out_dir, os.path.basename(i)[:-4] + ".json"))]
    with ProcessPoolExecutor(a.j) as ex: list(ex.map(one, [(i, a.out_dir, a.time_limit) for i in insts]))
