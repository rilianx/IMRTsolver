#!/usr/bin/env python3
"""Convex baseline: fluence map optimization (FMO) of the GS+HD criteria + conversion to a deliverable plan.

  python3 experiments/fmo_baseline.py <instances.txt> <out_dir> [-j N] [--time-limit S] [--scores gs_oar_file] [--sample F [--sample-seed S] [--sample-min N] [--ptv-full]] [--unimodal [--augment F]] [--tv LAMBDA] [--level-lp]

1. FMO (LP, HiGHS): continuous fluences 0 <= x <= 28, objective = the GS (score file, default GS+HD) of an
   admissible plan, with the tumor coverage as the classical convex restriction of Romeijn et al. (2006): the mean dose of the 5%
   coldest PTV voxels (lower CVaR) >= 72.2 Gy, which implies D95 >= 72.2 Gy.
2. Deliverable plan with the intensity-based model of the solver: per station, each row (leaf pair) made unimodal
   (L2 unimodal regression, so every intensity level is a contiguous segment of the row) and the intensities
   quantized to at most 5 positive integer levels (1-D k-means). The fluence is scaled by the smallest factor
   >= 1 (bisection) such that the quantized plan is admissible (D95 >= 72.2).
Env FMO_QUAD=wb,wr,tb,tr,dref,whot,dhot: step 1 is the matRad-style quadratic FMO of matrad_baseline.py (all voxels).
Writes <out_dir>/<instance>.plan (input of the solver: --initial-plan) and <out_dir>/<instance>.json.
"""
import os, sys, json, time, argparse
import numpy as np
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lower_bound as LB
import gscore as G
from campaign import coord_file
import highspy, re
import scipy.sparse as sp

ROOT = LB.ROOT
LEVELS, MAXI, DMIN = int(os.environ.get("FMO_LEVELS", 5)), 28, 72.2  # FMO_LEVELS: complexity curve

def evaluate(scores, mats, x):
    doses = [M @ x for M in mats]
    v, adm, vals = G.gs_relu(scores, doses)
    return dict(gs=v, adm=bool(adm), **{f"{sc['type']}{sc['x']:g}_o{sc['organ']}": val for sc, val in zip(scores, vals)},
                RV75=100 * float(np.mean(doses[1] >= 75)), PV107=100 * float(np.mean(doses[2] >= 81.32)))

def solve_fmo(scores, mats, time_limit, order=None, tv=None):
    """tv: optional (pairs, lam): adds lam * sum |x_i - x_j| over the pairs (e.g. neighbor beamlets of a row; total
    variation penalty for deliverable, smooth fluences).
    order: optional pairs (i, j) of beamlets with x_i <= x_j (e.g. unimodal rows with a fixed mode).
    LP: sum over organ criteria of w (v/max - 1) for an admissible plan; tumor criteria as convex restrictions.
    Dmean: linear; D 00: max (epigraph); Dhigh x and D x (organ, x > 0, conservatively as Dhigh x): upper CVaR;
    tumor D x >= min (conservatively) and Dlow x >= min: lower CVaR of the (100-x)% coldest voxels."""
    import scipy.sparse as sp
    nb = mats[0].shape[1]; inf = highspy.kHighsInf
    cols_c, cols_lo = [], []          # extra variables: cost and lower bound
    blocks, rl, ru = [], [], []
    obj_x = np.zeros(nb); const = 0.0
    extra = []                        # (n_extra) bookkeeping
    def newvars(n, cost=0.0, lo=0.0):
        j = nb + len(cols_c); cols_c.extend([cost] * n); cols_lo.extend([lo] * n); return j
    pending = []                      # rows as (A_x (sparse n x nb), {col: coef array or scalar}, lo, up)
    for sc in scores:
        M = mats[sc["organ"]]; n = M.shape[0]
        if sc["max"] > 0:
            a = sc["w"] / sc["max"]; const -= sc["w"]
            if sc["type"] == "Dmean":
                obj_x += a * np.asarray(M.mean(axis=0)).ravel()
            elif sc["type"] == "D" and sc["x"] == 0:
                z = newvars(1, a); pending.append((M, [(z, -1.0, None)], -inf, 0.0))
            elif sc["type"] in ("Dhigh", "D"):
                k = n - int((n - 1) * (1 - sc["x"] / 100.0))
                eta = newvars(1, a, -inf); sv = newvars(n, a / k)
                pending.append((M, [(eta, -1.0, None), (sv, -1.0, n)], -inf, 0.0))   # M x - eta - s <= 0
            else: raise ValueError(sc)
        else:
            if sc["type"] not in ("D", "Dlow"): raise ValueError(sc)
            k = int((n - 1) * (1 - sc["x"] / 100.0)) + 1
            zeta = newvars(1, 0.0, -inf); u = newvars(n)
            pending.append((M, [(u, 1.0, n), (zeta, -1.0, None)], 0.0, inf))         # u >= zeta - M x
            pending.append((None, [(zeta, 1.0, None), (u, -1.0 / k, n)], sc["min"], inf))  # zeta - mean(u) >= min
    if tv:
        tv_pairs, lam = np.array(tv[0]), tv[1]; jt = newvars(len(tv_pairs), lam)
    nvar = nb + len(cols_c)
    for M, terms, lo_, up_ in pending:
        nrow = M.shape[0] if M is not None else 1
        A = sp.hstack([M, sp.csr_matrix((nrow, nvar - nb))]).tocsr() if M is not None else sp.csr_matrix((1, nvar))
        for j, coef, cnt in terms:
            if cnt is None: A = A + sp.csr_matrix((np.full(nrow, coef), (np.arange(nrow), np.full(nrow, j))), shape=(nrow, nvar))
            elif nrow == cnt: A = A + sp.csr_matrix((np.full(cnt, coef), (np.arange(cnt), j + np.arange(cnt))), shape=(nrow, nvar))
            else: A = A + sp.csr_matrix((np.full(cnt, coef), (np.zeros(cnt, int), j + np.arange(cnt))), shape=(1, nvar))
        blocks.append(A); rl += [lo_] * nrow; ru += [up_] * nrow
    if tv:
        m = len(tv_pairs); r = np.arange(m)
        for sg in (1.0, -1.0):   # sg (x_i - x_j) - t <= 0
            blocks.append(sp.csr_matrix((np.concatenate([np.full(m, sg), np.full(m, -sg), -np.ones(m)]),
                                         (np.concatenate([r, r, r]), np.concatenate([tv_pairs[:, 0], tv_pairs[:, 1], jt + r]))),
                                        shape=(m, nvar)))
            rl += [-inf] * m; ru += [0.0] * m
    if order:
        o = np.array(order); m = len(o)
        blocks.append(sp.csr_matrix((np.concatenate([np.ones(m), -np.ones(m)]),
                                     (np.concatenate([np.arange(m)] * 2), np.concatenate([o[:, 0], o[:, 1]]))), shape=(m, nvar)))
        rl += [-inf] * m; ru += [0.0] * m
    A = sp.vstack(blocks).tocsc()
    c = np.concatenate([obj_x, cols_c]); lo = np.concatenate([np.zeros(nb), cols_lo]); up = np.concatenate([np.full(nb, MAXI), np.full(nvar - nb, inf)])
    h = highspy.Highs(); h.setOptionValue("output_flag", False); h.setOptionValue("time_limit", time_limit)
    h.setOptionValue("threads", 1)    # single thread: the CPU time is comparable with the (single-thread) ILS
    for kv in filter(None, os.environ.get("HIGHS_OPTS", "").split(",")):  # e.g. HIGHS_OPTS=solver=ipm,run_crossover=off
        k, v = kv.split("="); h.setOptionValue(k, int(v) if v.lstrip("-").isdigit() else float(v) if re.match(r"^-?[0-9.]+(e-?[0-9]+)?$", v) else v)
    lp = highspy.HighsLp(); lp.num_col_, lp.num_row_ = nvar, A.shape[0]
    lp.col_cost_, lp.col_lower_, lp.col_upper_ = c, lo, up
    lp.row_lower_, lp.row_upper_ = np.array(rl), np.array(ru)
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_ = A.indptr, A.indices, A.data
    h.passModel(lp)
    if os.environ.get("FMO_DUMP"): h.writeModel(os.environ["FMO_DUMP"])  # write the LP (MPS) to benchmark LP solvers
    h.run()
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

def scale_search(make, ev):
    """smallest scale c >= 1 (bisection) such that the plan make(c) is admissible (GS < 0.5): (plan, c)"""
    lo, hi = 1.0, 1.0
    y = make(hi)
    while ev(y)["gs"] >= 0.5 and hi < 3.0:
        lo, hi = hi, hi * 1.05; y = make(hi)
    if lo < hi:
        for _ in range(8):
            mid = (lo + hi) / 2; ym = make(mid)
            if ev(ym)["gs"] < 0.5: hi, y = mid, ym
            else: lo = mid
    return y, hi

def sample_rows(mats, frac, seed=0):
    """indices of a random subset (fraction frac, fixed seed) of the voxels (rows) of each structure"""
    if frac >= 1: return [np.arange(M.shape[0]) for M in mats]
    rng = np.random.default_rng(seed)
    return [np.sort(rng.choice(M.shape[0], max(1, round(frac * M.shape[0])), replace=False)) for M in mats]

def sampled(mats, frac, seed=0):
    """random subset of the voxels of each structure: the LP is solved on it, the rounding and every evaluation use
    all the voxels"""
    if frac >= 1: return mats
    return [M[r] for M, r in zip(mats, sample_rows(mats, frac, seed))]

def one(args):
    inst, out_dir, time_limit, score_file, sample, sample_seed, ptv_full, unimodal_fmo, augment, tv_lam, level_lp, sample_min = args
    name = os.path.basename(inst)[:-4]
    if os.environ.get("FMO_SKIP") and os.path.exists(os.path.join(out_dir, name + ".json")): return  # resume
    mats = LB.load(inst); P = mats[2]
    _, scores = G.load_scores(score_file)
    ev = lambda y: evaluate(scores, mats, y)
    angles, rows = station_rows(inst)
    offsets = np.cumsum([0] + [sum(len(r) for r in rs) for rs in rows])[:-1]
    t0 = time.time(); c0 = time.process_time()
    if sample_min: sample = max(sample, sample_min / sum(M.shape[0] for M in mats))  # at least sample_min voxels in the LP
    lp_mats = sampled(mats, sample, sample_seed)
    if ptv_full: lp_mats = lp_mats[:2] + [mats[2]]
    tv = None
    if tv_lam > 0:   # neighbor beamlets of every row
        tv = ([(offsets[s_] + r[j], offsets[s_] + r[j + 1]) for s_, rs in enumerate(rows) for r in rs for j in range(len(r) - 1)], tv_lam)
    if os.environ.get("FMO_QUAD"):  # matRad-style quadratic FMO instead of the LP (start of the ILS; matrad_baseline.py)
        import argparse as _ap, matrad_baseline as MB
        q = dict(zip(("wb", "wr", "tb", "tr", "dref", "whot", "dhot"), map(float, os.environ["FMO_QUAD"].split(","))))
        x, status = MB.fmo(mats, _ap.Namespace(maxiter=500, **q)), "quadratic"
    else:
        x, status = solve_fmo(scores, lp_mats, time_limit, tv=tv)
    if unimodal_fmo:  # second LP: each row monotone up to the mode of the unimodal regression of x, then down
        order = []
        for s_, rs in enumerate(rows):
            for r in rs:
                idx = offsets[s_] + np.array(r); m = int(np.argmax(unimodal(np.minimum(x[idx], MAXI))))
                order += [(idx[j], idx[j + 1]) for j in range(m)] + [(idx[j + 1], idx[j]) for j in range(m, len(idx) - 1)]
        if augment > 0:  # add the hottest and coldest PTV voxels of the first solution (all voxels) to the sample
            d = mats[2] @ x; k = int(augment * len(d)); hot = np.argsort(d)
            keep = np.unique(np.concatenate([hot[:k], hot[-k:], sample_rows(mats, sample, sample_seed)[2]]))
            lp_mats = lp_mats[:2] + [mats[2][keep]]
        x, status = solve_fmo(scores, lp_mats, time_limit, order=order, tv=tv)
    t_fmo = time.time() - t0; cpu_fmo = time.process_time() - c0
    assert offsets[-1] + sum(len(r) for r in rows[-1]) == P.shape[1]
    t1 = time.time(); c1 = time.process_time()
    y, hi = scale_search(lambda c: deliverable(x, rows, offsets, c), ev)
    level_gs = None
    if level_lp:  # re-optimize the level values by LP (segments of y fixed), then integer rounding and scaling again
        cols, order = [], []
        for s_, rs in enumerate(rows):
            n = sum(len(r) for r in rs); seg = y[offsets[s_]:offsets[s_] + n]
            for k, lv in enumerate(np.unique(seg[seg > 0])):
                if k: order.append((len(cols) - 1, len(cols)))  # keep the order of the levels: rows stay unimodal
                cols.append(sp.csr_matrix((np.ones(np.sum(seg == lv)), (offsets[s_] + np.where(seg == lv)[0],
                                           np.zeros(np.sum(seg == lv), dtype=int))), shape=(len(x), 1)))
        L = sp.hstack(cols).tocsr()
        w, _ = solve_fmo(scores, [sp.csr_matrix(M @ L) for M in lp_mats], time_limit, order=order)
        yl, hl = scale_search(lambda c: np.asarray(L @ np.clip(np.rint(c * w), 0, MAXI)).ravel(), ev)
        level_gs = ev(yl)["gs"]
        if level_gs < ev(y)["gs"]: y, hi = yl, hl
    t_round = time.time() - t1; cpu_round = time.process_time() - c1
    with open(os.path.join(out_dir, name + ".plan"), "w") as f:
        for st in range(len(rows)):
            n = sum(len(r) for r in rows[st]); o = offsets[st]
            f.write(" ".join(str(int(v)) for v in y[o:o + n]) + "\n")
    res = dict(instance=name, status=status, t_fmo=t_fmo, t_round=t_round, cpu_fmo=cpu_fmo, cpu_round=cpu_round, scale=hi,
               fmo=ev(x), rounded=ev(y), level_lp_gs=level_gs, sample=sample,
               levels=[int(len(np.unique(y[o:o + sum(len(r) for r in rows[s])][y[o:o + sum(len(r) for r in rows[s])] > 0])))
                       for s, o in enumerate(offsets)])
    json.dump(res, open(os.path.join(out_dir, name + ".json"), "w"), indent=1, default=float)
    print(name, status, f"fmo {res['fmo']['gs']:.4f} rounded {res['rounded']['gs']:.4f} scale {hi:.3f} "
          f"t {t_fmo:.0f}+{t_round:.0f}s", flush=True)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("instances"); ap.add_argument("out_dir"); ap.add_argument("-j", type=int, default=1)
    ap.add_argument("--time-limit", type=float, default=1800)
    ap.add_argument("--scores", default=os.path.join(ROOT, "eval_functions/hd/gs_oar_rDhighA15_0.5.txt"),
                    help="score file of the objective (gs_oar)")
    ap.add_argument("--sample", type=float, default=1.0, help="fraction of the voxels of each structure in the LP")
    ap.add_argument("--sample-seed", type=int, default=0, help="seed of the voxel sample")
    ap.add_argument("--ptv-full", action="store_true", help="sample only the organs at risk (every PTV voxel in the LP)")
    ap.add_argument("--sample-min", type=int, default=0, help="the voxel fraction is raised so that the LP has at least this many voxels")
    ap.add_argument("--level-lp", action="store_true", help="re-optimize the level values of the rounded plan by LP")
    ap.add_argument("--tv", type=float, default=0.0, help="weight of the total variation penalty along the rows")
    ap.add_argument("--augment", type=float, default=0.0,
                    help="with --unimodal: the second LP also uses this fraction of the hottest and of the coldest PTV voxels")
    ap.add_argument("--unimodal", action="store_true",
                    help="re-solve the LP with every row unimodal (modes of the unimodal regression of the first solution)")
    a = ap.parse_args(); os.makedirs(a.out_dir, exist_ok=True)
    insts = [l.strip() for l in open(a.instances) if l.strip()]
    insts = [i for i in insts if not os.path.exists(os.path.join(a.out_dir, os.path.basename(i)[:-4] + ".json"))]
    with ProcessPoolExecutor(a.j) as ex: list(ex.map(one, [(i, a.out_dir, a.time_limit, a.scores, a.sample, a.sample_seed, a.ptv_full, a.unimodal, a.augment, a.tv, a.level_lp, a.sample_min) for i in insts]))
