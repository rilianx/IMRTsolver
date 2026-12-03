#!/usr/bin/env python3
"""Lower bound of the GS+HD objective (gs_oar with the high-dose rectum criterion) of an instance.

  python3 experiments/lower_bound.py <instance.txt> [--relax lp|milp] [--max-intensity 28] [--time-limit 600]

Relaxation of the intensity-based model: continuous fluences 0 <= x_b <= max_intensity (no aperture/level
structure, no integrality), with all the voxels. Objective (admissible plans, GS_RELU):
  0.25 (Dmax_PTV/81.32 - 1) + 0.125 (Dmean_bladder/50 - 1) + 0.125 (Dmean_rectum/50 - 1) + 0.5 (Dhigh15_rectum/75 - 1)
Dmax and Dhigh (mean of the hottest voxels, CVaR) are LP-representable. Admissibility (D95_PTV >= 72.2: at least
m voxels with d >= 72.2) is relaxed:
  lp:   sum_v min(d_v, 72.2) >= m * 72.2           (convex, valid relaxation)
  milp: y_v binary, d_v >= 72.2 y_v, sum y_v >= m  (exact)
The deposition matrices are read from the binary caches (X.dat.bin) written by the solver.
"""
import sys, os, re, struct, time, argparse
import numpy as np
import scipy.sparse as sp
import highspy

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def read_cache(path):
    with open(path, "rb") as f:
        assert f.read(8) == b"IMRTDEP1", path
        f.read(16)
        nv, na = struct.unpack("<ii", f.read(8))
        cols, rows, vals, nb_tot = [], [], [], 0
        for _ in range(na):
            angle, nb = struct.unpack("<ii", f.read(8))
            for b in range(nb):
                nnz, = struct.unpack("<i", f.read(4))
                rec = np.frombuffer(f.read(12 * nnz), dtype=np.dtype([("k", "<i4"), ("d", "<f8")]))
                rows.append(rec["k"]); vals.append(rec["d"]); cols.append(np.full(nnz, nb_tot + b))
            nb_tot += nb
        r = np.concatenate(rows); c = np.concatenate(cols); v = np.concatenate(vals)
        return sp.csr_matrix((v, (r, c)), shape=(nv, nb_tot))

def load(instance):
    """one matrix per organ (0 bladder, 1 rectum, 2 PTV, ...); the files of the same organ (one per group of angles,
    e.g. the per-angle files of bao_data.py) are joined in the order of the instance, as in the solver"""
    import scipy.sparse as sp
    lines = [l.strip() for l in open(os.path.join(ROOT, instance)) if l.strip()]
    organs = {}
    for l in lines[1:]:
        organs.setdefault(re.sub(r"\.dat$", "", re.split(r"[-_]DDM_", l)[-1]), []).append(read_cache(os.path.join(ROOT, l + ".bin")))
    return [m[0] if len(m) == 1 else sp.hstack(m).tocsr() for m in organs.values()]

def solve(instance, relax="lp", max_int=28.0, time_limit=600.0, x_high=15.0, dmin=72.2):
    B, R, P = load(instance)
    nb = P.shape[1]
    nB, nR, nP = B.shape[0], R.shape[0], P.shape[0]
    idx = int((nP - 1) * (1 - 95 / 100.0)); m = nP - idx            # voxels that must reach dmin (as in the solver)
    iR = int((nR - 1) * (1 - x_high / 100.0)); k = nR - iR          # hottest rectum voxels of Dhigh
    h = highspy.Highs(); h.setOptionValue("output_flag", False); h.setOptionValue("time_limit", time_limit)
    inf = highspy.kHighsInf
    # variables: x (nb), zmax, eta, s (nR), t or y (nP)
    nvar = nb + 2 + nR + nP
    c = np.zeros(nvar); lo = np.zeros(nvar); up = np.full(nvar, inf)
    up[:nb] = max_int
    c[:nb] = 0.125 / 50 * np.asarray(B.mean(axis=0)).ravel() + 0.125 / 50 * np.asarray(R.mean(axis=0)).ravel()
    iz, ie, js, jt = nb, nb + 1, nb + 2, nb + 2 + nR
    c[iz] = 0.25 / 81.32
    c[ie] = 0.5 / 75; c[js:js + nR] = 0.5 / 75 / k
    lo[ie] = -inf
    if relax == "lp": up[jt:] = dmin
    else: up[jt:] = 1.0
    const = -0.25 - 0.125 - 0.125 - 0.5
    blocks, rl, ru = [], [], []
    Z = lambda r, cc: sp.csr_matrix((r, cc))
    def unit(n, col):  # n rows with a 1 in column col
        return sp.csr_matrix((np.ones(n), (np.arange(n), np.full(n, col))), shape=(n, nvar))
    # Dmax: P x - zmax <= 0
    blocks.append(sp.hstack([P, Z(nP, nvar - nb)]).tocsr() - unit(nP, iz)); rl += [-inf] * nP; ru += [0.0] * nP
    # CVaR: R x - eta - s <= 0
    S = sp.csr_matrix((-np.ones(nR), (np.arange(nR), js + np.arange(nR))), shape=(nR, nvar))
    blocks.append(sp.hstack([R, Z(nR, nvar - nb)]).tocsr() - unit(nR, ie) + S); rl += [-inf] * nR; ru += [0.0] * nR
    # coverage: P x - t >= 0 (lp)   or   P x - dmin y >= 0 (milp)
    coef = 1.0 if relax == "lp" else dmin
    T = sp.csr_matrix((-coef * np.ones(nP), (np.arange(nP), jt + np.arange(nP))), shape=(nP, nvar))
    blocks.append(sp.hstack([P, Z(nP, nvar - nb)]).tocsr() + T); rl += [0.0] * nP; ru += [inf] * nP
    # sum t >= m dmin   or   sum y >= m
    row = np.zeros(nvar); row[jt:] = 1.0
    blocks.append(sp.csr_matrix(row)); rl.append(m * dmin if relax == "lp" else m); ru.append(inf)
    A = sp.vstack(blocks).tocsc()
    lp = highspy.HighsLp()
    lp.num_col_, lp.num_row_ = nvar, A.shape[0]
    lp.col_cost_, lp.col_lower_, lp.col_upper_ = c, lo, up
    lp.row_lower_, lp.row_upper_ = np.array(rl), np.array(ru)
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_ = A.indptr, A.indices, A.data
    if relax == "milp":
        lp.integrality_ = [highspy.HighsVarType.kContinuous] * (nvar - nP) + [highspy.HighsVarType.kInteger] * nP
    h.passModel(lp)
    t0 = time.time(); h.run(); el = time.time() - t0
    info = h.getInfo(); st = h.modelStatusToString(h.getModelStatus())
    if relax == "milp":
        bound = info.mip_dual_bound + const; primal = info.objective_function_value + const
        return dict(status=st, bound=bound, primal=primal, gap=info.mip_gap, time=el, nnz=A.nnz, rows=A.shape[0])
    return dict(status=st, bound=info.objective_function_value + const, time=el, nnz=A.nnz, rows=A.shape[0])

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("instance"); ap.add_argument("--relax", default="lp", choices=["lp", "milp"])
    ap.add_argument("--max-intensity", type=float, default=28.0); ap.add_argument("--time-limit", type=float, default=600.0)
    a = ap.parse_args()
    print(a.instance, solve(a.instance, a.relax, a.max_intensity, a.time_limit))
