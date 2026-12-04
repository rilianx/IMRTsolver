#!/usr/bin/env python3
"""Where does the rounding of the FMO lose? For each instance: GS and PTV hot-spot criteria of the continuous FMO
(25% voxel sample), after the unimodal regression (continuous), after the quantization to <= 5 levels (scale 1) and
after the scaling to admissibility (the plan given to the ILS); then the level values re-optimized by LP with the
segments of the rounded plan fixed (25 continuous variables, rounded to integers and scaled again).

  [FRAC=0.25] [PTV_FULL=1] python3 experiments/rounding_diag.py <instance.txt> ...
"""
import os, sys, time
import numpy as np, scipy.sparse as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fmo_baseline as FB, lower_bound as LB, gscore as G

SC = os.path.join(FB.ROOT, "eval_functions/hd/gs_oar_ptv_0.5.txt")
_, scores = G.load_scores(SC)

FRAC = float(os.environ.get("FRAC", "0.25"))      # voxel fraction of the LP
PTV_FULL = os.environ.get("PTV_FULL") == "1"       # keep every PTV voxel (sample only the organs at risk)
def samp(mats):
    s = FB.sampled(mats, FRAC)
    return s[:2] + [mats[2]] if PTV_FULL else s

def show(tag, ev):
    print(f"  {tag:26s} gs={ev['gs']:+.4f} adm={int(ev['adm'])} D95={ev['D95_o2']:.2f} Dmax={ev['D0_o2']:.2f} "
          f"D2ptv={ev['Dhigh2_o2']:.2f} Dmrect={ev['Dmean0_o1']:.2f} Dmblad={ev['Dmean0_o0']:.2f} D15rect={ev['Dhigh15_o1']:.2f}")

def scaled(make, ev):
    """smallest scale >= 1 making the plan admissible (as fmo_baseline.one)"""
    lo, hi = 1.0, 1.0; y = make(hi)
    while ev(y)["gs"] >= 0.5 and hi < 3.0: lo, hi = hi, hi * 1.05; y = make(hi)
    if lo < hi:
        for _ in range(8):
            mid = (lo + hi) / 2; ym = make(mid)
            if ev(ym)["gs"] < 0.5: hi, y = mid, ym
            else: lo = mid
    return y, hi

for inst in sys.argv[1:]:
    print(os.path.basename(inst))
    mats = LB.load(inst); ev = lambda y: FB.evaluate(scores, mats, y)
    x, _ = FB.solve_fmo(scores, samp(mats), 600)
    angles, rows = FB.station_rows(inst)
    offsets = np.cumsum([0] + [sum(len(r) for r in rs) for rs in rows])[:-1]
    show("FMO continua", ev(x))
    u = np.zeros_like(x)
    for s, rs in enumerate(rows):
        for r in rs: idx = offsets[s] + np.array(r); u[idx] = FB.unimodal(np.minimum(x[idx], FB.MAXI))
    show("unimodal (continua)", ev(u))
    show("cuantizada (escala 1)", ev(FB.deliverable(x, rows, offsets, 1.0)))
    y, h = scaled(lambda c: FB.deliverable(x, rows, offsets, c), ev)
    show(f"escalada x{h:.3f} (inicio ILS)", ev(y))
    # level LP: one variable per (station, level) with the segments of y fixed
    cols, keys = [], []
    for s, rs in enumerate(rows):
        n = sum(len(r) for r in rs); seg = y[offsets[s]:offsets[s] + n]
        for lv in np.unique(seg[seg > 0]):
            v = np.zeros(len(x)); v[offsets[s] + np.where(seg == lv)[0]] = 1; cols.append(v); keys.append((s, lv))
    L = sp.csr_matrix(np.array(cols).T)
    w, _ = FB.solve_fmo(scores, [sp.csr_matrix(M @ L) for M in samp(mats)], 600)
    show("LP de niveles (continua)", ev(L @ w))
    yl, h2 = scaled(lambda c: L @ np.clip(np.rint(c * w), 0, FB.MAXI), ev)
    show(f"LP de niveles entera x{h2:.3f}", ev(yl))
    # unimodal FMO: the mode of each row fixed at the mode of the unimodal regression of x, monotonicity as LP rows
    order = []
    for s, rs in enumerate(rows):
        for r in rs:
            idx = offsets[s] + np.array(r); m = int(np.argmax(u[idx]))
            order += [(idx[j], idx[j + 1]) for j in range(m)] + [(idx[j + 1], idx[j]) for j in range(m, len(idx) - 1)]
    xu, _ = FB.solve_fmo(scores, samp(mats), 600, order=order)
    show("FMO unimodal (continua)", ev(xu))
    yu, h3 = scaled(lambda c: FB.deliverable(xu, rows, offsets, c), ev)
    show(f"FMO unimodal redondeada x{h3:.3f}", ev(yu))
    np.save(f"/tmp/claude-0/-home-user-IMRTsolver/0fbdd1d4-8f4c-516e-8e51-13585b3667a2/scratchpad/{os.path.basename(inst)[:-4]}_uni{'_ptv' if PTV_FULL else ''}.npy", yu)
    sys.stdout.flush()
