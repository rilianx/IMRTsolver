#!/usr/bin/env python3
"""Evaluates the real matRad plans of the CORT case (matrad_cort.m output) with the CORT GS and indicators.
  python3 experiments/cort/matrad/eval_matrad_cort.py <run.mat> [<run2.mat> ...]
The matRad dose cubes (CT grid, [y x z], Fortran order) are sampled at the voxels of our instance (C-order indices of
the pyRadPlan cube (z, y, x)); each plan is then normalized, as our comparators, by the smallest factor that makes it
admissible for the GS (D95 >= 64.6 Gy), and alternatively to PTV D50 = 68 Gy."""
import os, sys, json
import numpy as np, scipy.io as sio
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE)); sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import cort_indicators as ci
from gscore import gs_relu
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
FRACTIONS = 30  # matRad physicalDose is per fraction (pln.numOfFractions = 30)
NAMES = ["BLADDER", "RECTUM", "PTV", "FEMORAL", "BODY"]
VOX = [np.loadtxt(os.path.join(ROOT, f"data/CORT/CORT_0-72-144-216-288-voxelIndex_{n}.txt"), dtype=int)[:, 1] for n in NAMES]

def sample(cube):
    Y, X, Z = cube.shape
    out = []
    for v in VOX:
        z, y, x = np.unravel_index(v, (Z, Y, X)); out.append(cube[y, x, z].astype(float))
    return out

def admissible_scale(r):
    """smallest factor near 1 that makes the plan admissible (admissibility is not monotone in the factor: the PTV
    D95 needs a large one, the femoral-head D5 a small one), searched in steps of 1 % then bisected"""
    adm = lambda k: gs_relu(ci.SC, [d * k for d in r])[1]
    if adm(1.0):
        lo, hi = 1.0, 1.0
        while adm(lo) and lo > 0.5: hi, lo = lo, lo / 1.01
    else:
        lo, hi = 1.0, 1.0
        while not adm(hi) and hi < 2.0: lo, hi = hi, hi * 1.01
        if not adm(hi): return float("nan")
    for _ in range(30):
        m = (lo + hi) / 2
        if adm(m): hi = m
        else: lo = m
    return hi

def report(r):
    res = {}
    for name, s, fn, _ in ci.IND:
        if s == "plan": continue
        res[name] = fn(r) if s is None else fn(r[s])
    return res

if __name__ == "__main__":
    for f in sys.argv[1:]:
        m = sio.loadmat(f, squeeze_me=True)
        print(f"\n{f}: shapes seq {m['nshapes_seq']} dao {m['nshapes_dao']}, MU-weights seq {m['mu_seq']:.1f} dao {m['mu_dao']:.1f}, "
              f"cpu fmo {m['tfmo']:.0f}s seq {m['tseq']:.0f}s dao {m['tdao']:.0f}s")
        out = {}
        for k in ("dose_fmo", "dose_seq", "dose_dao"):
            r = [d * FRACTIONS for d in sample(m[k])]; p50 = ci.D(r[2], 50)
            ka = admissible_scale(r); ka = 1.0 if ka != ka else ka; kd = 68.0 / p50
            ra, rd = [d * ka for d in r], [d * kd for d in r]
            out[k] = dict(raw=report(r), adm=report(ra), d50=report(rd), scale_adm=ka, scale_d50=kd)
            print(f"  {k}: raw PTV D50 {p50:.1f} D95 {ci.D(r[2],95):.1f}; GS adm-normalized {out[k]['adm']['GS']:.4f} (x{ka:.3f}); "
                  f"GS at D50=68 {out[k]['d50']['GS']:.4f}")
        json.dump(dict(file=os.path.basename(f), shapes_seq=int(m["nshapes_seq"]), shapes_dao=int(m["nshapes_dao"]),
                       mu_seq=float(m["mu_seq"]), mu_dao=float(m["mu_dao"]), results=out),
                  open(f[:-4] + "_eval.json", "w"), indent=1)
