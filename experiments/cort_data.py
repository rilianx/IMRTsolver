#!/usr/bin/env python3
"""Prostate case of the CORT dataset (Craft et al. 2014, GigaScience, doi 10.5524/100110) as per-angle solver files.

  python3 experiments/cort_data.py [--scale S]     # data/CORT/PROSTATE -> data/BAO/CORTP/, data/BAO/CORTP-coord.txt

CORT prostate: 180 coplanar beams (gantry 0, 2, ..., 358), 1x1 cm beamlets, dose-influence matrices computed with CERR
(Gy per MU). Organs (order of the solver): bladder, rectum, left and right femoral heads, PTV_68 (68 Gy) and PTV_56
without the PTV_68 voxels (56 Gy, pelvic lymph nodes). The doses are multiplied by --scale (default: such that a
uniform intensity 10 on the equidistant set 0-72-144-216-288 gives a median dose of 68 Gy in PTV_68), so the
intensities of the solver (integers 0..28) are in the same range as in the TRT and CERR instances.
"""
import os, sys, glob, argparse
import numpy as np, scipy.io as io, scipy.sparse as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bao_data as B

SRC = os.path.join(B.ROOT, "data/CORT/PROSTATE")
P = "CORTP"
STRUCT = [("BLADDER", "Bladder"), ("RECTUM", "Rectum"), ("FEMHEADL", "Lt_femoral_head"), ("FEMHEADR", "Rt_femoral_head"),
          ("PTVHIGH", "PTV_68"), ("PTVLOW", "PTV_56")]
assert tuple(o for o, _ in STRUCT) == B.CORT_ORGANS

def voxels():
    v = {o: np.unique(io.loadmat(os.path.join(SRC, f + "_VOILIST.mat"))["v"].ravel().astype(np.int64) - 1)
         for o, f in STRUCT}                                   # Matlab indices (1-based)
    v["PTVLOW"] = np.setdiff1d(v["PTVLOW"], v["PTVHIGH"])
    return v

def load(a):
    D = io.loadmat(os.path.join(SRC, f"Gantry{a}_Couch0_D.mat"))["D"].tocsr()
    bi = io.loadmat(os.path.join(SRC, f"Gantry{a}_Couch0_BEAMINFO.mat"))
    return D, bi["x"].ravel(), bi["y"].ravel()

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--scale", type=float); a = ap.parse_args()
    V = voxels(); print({o: len(v) for o, v in V.items()})
    if a.scale is None:
        dose = sum(load(g)[0][V["PTVHIGH"]] @ np.full(load(g)[0].shape[1], 10.0) for g in (0, 72, 144, 216, 288))
        a.scale = 68.0 / np.median(dose); print("scale", a.scale)
    d = os.path.join(B.OUT, P); os.makedirs(os.path.join(d, "coord"), exist_ok=True)
    lines = []
    for g in B.angles(P):
        D, x, y = load(g)
        # every row (leaf pair, fixed x) must be a contiguous range of y (the collimator assumes it)
        for xv in np.unique(x):
            ys = np.sort(y[x == xv]); assert np.allclose(np.diff(ys), 1.0), (g, xv, ys)
        cf = os.path.join(d, "coord", f"CORTP_CoordinatesBeam_{g}.txt")
        with open(cf, "w") as f:
            for i, (xv, yv) in enumerate(zip(x, y)): f.write(f"{i}\t{xv:g}\t{yv:g}\n")
        lines.append(f"{g};{os.path.relpath(cf, B.ROOT)}")
        for o, (organ, _) in enumerate(STRUCT):
            dat = B.angle_file(P, o, g)
            open(dat, "w").write(f"stub: the solver reads the cache {os.path.basename(dat)}.bin (cort_data.py)\n")
            M = sp.csc_matrix(D[V[organ]] * a.scale); M.eliminate_zeros()
            B.write_cache(dat + ".bin", dat, M, [g], {g: len(x)})
        print(g, len(x), "beamlets", flush=True)
    open(os.path.join(B.ROOT, B.coord_file(P)), "w").write("\n".join(lines) + "\n")
    open(os.path.join(d, "scale.txt"), "w").write(f"{a.scale}\n")
