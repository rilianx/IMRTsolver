#!/usr/bin/env python3
"""Builds the CORT instance on matRad's own dose engine (export_dij.m output), with the voxels of data/CORT (same
structures and body sample), so that our method, z and the real matRad plans are evaluated with the same dose
influence matrix. Doses scaled as in build_cort.py (uniform intensity 14 -> mean PTV dose 68 Gy); the scale factor
is stored so that matRad's plans (Gy per fraction x 30 fractions) can be evaluated in the same units.
  python3 experiments/cort/matrad/build_cort_matrad.py <dij.mat> [out_dir=data/CORTm]"""
import os, sys, json
import numpy as np, scipy.io as sio
src = sys.argv[1]; out = sys.argv[2] if len(sys.argv) > 2 else "data/CORTm"
ANGLES = [0, 72, 144, 216, 288]; NAMES = ["BLADDER", "RECTUM", "PTV", "FEMORAL", "BODY"]
m = sio.loadmat(src, squeeze_me=True)
D = m["D"].tocsr(); Y, X, Z = [int(v) for v in m["ctDim"]]
def to_matrad(v):  # C-order index of the pyRadPlan cube (z, y, x) -> matRad linear index (Fortran, [y x z])
    z, y, x = np.unravel_index(v, (Z, Y, X)); return y + Y * x + Y * X * z
vox = {n: np.loadtxt(f"data/CORT/CORT_0-72-144-216-288-voxelIndex_{n}.txt", dtype=int)[:, 1] for n in NAMES}
ptv = D[to_matrad(vox["PTV"])]
uni = np.asarray(ptv.sum(axis=1)).ravel()
scale = 68.0 / (14 * uni.mean())
os.makedirs(os.path.join(out, "Coordinates"), exist_ok=True)
base = os.path.join(out, "CORTm_" + "-".join(map(str, ANGLES)))
for n in NAMES:
    M = (D[to_matrad(vox[n])] * scale).toarray()
    with open(f"{base}-DDM_{n}.dat", "w") as f, open(f"{base}-voxelIndex_{n}.txt", "w") as g:
        f.write(f"param ddm{n}:\t" + "\t".join(str(j + 1) for j in range(M.shape[1])) + "\t:=\n")
        for i, row in enumerate(M):
            f.write(f"{i + 1}\t" + "\t".join("0.0" if x == 0 else f"{x:.6g}" for x in row) + "\n")
            g.write(f"{i + 1}\t{vox[n][i]}\t{i}\n")
        f.write(";\n")
coord = []; nb = []
for a, pos in zip(ANGLES, m["rayPos"]):
    pos = np.atleast_2d(pos) / 10.0; nb.append(len(pos)); rows = {}
    for x, z in pos[:, [0, 2]]: rows.setdefault(round(z, 6), []).append(x)
    for z, xs in rows.items():
        xs = sorted(xs); assert all(abs(xs[k + 1] - xs[k] - 1) < 1e-6 for k in range(len(xs) - 1)), (a, z, xs)
    p = os.path.join(out, "Coordinates", f"CORTm_CoordinatesBeam_{a}.txt")
    with open(p, "w") as f:
        for i, (x, z) in enumerate(pos[:, [0, 2]]): f.write(f"{i}\t{z:g}\t{x:g}\n")
    coord.append(f"{a};{p}")
assert sum(nb) == D.shape[1]
open(os.path.join(out, "CORTm-coord.txt"), "w").write("\n".join(coord) + "\n")
with open(os.path.join(out, "CORTm.txt"), "w") as f:
    f.write(" ".join(map(str, ANGLES)) + "\n")
    for n in NAMES: f.write(f"{base}-DDM_{n}.dat\n")
json.dump(dict(scale=scale, beamlets=nb, gy_per_unit_fraction_dose=30 * 1.0), open(os.path.join(out, "scale.json"), "w"))
print("scale", scale, "beamlets", nb)
