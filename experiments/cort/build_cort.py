#!/usr/bin/env python3
"""Builds an IMRTsolver instance from the public CORT prostate case (Craft et al. 2014, matRad's PROSTATE.mat).

  <venv with pyRadPlan>/bin/python experiments/cort/build_cort.py <PROSTATE.mat> [out_dir=data/CORT]

Photon pencil-beam dose influence matrix computed with pyRadPlan (matRad's Python port, generic 6 MV machine),
5 equidistant beams (0, 72, 144, 216, 288), 10 mm beamlets, 3 mm dose grid; one target, PTV_68 (prescription 68 Gy;
the elective PTV_56 is not used). Structures (organ index in the instance and the GS files):
  0 bladder, 1 rectum, 2 PTV_68, 3 femoral heads (left + right), 4 body: unclassified tissue (BODY minus all other
  structures) that receives dose, random sample of 20000 voxels (seed 1).
Doses are scaled so that a uniform intensity of 14 (half of the maximum 28) gives a mean PTV dose of 68 Gy.
Writes the AMPL-like deposition files (*-DDM_*.dat + *-voxelIndex_*.txt), the beamlet coordinates of each beam
(row = leaf pair = beam's-eye-view z, column = x, in cm), the coordinates index and the instance file CORT.txt.
"""
import os, sys
import numpy as np
from pyRadPlan import load_patient, PhotonPlan, generate_stf, calc_dose_influence

src = sys.argv[1]; out = sys.argv[2] if len(sys.argv) > 2 else "data/CORT"
ANGLES = [0, 72, 144, 216, 288]
os.makedirs(os.path.join(out, "Coordinates"), exist_ok=True)

ct, cst = load_patient(src)
idx = {v.name: np.asarray(v.get_indices(order="numpy")) for v in cst.vois}  # C order, as the dij rows
cst.vois = [v for v in cst.vois if v.name != "PTV_56"]            # PTV_68 is the only target
pln = PhotonPlan(machine="Generic")
pln.prop_stf = {"gantry_angles": ANGLES, "couch_angles": [0] * 5, "bixel_width": 10}
pln.prop_dose_calc = {"dose_grid": {"resolution": {"x": 3.0, "y": 3.0, "z": 3.0}}}
stf = generate_stf(ct, cst, pln)
dij = calc_dose_influence(ct, cst, stf, pln)
D = dij.physical_dose.flat[0].tocsr()
nb = [len(b.rays) for b in stf.beams]
assert D.shape[1] == sum(nb)

ptv = idx["PTV_68"]
uni = np.asarray(D[ptv].sum(axis=1)).ravel()
if uni.mean() < 1e-9: raise SystemExit("PTV receives no dose: index order mismatch")
scale = 68.0 / (14 * uni.mean())
other = np.unique(np.concatenate([v for k, v in idx.items() if k != "BODY"]))
body = np.setdiff1d(idx["BODY"], other)
body = body[np.diff(D[body].indptr) > 0]
body = np.sort(np.random.default_rng(1).choice(body, 20000, replace=False))
organs = [("BLADDER", idx["Bladder"]), ("RECTUM", idx["Rectum"]), ("PTV", ptv),
          ("FEMORAL", np.union1d(idx["Lt femoral head"], idx["Rt femoral head"])), ("BODY", body)]
print("scale", scale, "beamlets", nb, {n: len(v) for n, v in organs})

base = os.path.join(out, "CORT_" + "-".join(map(str, ANGLES)))
for name, vox in organs:
    M = (D[vox] * scale).toarray()
    with open(f"{base}-DDM_{name}.dat", "w") as f, open(f"{base}-voxelIndex_{name}.txt", "w") as g:
        f.write(f"param ddm{name}:\t" + "\t".join(str(j + 1) for j in range(M.shape[1])) + "\t:=\n")
        for i, row in enumerate(M):
            f.write(f"{i + 1}\t" + "\t".join("0.0" if x == 0 else f"{x:.6g}" for x in row) + "\n")
            g.write(f"{i + 1}\t{vox[i]}\t{i}\n")
        f.write(";\n")

coord = []
for a, b in zip(ANGLES, stf.beams):
    p = os.path.join(out, "Coordinates", f"CORT_CoordinatesBeam_{a}.txt")
    pos = np.array([r.ray_pos_bev for r in b.rays]) / 10.0
    rows = {}
    for x, z in pos[:, [0, 2]]: rows.setdefault(z, []).append(x)
    for z, xs in rows.items():  # the collimator needs contiguous rows
        xs = sorted(xs); assert all(abs(xs[k + 1] - xs[k] - 1) < 1e-6 for k in range(len(xs) - 1)), (a, z, xs)
    with open(p, "w") as f:
        for i, (x, z) in enumerate(pos[:, [0, 2]]): f.write(f"{i}\t{z:g}\t{x:g}\n")
    coord.append(f"{a};{p}")
open(os.path.join(out, "CORT-coord.txt"), "w").write("\n".join(coord) + "\n")
with open(os.path.join(out, "CORT.txt"), "w") as f:
    f.write(" ".join(map(str, ANGLES)) + "\n")
    for name in ["BLADDER", "RECTUM", "PTV", "FEMORAL", "BODY"]: f.write(f"{base}-DDM_{name}.dat\n")
print("ok", out)
