#!/usr/bin/env python3
"""Dose matrices per beam angle (for beam angle optimization, BAO) and instances for any set of angles.

The data only has matrices for the 14 equidistant sets of 5 angles of each patient (0-70-140-210-280, 5-75-...,
65-135-...), which together cover the 70 angles 0, 5, ..., 345 (each angle in exactly one set). The columns of an
angle are taken from the set that contains it, so any set of angles can be assembled.

Voxels: rows are identified by the voxel id (2nd column of the voxelIndex files). In CERR every set has the same
voxels; in TRT the organ (not PTV) voxel lists vary slightly between sets (up to 10% of the bladder of TRT002), and
the voxels that are missing in some sets receive high doses (they are not zero-dose voxels), so an organ is taken as
the voxels present in all 14 sets (intersection).

  python3 experiments/bao_data.py build <patient>                  # per-angle matrices -> data/BAO/<patient>.npz
  python3 experiments/bao_data.py angles <patient>                 # per-angle solver files -> data/BAO/<patient>/
  python3 experiments/bao_data.py instance <patient> <a1> <a2> ... # -> data/BAO/<patient>_bao_<a1>-...txt
patient: TRT001..TRT005 or CERR.
The instance lists one stub .dat file per organ and angle; the solver reads their caches (.dat.bin, stamped with the stubs).
"""
import os, sys, glob, struct, re, threading
import numpy as np, scipy.sparse as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lower_bound import read_cache

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "BAO")
ANGLES = list(range(0, 350, 5))

def sets(patient):
    """[(angles, [dat bladder, dat rectum, dat PTV])] of the 14 equidistant sets of the patient"""
    out = []
    if patient == "CERR":
        for f in sorted(glob.glob(os.path.join(ROOT, "data/Equidistantes/*_DDM_BLADDER.dat"))):
            b = os.path.basename(f)[:-len("_DDM_BLADDER.dat")]
            out.append(([int(a) for a in b.split("_")],
                        [f.replace("BLADDER", o) for o in ("BLADDER", "RECTUM", "PTVHD")]))
        return out
    for f in sorted(glob.glob(os.path.join(ROOT, f"data/TRT00X/{patient}_*-DDM_VEJIGA.dat"))):
        b = os.path.basename(f)[len(patient) + 1:-len("-DDM_VEJIGA.dat")]
        ptv = f.replace("VEJIGA", "LECHOPROST")
        if not os.path.exists(ptv): ptv = f.replace("VEJIGA", "PROSTATA")
        out.append(([int(a) for a in b.split("-")], [f, f.replace("VEJIGA", "RECTO"), ptv]))
    return out

def voxel_ids(dat):
    """voxel id of each row of the solver matrix (row = 3rd column of the voxelIndex file)"""
    vi = re.sub("_DDM_", "_voxelIndex", dat); vi = re.sub("-DDM_", "-voxelIndex_", vi); vi = vi[:-4] + ".txt"
    rows = np.loadtxt(vi, dtype=np.int64)
    ids = np.empty(len(rows), dtype=np.int64); ids[rows[:, 2]] = rows[:, 1]
    return ids

def nbeamlets(patient):
    cf = os.path.join(ROOT, "data/Equidistantes/equidist-coord.txt" if patient == "CERR" else f"data/TRT00X/{patient}-coord.txt")
    files = dict(l.strip().split(";") for l in open(cf) if l.strip())
    return {int(a): sum(1 for l in open(os.path.join(ROOT, f)) if l.strip()) for a, f in files.items()}

def build(patient):
    S = sets(patient); nb = nbeamlets(patient)
    assert sorted(a for angs, _ in S for a in angs) == ANGLES, "the sets must cover every angle once"
    data = {}
    for o in range(3):
        ids = [voxel_ids(fs[o]) for _, fs in S]
        common = np.array(sorted(set.intersection(*[set(i.tolist()) for i in ids])))
        data[f"ids{o}"] = common
        print(patient, "organ", o, "voxels", [len(i) for i in ids][:3], "... common", len(common), flush=True)
        for (angs, fs), idv in zip(S, ids):
            M = read_cache(fs[o] + ".bin").tocsc()
            pos = {v: k for k, v in enumerate(idv)}
            rows = np.array([pos[v] for v in common])
            M = M[rows]
            assert M.shape[1] == sum(nb[a] for a in angs)
            c = 0
            for a in angs:
                B = M[:, c:c + nb[a]].tocsc(); c += nb[a]
                data[f"o{o}_a{a}_data"], data[f"o{o}_a{a}_indices"], data[f"o{o}_a{a}_indptr"] = B.data, B.indices, B.indptr
                data[f"o{o}_a{a}_shape"] = np.array(B.shape)
    os.makedirs(OUT, exist_ok=True)
    np.savez_compressed(os.path.join(OUT, patient + ".npz"), **data)

class AngleData:
    """per-angle dose matrices of a patient: mat(o, a) is the (voxels x beamlets) CSC matrix of organ o, angle a"""
    def __init__(self, patient):
        self.patient = patient; self.z = None; self.cache = {}
    def mat(self, o, a):
        if self.z is None: self.z = np.load(os.path.join(OUT, self.patient + ".npz"))
        if (o, a) not in self.cache:
            k = f"o{o}_a{a}_"
            self.cache[o, a] = sp.csc_matrix((self.z[k + "data"], self.z[k + "indices"], self.z[k + "indptr"]),
                                             shape=tuple(self.z[k + "shape"]))
        return self.cache[o, a]
    def mats(self, angles):
        return [sp.hstack([self.mat(o, a) for a in angles]).tocsr() for o in range(3)]

def write_cache(path, src, M, angles, nb):
    st = os.stat(src); M = M.tocsc()
    with open(path, "wb") as f:
        f.write(b"IMRTDEP1"); f.write(struct.pack("<qq", st.st_size, int(st.st_mtime)))
        f.write(struct.pack("<ii", M.shape[0], len(angles)))
        c = 0
        for a in angles:
            f.write(struct.pack("<ii", a, nb[a]))
            for j in range(c, c + nb[a]):
                s, e = M.indptr[j], M.indptr[j + 1]
                rec = np.empty(e - s, dtype=np.dtype([("k", "<i4"), ("d", "<f8")]))
                rec["k"], rec["d"] = M.indices[s:e], M.data[s:e]
                f.write(struct.pack("<i", e - s)); f.write(rec.tobytes())
            c += nb[a]

ORGANS = ("BLADDER", "RECTUM", "PTV")
CORT_ORGANS = ("BLADDER", "RECTUM", "FEMHEADL", "FEMHEADR", "PTVHIGH", "PTVLOW")   # cort_data.py

def organs(patient): return CORT_ORGANS if patient.startswith("CORT") else ORGANS
def angles(patient): return list(range(0, 360, 2)) if patient.startswith("CORT") else ANGLES
def coord_file(patient):
    if patient.startswith("CORT"): return f"data/BAO/{patient}-coord.txt"
    return "data/Equidistantes/equidist-coord.txt" if patient == "CERR" else f"data/TRT00X/{patient}-coord.txt"

def angle_file(patient, o, a):
    """per-angle deposition file of the solver (stub + cache): data/BAO/<patient>/<a>-DDM_<organ>.dat; the solver
    takes the angle from the numbers of the path and merges the files of the same organ (same voxels: intersection)"""
    return os.path.join(OUT, patient, f"{a}-DDM_{organs(patient)[o]}.dat")

def angle_files(patient, data=None):
    """write the per-angle files of every angle (once; the CORT files are written by cort_data.py)"""
    if patient.startswith("CORT"): return
    nb = nbeamlets(patient)
    for a in ANGLES:
        for o in range(3):
            dat = angle_file(patient, o, a)
            if os.path.exists(dat + ".bin"): continue
            data = data or AngleData(patient)
            os.makedirs(os.path.dirname(dat), exist_ok=True)
            open(dat, "w").write(f"stub: the solver reads the cache {os.path.basename(dat)}.bin (bao_data.py)\n")
            write_cache(dat + ".bin", dat, data.mat(o, a), [a], nb)

def instance(patient, angles, data=None):
    """write an instance of the solver for the angles (it lists the per-angle files); returns its path (relative to
    the repository)"""
    angle_files(patient, data)
    angles = sorted(angles)
    name = ("equidist" if patient == "CERR" else patient) + "_bao_" + "-".join(map(str, angles))
    inst = os.path.join(OUT, name + ".txt")
    files = [os.path.relpath(angle_file(patient, o, a), ROOT) for o in range(len(organs(patient))) for a in angles]
    text = " ".join(map(str, angles)) + "\n" + "\n".join(files) + "\n"
    if not os.path.exists(inst) or open(inst).read() != text:   # atomic: instances are written by parallel runs
        tmp = f"{inst}.{os.getpid()}.{threading.get_ident()}"
        open(tmp, "w").write(text); os.replace(tmp, inst)
    return os.path.relpath(inst, ROOT)

if __name__ == "__main__":
    if sys.argv[1] == "build":
        for p in sys.argv[2:]: build(p)
    elif sys.argv[1] == "angles":
        for p in sys.argv[2:]: angle_files(p)
    elif sys.argv[1] == "instance":
        print(instance(sys.argv[2], [int(a) for a in sys.argv[3:]]))
