#!/usr/bin/env python3
"""Exports our CERR/TRT instances (dose deposition matrices of bladder, rectum and PTV + beamlet coordinates) as .mat
files that matrad_generic.m turns into matRad's dij, stf and cst, so that the real matRad optimizes on the same dose.
  python3 experiments/matrad_real/export_instance.py <instances.txt> <out_dir>"""
import os, sys
import numpy as np, scipy.io as sio, scipy.sparse as sp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import lower_bound as LB
from campaign import coord_file
insts = [l.strip() for l in open(sys.argv[1]) if l.strip()]; out = sys.argv[2]; os.makedirs(out, exist_ok=True)
for inst in insts:
    name = os.path.basename(inst)[:-4]
    if os.path.exists(os.path.join(out, name + ".mat")): continue
    B, R, P = LB.load(inst)
    angles = [int(a) for a in open(os.path.join(LB.ROOT, inst)).readline().split()]
    files = dict(l.strip().split(";") for l in open(os.path.join(LB.ROOT, coord_file(inst))) if l.strip())
    ray = []
    for a in angles:
        c = np.loadtxt(os.path.join(LB.ROOT, files[str(a)]))  # index, row (z, cm), column (x, cm)
        ray.append(np.column_stack([c[:, 2] * 10, np.zeros(len(c)), c[:, 1] * 10]))  # rayPos_bev [x y z] in mm
    assert sum(len(r) for r in ray) == P.shape[1], (name, [len(r) for r in ray], P.shape)
    D = sp.vstack([B, R, P]).tocsc().astype(float)
    sio.savemat(os.path.join(out, name + ".mat"), dict(D=D, nb=B.shape[0], nr=R.shape[0], npv=P.shape[0],
                angles=np.array(angles, float), rayPos=np.array(ray, dtype=object)), do_compression=True)
    print(name, D.shape, [len(r) for r in ray], flush=True)
