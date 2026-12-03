#!/usr/bin/env python3
"""Python version of the global score of the solver (EvaluatorGS, GS_RELU = gs_oar) read from a score file.

Score file: the evaluator type, then one criterion per line: [!|@]type x organ min max weight (# comments).
  D x: dose received by at least x% of the voxels (D 00 = max), Dmean, Dlow x (mean of the (100-x)% coldest),
  Dhigh x (mean of the x% hottest). min > 0: tumor lower bound; max > 0: organ upper bound.
"""
import numpy as np

def load_scores(path):
    lines = [l.split("#")[0].split() for l in open(path)]
    lines = [l for l in lines if l]
    kind, out = lines[0][0], []
    for l in lines[1:]:
        t = l[0]; hard = t.startswith("!"); t = t.lstrip("!"); after = t.startswith("@"); t = t.lstrip("@")
        out.append(dict(type=t, x=float(l[1]), organ=int(l[2]), min=float(l[3]), max=float(l[4]), w=float(l[5]),
                        hard=hard, after=after))
    return kind, out

def value(sc, d):
    """value of a criterion for the doses d of its organ (same index conventions as the solver)"""
    n = len(d)
    if sc["type"] == "Dmean": return float(np.mean(d))
    idx = int((n - 1) * (1.0 - sc["x"] / 100.0))
    s = np.sort(d)
    if sc["type"] == "D": return float(s[idx])
    if sc["type"] == "Dlow": return float(s[:idx + 1].mean())
    if sc["type"] == "Dhigh": return float(s[idx:].mean())
    raise ValueError(sc["type"])

def gs_relu(scores, doses):
    """GS_RELU value of the dose distribution (doses[o] = voxel doses of organ o) and admissibility"""
    vals = [value(sc, doses[sc["organ"]]) for sc in scores]
    adm = all(not (sc["min"] and v < sc["min"]) and not (sc["hard"] and v > sc["max"]) for sc, v in zip(scores, vals))
    s = 0.0
    for sc, v in zip(scores, vals):
        if sc["max"] > 0:
            if sc["after"] and not adm: continue
            r = v / sc["max"]
            if adm: s += sc["w"] * (r - 1)
            elif sc["hard"]: s += sc["w"] * max(r - 1, 0)
        else:
            s += sc["w"] * max(sc["min"] / v - 1, 0)
    if not adm: s += 1.0
    return s, adm, vals
