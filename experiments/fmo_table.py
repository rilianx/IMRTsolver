#!/usr/bin/env python3
"""Convex baseline table: z, GS+HD ILS, FMO (continuous / deliverable rounding) and FMO + GS+HD ILS.

  python3 experiments/fmo_table.py <set: cerr|trt> [--exclude PREFIX] [--fmo-dir D] [--ils CAMPAIGN] [--uniform CAMPAIGN] [--scores gs_oar_file]
"""
import os, sys, json, glob, statistics as st
import numpy as np
from scipy.stats import wilcoxon
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ablation_table.py")).read().split("args = sys.argv")[0]
exec(src.replace("__file__", repr(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ablation_table.py"))))
sys.path.insert(0, os.path.dirname(RES))

def opt(k, d):
    return sys.argv[sys.argv.index(k) + 1] if k in sys.argv else d
s = sys.argv[1]; excl = opt("--exclude", None)
FMO = opt("--fmo-dir", "fmo"); ILS = opt("--ils", f"fmo_ils_{s}"); UNI = opt("--uniform", f"abl_full2_{s}")
SCORES = opt("--scores", SCORES)
lists = {"cerr": "experiments/cerr14.txt", "trt": "experiments/trt_test50.txt"}
insts = [os.path.basename(l.strip())[:-4] for l in open(lists[s]) if l.strip()]
insts = [i for i in insts if not (excl and i.startswith(excl))]

def camp(name):  # instance -> (mean GS+HD, mean time, nonadm, runs, mean Rmean, Bmean, RV75)
    D = load(name, excl); out = {}
    for i, v in D.items():
        out[i] = (st.mean(x for x, _, _ in v), st.mean(t for _, _, t in v), sum(1 for _, a, _ in v if not a), len(v))
    return out
J = {i: json.load(open(os.path.join(RES, FMO, i + ".json"))) for i in insts}
rows = [("z (irace)", camp(f"fm_f_{s}")), ("ILS GS+HD (uniforme)", camp(UNI)),
        ("FMO continua (no entregable)", {i: (J[i]["fmo"].get("gs", J[i]["fmo"].get("gs_hd")), J[i]["t_fmo"], 0, 1) for i in insts}),
        ("FMO redondeada (entregable)", {i: (J[i]["rounded"].get("gs", J[i]["rounded"].get("gs_hd")), J[i]["t_fmo"] + J[i]["t_round"],
                                            int(J[i]["rounded"].get("gs", J[i]["rounded"].get("gs_hd")) >= 0.5), 1) for i in insts})]
F = camp(ILS)
rows.append(("FMO + ILS GS+HD", {i: (F[i][0], F[i][1] + J[i]["t_fmo"] + J[i]["t_round"], F[i][2], F[i][3]) for i in F}))
ref = dict(rows)["FMO + ILS GS+HD"]
print("| método | no adm. | GS+HD media | mejor/peor que FMO+ILS | p | tiempo (s) |")
print("|---|---|---|---|---|---|")
for label, R in rows:
    common = [i for i in insts if i in R and i in ref]
    a = [ref[i][0] for i in common]; b = [R[i][0] for i in common]
    bw = "" if R is ref else f"{sum(y < x for x, y in zip(a, b))}/{sum(y > x for x, y in zip(a, b))}"
    p = "" if R is ref else f"{wilcoxon(a, b).pvalue:.1e}"
    print(f"| {label} | {sum(R[i][2] for i in common)}/{sum(R[i][3] for i in common)} | {st.mean(b):.4f} | {bw} | {p} | "
          f"{st.mean(R[i][1] for i in common):.1f} |")
