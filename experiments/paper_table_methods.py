#!/usr/bin/env python3
"""Table of the paper: final GS (col 9 of the conv; mean over seeds, then instances; TRT without TRT004), admissible
runs, wins/losses vs the final method (paired Wilcoxon) and mean CPU time (s) per run, for z (irace), GS ILS from a
uniform plan, the continuous FMO (not deliverable), the rounded FMO and the final method (FMO + GS ILS)."""
import glob, json, os, statistics as st, collections
from scipy.stats import wilcoxon
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
def camp(c, fmo=None):
    d, t, na = collections.defaultdict(list), collections.defaultdict(list), [0, 0]
    for f in glob.glob(f"{R}/{c}/*.conv"):
        inst = os.path.basename(f).rsplit("-s", 1)[0]
        if inst.startswith("TRT004"): continue
        l = open(f).read().strip().split("\n")[-1].split(";")
        g = float(l[9]); d[inst].append(g); na[1] += 1; na[0] += g >= 0.5
        off = 0
        if fmo: j = json.load(open(f"{R}/{fmo}/{inst}.json")); off = j["cpu_fmo"] + j["cpu_round"]
        t[inst].append(float(l[1]) + off)
    return {k: st.mean(v) for k, v in d.items()}, st.mean(st.mean(v) for v in t.values()), na
def fmo(dirn, key, ds):
    d, t = {}, []
    for f in glob.glob(f"{R}/{dirn}/*.json"):
        j = json.load(open(f))
        if j["instance"].startswith("TRT004") or j["instance"].startswith("TRT") != (ds == "trt"): continue
        d[j["instance"]] = j[key]["gs"]; t.append(j["cpu_fmo"] + (j["cpu_round"] if key == "rounded" else 0))
    return d, st.mean(t), [sum(v >= 0.5 for v in d.values()), len(d)]
def matrad(ds, v):
    d, t = {}, []
    for f in glob.glob(f"{R}/matrad_{v}_{ds}/*.json"):
        j = json.load(open(f))
        if j["instance"].startswith("TRT004"): continue
        d[j["instance"]] = j["gs"]; t.append(j["cpu_total"])
    return d, st.mean(t), [sum(v >= 0.5 for v in d.values()), len(d)]
for ds in ("cerr", "trt"):
    ref, tref, naref = camp(f"v3_full_{ds}", "fmo_v3")
    rows = [("z (irace, previous tuning)", *camp(f"curvef_z_{ds}")), ("z (irace, retuned)", *camp(f"z2_{ds}")), ("GS ILS, uniform start", *camp(f"curvef_uni_{ds}")),
            ("continuous FMO, all voxels (not deliverable)", *fmo("fmo_ptv_cpu", "fmo", ds)),
            ("rounded FMO (final pipeline)", *fmo("fmo_v3", "rounded", ds)),
            ("matRad-style: FMO + sequencing (irace)", *matrad(ds, "seq")),
            ("matRad-style: + segment weight opt. (irace)", *matrad(ds, "swo")),
            ("real matRad DAO, default objectives", *matrad(ds, "real_dao")),
            ("real matRad DAO, irace objectives (P59)", *matrad(ds, "realt_dao")),
            ("real matRad DAO, irace on real matRad (R61)", *matrad(ds, "realr_dao")),
            ("FMO + GS ILS (final)", ref, tref, naref)]
    print(f"\n{ds}")
    for lab, d, t, na in rows:
        k = sorted(set(d) & set(ref)); x = [d[i] for i in k]; y = [ref[i] for i in k]
        cmp = "" if d is ref else f"{sum(a < b for a, b in zip(x, y))}/{sum(a > b for a, b in zip(x, y))} p={wilcoxon(x, y).pvalue:.1e}"
        print(f"  {lab:46s} GS={st.mean(x):+.4f} nonadm={na[0]}/{na[1]} {cmp:22s} t={t:.1f}")
