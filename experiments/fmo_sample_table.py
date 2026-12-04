#!/usr/bin/env python3
"""Table of run_fmo_sample.sh: per group (CERR, TRT patient), mean CPU time of the FMO + rounding and final GS of
FMO + ILS (mean of the seeds) for each voxel fraction, vs the full FMO (curvef_fmo_*, fmo_ptv_cpu)."""
import sys, os, json, statistics as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curve
curve.COL = 9
R = curve.RES
CFG = [("1.0", "curvef_fmo_{}", "fmo_ptv_cpu")] + [(f, "curves%s_fmo_{}" % f, "fmo_s" + f) for f in ("0.25", "0.1", "0.05")]
print("grupo    frac  n  t_fmo(s)  t_ils(s)  GS_final  gana_a_completa")
for ds in ("cerr", "trt"):
    full = curve.runs(CFG[0][1].format(ds))
    for frac, camp, fdir in CFG:
        runs = curve.runs(camp.format(ds))
        groups = {}
        for i, rs in runs.items():
            if i.startswith("TRT004"): continue
            g = i[:6] if i.startswith("TRT") else "CERR"
            j = json.load(open(os.path.join(R, fdir, i + ".json")))
            gs = st.mean(curve.best_until(p, 1, 1e9) for p in rs)
            gf = st.mean(curve.best_until(p, 1, 1e9) for p in full[i])
            groups.setdefault(g, []).append((j["cpu_fmo"] + j["cpu_round"], st.mean(p[-1][1] for p in rs), gs, gs < gf))
        for g, v in sorted(groups.items()):
            print(f"{g:7s} {frac:>5s} {len(v):2d} {st.mean(x[0] for x in v):8.1f} {st.mean(x[1] for x in v):8.1f} "
                  f"{st.mean(x[2] for x in v):9.4f}  {sum(x[3] for x in v)}/{len(v)}")
