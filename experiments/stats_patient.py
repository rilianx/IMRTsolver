#!/usr/bin/env python3
"""Per-patient statistics (reviewer: 54 instances = 6 patients). For the proposed method (v3_full_*) vs each other
campaign: per patient, mean difference of the final GS (other - proposed; > 0 = proposed better) over instances
(mean over seeds first) with a 95% t-interval, instances better/worse, admissible runs; overall, a linear mixed model
GS ~ method + (1 + method | patient) + (1 | instance) on all runs (seeds as replicates), reporting the method effect with its
95% CI, and a sign test over patients.
  python3 experiments/stats_patient.py [--with-trt004] [campaign=label ...]"""
import glob, os, sys, statistics as st, collections
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
args = sys.argv[1:]; w4 = "--with-trt004" in args; args = [a for a in args if a != "--with-trt004"]
CMP = [a.split("=", 1) for a in args] or [["curvef_z_{}", "z (irace)"], ["curvef_uni_{}", "GS ILS uniform"]]
def runs(c):
    rows = []
    for ds in ("cerr", "trt"):
        for f in glob.glob(f"{R}/{c.format(ds)}/*.conv"):
            inst, seed = os.path.basename(f)[:-5].rsplit("-s", 1)
            if inst.startswith("TRT004") and not w4: continue
            g = float(open(f).read().strip().split("\n")[-1].split(";")[9])
            rows.append((inst[:6] if inst.startswith("TRT") else "CERR", inst, int(seed), g))
    return pd.DataFrame(rows, columns=["patient", "instance", "seed", "gs"])
P = runs("v3_full_{}"); P["method"] = "proposed"
for camp, lab in CMP:
    O = runs(camp); O["method"] = "other"
    common = set(P.instance) & set(O.instance)
    D = pd.concat([P[P.instance.isin(common)], O[O.instance.isin(common)]], ignore_index=True)
    print(f"\n== proposed vs {lab} ({camp}); {len(common)} instances")
    mi = D.groupby(["patient", "instance", "method"]).gs.mean().unstack()
    mi["diff"] = mi["other"] - mi["proposed"]
    signs = []
    for pat, g in mi.groupby(level=0):
        d = g["diff"].values; m = d.mean(); h = stats.t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / len(d) ** 0.5 if len(d) > 1 else float("nan")
        na = (D[(D.patient == pat)].groupby("method").gs.apply(lambda s: int((s >= 0.5).sum())).to_dict())
        signs.append(np.sign(m))
        print(f"  {pat:7s} n={len(d):2d} diff={m:+.4f} [{m - h:+.4f}, {m + h:+.4f}] better/worse {int((d > 0).sum())}/{int((d < 0).sum())}"
              f"  non-adm proposed/other {na.get('proposed', 0)}/{na.get('other', 0)}")
    k = int(sum(s > 0 for s in signs)); n = len(signs)
    print(f"  patients where proposed is better: {k}/{n}, sign test p={stats.binomtest(k, n).pvalue:.3f}")
    D["is_other"] = (D.method == "other").astype(float)
    m = smf.mixedlm("gs ~ is_other", D, groups="patient", re_formula="1 + is_other", vc_formula={"instance": "0 + C(instance)"}).fit(reml=True)
    b = m.params["is_other"]; lo, hi = m.conf_int().loc["is_other"]
    print(f"  mixed model: effect (other - proposed) = {b:+.4f} [{lo:+.4f}, {hi:+.4f}], p={m.pvalues['is_other']:.2g}")
