#!/usr/bin/env python3
"""Ablation table of run_final_v3.sh: mean final GS (col 9 of the conv, mean of the seeds per instance, then over the
instances; TRT without TRT004), wins/losses vs the full method and paired Wilcoxon p."""
import glob, statistics as st, collections, os, sys
from scipy.stats import wilcoxon
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
def load(c):
    if c.startswith("json:"):  # - ILS: GS of the rounded FMO plan
        import json
        return {os.path.basename(f)[:-5]: json.load(open(f))["rounded"]["gs"] for f in glob.glob(f"{R}/{c[5:]}/*.json")
                if not os.path.basename(f).startswith("TRT004")}
    d = collections.defaultdict(list)
    for f in glob.glob(f"{R}/{c}/*.conv"):
        inst = os.path.basename(f).rsplit("-s", 1)[0]
        if inst.startswith("TRT004"): continue
        d[inst].append(float(open(f).read().strip().split("\n")[-1].split(";")[9]))
    return {k: st.mean(v) for k, v in d.items()}
ROWS = [("completo (50k)", "v3_full_{}", None), ("− VT", "v3_notv_{}", "v3_full_{}"), ("− LP de niveles", "v3_nolp_{}", "v3_full_{}"),
        ("− piso (10% sin piso)", "curves0.1tvl_fmo_{}", "v3_full_{}"), ("− inicio FMO (ILS uniforme)", "curvef_uni_{}", "v3_full_{}"),
        ("− ILS (FMO redondeada)", "json:fmo_v3", "v3_full_{}"),
        ("completo (10k)", "v3_full10k_{}", None), ("− `@`", "v3_noat_{}", "v3_full10k_{}"), ("− swap", "v3_noswap_{}", "v3_full10k_{}"),
        ("− guía por gradiente", "v3_notarget_{}", "v3_full10k_{}")]
for ds in sys.argv[1:] or ("cerr", "trt"):
    print(f"\n{ds}")
    for lab, c, ref in ROWS:
        a = load(c.format(ds))
        if not a: print(f"  {lab:30s} (sin datos)"); continue
        if ref is None: print(f"  {lab:30s} {st.mean(a.values()):.4f}  n={len(a)}"); continue
        b = load(ref.format(ds)); k = sorted(set(a) & set(b))
        if len(k) < 5: print(f"  {lab:30s} incompleto"); continue
        x = [a[i] for i in k]; y = [b[i] for i in k]
        print(f"  {lab:30s} {st.mean(x):.4f} vs {st.mean(y):.4f}  mejor/peor {sum(u < v for u, v in zip(x, y))}/{sum(u > v for u, v in zip(x, y))}"
              f"  p={wilcoxon(x, y).pvalue:.2g}  n={len(k)}")
