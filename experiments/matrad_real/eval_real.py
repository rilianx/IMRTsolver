#!/usr/bin/env python3
"""Evaluates the real matRad plans (matrad_generic.m output) on our instances with the GS, as matrad_baseline.py:
the plan (fluence, sequenced or after DAO) is scaled by the smallest factor that makes it admissible (D95 >= 72.2 Gy).
Writes results/matrad_real_{fmo,seq,dao}_{cerr,trt}/<instance>.json (same fields as matrad_baseline.py).
  python3 experiments/matrad_real/eval_real.py <instances.txt> <matRad out dir> <ds>[-tuned|-irace]
  python3 experiments/matrad_real/eval_real.py --one <instance> <matRad output .mat>   (prints the GS of the DAO plan)"""
import os, sys, json
import numpy as np, scipy.io as sio
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import lower_bound as LB, gscore as G
_, SC = G.load_scores(os.path.join(LB.ROOT, "eval_functions/hd/gs_oar_ptv_0.5.txt"))
if sys.argv[1] == "--one":  # irace: GS of the DAO plan of one instance (<instance> <matRad output .mat>)
    inst, f = sys.argv[2], sys.argv[3]; mats = LB.load(inst); m = sio.loadmat(f, squeeze_me=True)
    ev = lambda y: G.gs_relu(SC, [M @ y for M in mats])[0]
    y = np.asarray(m["w_dao"], float).ravel(); k = 1.0
    if ev(y) < 0.5:
        while ev(y * k / 1.01) < 0.5 and k > 0.3: k /= 1.01
        lo, hi = k / 1.01, k
    else:
        while ev(y * k) >= 0.5 and k < 3.0: k *= 1.05
        lo, hi = k / 1.05, k
    for _ in range(20):
        mid = (lo + hi) / 2
        if ev(mid * y) < 0.5: hi = mid
        else: lo = mid
    print(ev(hi * y)); sys.exit()
insts, src, ds = [l.strip() for l in open(sys.argv[1]) if l.strip()], sys.argv[2], sys.argv[3]
R = os.path.join(os.path.dirname(HERE), "results")
for inst in insts:
    name = os.path.basename(inst)[:-4]; f = os.path.join(src, name + ".mat")
    if not os.path.exists(f): print("missing", name); continue
    m = sio.loadmat(f, squeeze_me=True); mats = LB.load(inst)
    ev = lambda y: G.gs_relu(SC, [M @ y for M in mats])
    for stage, key in (("fmo", "w_fmo"), ("seq", "w_seq"), ("dao", "w_dao")):
        y = np.asarray(m[key], float).ravel(); lo, hi = 1.0, 1.0
        while ev(hi * y)[0] >= 0.5 and hi < 3.0: lo, hi = hi, hi * 1.05
        if lo < hi:
            for _ in range(20):
                mid = (lo + hi) / 2
                if ev(mid * y)[0] < 0.5: hi = mid
                else: lo = mid
        else:  # admissible at 1: scale down to the smallest admissible factor
            lo = 1.0
            while ev(lo / 1.01 * y)[0] < 0.5 and lo > 0.3: lo /= 1.01
            hi, lo = lo, lo / 1.01
            for _ in range(20):
                mid = (lo + hi) / 2
                if ev(mid * y)[0] < 0.5: hi = mid
                else: lo = mid
        gs, adm, vals = ev(hi * y)
        segs = {"fmo": None, "seq": int(m["nshapes"]), "dao": int(m["nshapes_dao"])}[stage]
        mu = {"fmo": None, "seq": float(m["mu_seq"]) * hi, "dao": float(m["mu_dao"]) * hi}[stage]
        t = float(m["tfmo"]) + (float(m["tseq"]) if stage != "fmo" else 0) + (float(m["tdao"]) if stage == "dao" else 0)
        tag, dsn = ("realt", ds[:-6]) if ds.endswith("-tuned") else ("realr", ds[:-6]) if ds.endswith("-irace") else ("real", ds)
        d = os.path.join(R, f"matrad_{tag}_{stage}_{dsn}"); os.makedirs(d, exist_ok=True)
        json.dump(dict(instance=name, gs=gs, adm=bool(adm), scale=hi, segments=segs, mu=mu, cpu_total=t,
                       criteria={f"{s['type']}{s['x']:g}_o{s['organ']}": v for s, v in zip(SC, vals)}),
                  open(os.path.join(d, name + ".json"), "w"), indent=1)
        print(name, stage, f"gs {gs:.4f} adm {adm} scale {hi:.3f} segs {segs} t {t:.0f}", flush=True)
