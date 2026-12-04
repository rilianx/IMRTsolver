#!/usr/bin/env python3
"""Quality-time curve from the convergence files of campaigns.

  python3 experiments/curve.py <campaign>[@<fmo dir>] [<campaign> ...] [--col N] [--csv out.csv] [--exclude INSTANCE_PREFIX] [--gs]

With the GS+HD evaluators (5 criteria) gs_oar is column 8: use --col 8 --gs.

For each run, best OF value (column N of the convergence file: 7 = gs_oar with two GS evaluators,
3 = F with one GS evaluator) reached up to time t (CPU seconds of the search, column 1)
and up to e evaluations (column 0); averaged over the seeds of each instance and then over the instances.
"""
import os, sys, glob, statistics as st

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
TIMES = [0.5, 1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50, 60, 90, 120, 180, 240, 300, 350, 400, 450, 500, 600, 700, 800]
COL = 7
EXCLUDE = None  # instance prefix left out (e.g. TRT004)
ADMISSIBLE_ONLY = True
EVALS = [2500, 5000, 10000, 15000, 20000, 30000, 40000, 50000, 75000, 100000, 150000, 200000, 300000, 400000]

def runs(name):
    """name may be <campaign>@<fmo dir>: the CPU time of the FMO + rounding of each instance (json of
    fmo_baseline.py, cpu_fmo + cpu_round) is added to the time of the search (the search starts from its plan)"""
    import json
    name, _, fmo = name.partition("@")
    out = {}
    for f in glob.glob(os.path.join(RES, name, "*.conv")):
        inst = os.path.basename(f).rsplit("-s", 1)[0]
        if EXCLUDE and inst.startswith(EXCLUDE): continue
        off = 0.0
        if fmo:
            j = json.load(open(os.path.join(RES, fmo, inst + ".json"))); off = j["cpu_fmo"] + j["cpu_round"]
        pts = []
        lines = open(f).read().strip().split("\n")
        for l in lines[:-1]:  # the last line is the re-evaluated best plan
            v = l.split(";")
            pts.append((int(v[0]), float(v[1]) + off, float(v[COL])))
        out.setdefault(inst, []).append(pts)
    return out

def mean_offset(name):
    """<campaign>@<fmo dir>: mean CPU time of the FMO + rounding over the instances of the campaign"""
    import json
    name, _, fmo = name.partition("@"); offs = []
    for inst in runs(name):
        j = json.load(open(os.path.join(RES, fmo, inst + ".json"))); offs.append(j["cpu_fmo"] + j["cpu_round"])
    return st.mean(offs)

def best_until(pts, key, limit):
    b = float("nan")
    for p in pts:
        if p[key] > limit: break
        b = p[2] if b != b or p[2] < b else b
    return b

def curve(name, key, grid):
    R = runs(name); res = []
    for g in grid:
        vals = []
        for inst, rs in R.items():
            v = [best_until(p, key, g) for p in rs]
            v = [x for x in v if x == x and (x < 0.5 or not ADMISSIBLE_ONLY)]  # only admissible values (GS)
            if len(v) < len(rs): break
            vals.append(st.mean(v))
        else:
            res.append((g, st.mean(vals))); continue
        res.append((g, None))
    return res

if __name__ == "__main__":
    args = sys.argv[1:]; csv = png = None
    if "--col" in args:
        COL = int(args[args.index("--col")+1]); ADMISSIBLE_ONLY = (COL == 7)
        args = [a for k,a in enumerate(args) if a != "--col" and (k==0 or args[k-1] != "--col")]
    if "--gs" in args:  # the column is a GS value (only admissible values count), e.g. --col 8 with GS+HD
        ADMISSIBLE_ONLY = True; args = [a for a in args if a != "--gs"]
    if "--exclude" in args:
        EXCLUDE = args[args.index("--exclude")+1]; args = [a for a in args if a not in ("--exclude", EXCLUDE)]
    if "--csv" in args: csv = args[args.index("--csv")+1]; args = [a for a in args if a not in ("--csv", csv)]
    if "--png" in args: png = args[args.index("--png")+1]; args = [a for a in args if a not in ("--png", png)]
    T = {n: curve(n, 1, TIMES) for n in args}
    E = {n: curve(n, 0, EVALS) for n in args}
    fmt = lambda x: "    -   " if x is None else f"{x:8.4f}"
    print("tiempo(s) " + " ".join(f"{n:>16s}" for n in args))
    for i, t in enumerate(TIMES): print(f"{t:8.1f}  " + " ".join(f"{fmt(T[n][i][1]):>16s}" for n in args))
    print("\nevaluaciones " + " ".join(f"{n:>16s}" for n in args))
    for i, e in enumerate(EVALS): print(f"{e:11d}  " + " ".join(f"{fmt(E[n][i][1]):>16s}" for n in args))
    if csv:
        with open(csv, "w") as f:
            f.write("campaign,axis,x,gs_oar\n")
            for n in args:
                for t, v in T[n]: f.write(f"{n},time,{t},{'' if v is None else v}\n")
                for e, v in E[n]: f.write(f"{n},evals,{e},{'' if v is None else v}\n")
