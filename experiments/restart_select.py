#!/usr/bin/env python3
"""Variant C of run_restarts.sh: for each instance, copy the best plan of the 4 short ILS (rs_c1{k}_<set>, final GS =
column 9 of the last line of the conv) to experiments/results/rs_best/<instance>.plan and record the choice."""
import os, sys, shutil
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
n, f = sys.argv[1:3]; os.makedirs(os.path.join(R, "rs_best"), exist_ok=True)
with open(os.path.join(R, "rs_best", f"choice_{n}.txt"), "w") as out:
    for inst in [os.path.basename(l.strip())[:-4] for l in open(f) if l.strip()]:
        vals = []
        for k in range(4):
            last = open(os.path.join(R, f"rs_c1{k}_{n}", f"{inst}-s1.conv")).read().strip().split("\n")[-1].split(";")
            vals.append(float(last[9]))
        k = min(range(4), key=lambda i: vals[i])
        shutil.copy(os.path.join(R, f"rs_plans{k}", inst + ".plan"), os.path.join(R, "rs_best", inst + ".plan"))
        out.write(f"{inst} {k} " + " ".join(f"{v:.4f}" for v in vals) + "\n")
