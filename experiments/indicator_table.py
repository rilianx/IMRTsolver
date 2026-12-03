#!/usr/bin/env python3
"""Table of selected clinical indicators (mean over instances of the per-instance seed mean) for several campaigns.

  python3 experiments/indicator_table.py <campaign>[=label] ... [--exclude PREFIX]
"""
import sys, statistics as st
sys.path.insert(0, __import__("os").path.dirname(__file__))
from indicators import load, indicators

COLS = ["PTV D95", "PTV HI=(D2-D98)/D50", "PTV V107% (81.3 Gy) %", "Rectum Dmean", "Rectum V60 %", "Rectum V70 %",
        "Rectum V75 %", "Bladder Dmean", "Bladder V75 %", "Bladder V80 %"]
SHORT = ["D95", "HI", "V107", "R Dmean", "R V60", "R V70", "R V75", "B Dmean", "B V75", "B V80"]

args = sys.argv[1:]
excl = None
if "--exclude" in args:
    i = args.index("--exclude"); excl = args[i + 1]; del args[i:i + 2]
print("| campaign | non adm. | " + " | ".join(SHORT) + " |")
print("|---" * (len(SHORT) + 2) + "|")
for a in args:
    name, label = (a.split("=", 1) + [a])[:2]
    data = {k: v for k, v in load(name).items() if not (excl and k.startswith(excl))}
    ind = {k: indicators(v) for k, v in data.items()}
    nonadm = sum(sum(1 for r in v if sorted(r[2])[int((len(r[2]) - 1) * 0.05)] < 72.2 - 1e-6) for v in data.values())
    nruns = sum(len(v) for v in data.values())
    row = [st.mean(ind[k][c] for k in ind) for c in COLS]
    print(f"| {label} | {nonadm}/{nruns} | " + " | ".join(f"{x:.3f}" if c.startswith("PTV HI") else f"{x:.2f}" for x, c in zip(row, COLS)) + " |")
