#!/usr/bin/env python3
"""Compact, versionable summary of experiments/results (5.6 GB, not in git): one row per run.
  python3 experiments/summarize_results.py  ->  experiments/results_summary/runs.csv.gz, json.csv.gz
runs.csv: campaign, instance, seed, and the last line of the .conv (evaluations; cpu; ...; GS columns as written by
the solver, col 9 = gs_oar). json.csv: campaign, file, and the scalar fields of each json (FMO / matRad-style runs)."""
import os, glob, gzip, json, csv
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(HERE, "results")
out = os.path.join(HERE, "results_summary"); os.makedirs(out, exist_ok=True)
with gzip.open(os.path.join(out, "runs.csv.gz"), "wt", newline="") as f:
    w = csv.writer(f); w.writerow(["campaign", "instance", "seed", "last_conv_line"])
    for p in sorted(glob.glob(f"{R}/*/*.conv")):
        c, b = p.split(os.sep)[-2:]; inst, seed = b[:-5].rsplit("-s", 1)
        lines = open(p).read().strip().split("\n")
        w.writerow([c, inst, seed, lines[-1] if lines else ""])
with gzip.open(os.path.join(out, "json.csv.gz"), "wt", newline="") as f:
    w = csv.writer(f); w.writerow(["campaign", "file", "json_flat"])
    for p in sorted(glob.glob(f"{R}/*/*.json")):
        c, b = p.split(os.sep)[-2:]
        try: j = json.load(open(p))
        except Exception: continue
        w.writerow([c, b, json.dumps(j, separators=(",", ":"))])
print("written", out)
