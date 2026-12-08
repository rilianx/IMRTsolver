#!/usr/bin/env python3
"""irace target runner: target-runner.py <mode f|gs|f2> <configID> <instanceID> <seed> <instance> [param value ...]
Prints the gs_oar value of the best plan (to be minimized)."""
import os, sys, subprocess, tempfile
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
EXE = os.path.join(ROOT, "experiments", "irace", "AS_irace")
mode, cid, iid, seed, inst = sys.argv[1:6]
p = dict(zip(sys.argv[6::2], sys.argv[7::2]))
b = os.path.basename(inst)
coord = f"data/TRT00X/{b[:6]}-coord.txt" if b.startswith("TRT") else "data/Equidistantes/equidist-coord.txt"
final = mode.endswith("2")  # f2/gs2: final GS (gs_*_ptv_0.5, with the '@' criteria), 50 000 evaluations, current binary
if final: EXE = os.path.join(ROOT, "AS")
args = [EXE, f"--file-dep={inst}", f"--file-coord={coord}", f"--seed={seed}", "--maxeval=" + ("50000" if final else "10000"),
        "--evals=" + ("eval_functions/hd/gs_ils_ptv_0.5.txt,eval_functions/hd/gs_oar_ptv_0.5.txt" if final
                      else "eval_functions/gs_ils76.txt,eval_functions/gs_oar76.txt"), "--of=1",
        f"--min-delta={p['eps']}", f"--perturbation-size={p['psize']}"]
if mode.startswith("f"):
    zmin = float(p["zminptv"]); zmax = zmin + float(p["dzptv"])
    args += ["--sf=2", f"--pr-neigh={p['pr1']},1.0", f"--w=1,1,{p['wptv']}",
             f"--zmin=0,0,{zmin}", f"--zmax={p['zo1']},{p['zo2']},{zmax}"]
    if p.get("targ") == "1": args += ["--targeted"]   # gradient guidance with the exact gradient of F
else:
    args += ["--sf=0", "--targeted", "--neighborhoods=swap,aperture,intensity",
             f"--pr-neigh=1.0,{p['pr1']},1.0", f"--swap-candidates={p['swapcand']}"]
with tempfile.NamedTemporaryFile(suffix=".conv", delete=False) as t: out = t.name
args.append(f"--output-file={out}")
r = subprocess.run(args, cwd=ROOT, capture_output=True, text=True)
try:
    v = open(out).read().strip().split("\n")[-1].split(";")
    print(float(v[9] if final else v[7]))
finally:
    os.remove(out)
