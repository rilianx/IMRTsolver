#!/usr/bin/env python3
"""Run and compare experimental campaigns of the light solver.

  run:      python3 experiments/campaign.py run <name> <instances file> <seeds> [-j N] [--fm] [--plan] -- <solver args>
            (--fm: also save the dose of every voxel of the best plan in <instance>-s<seed>.fm;
             --plan: also save the intensities of the best plan in <instance>-s<seed>.plan)
            (e.g. seeds: 1-10). Results: experiments/results/<name>/<instance>-s<seed>.conv
            The executable is copied to the campaign folder and the commit/md5 are recorded in version.txt.
            Runs already finished are skipped (the campaign can be resumed).
  compare:  python3 experiments/campaign.py compare <base> <name> [<name> ...]
            Mean OF value per instance, better/worse instances and paired Wilcoxon test against <base>.
"""
import os, sys, glob, shutil, hashlib, subprocess, statistics as st
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "experiments", "results")

def coord_file(inst):
    b = os.path.basename(inst)
    if b.startswith("TRT"): return f"data/TRT00X/{b[:6]}-coord.txt"
    if b.startswith("CORTm"): return "data/CORTm/CORTm-coord.txt"
    if b.startswith("CORT"): return "data/CORT/CORT-coord.txt"
    return "data/Equidistantes/equidist-coord.txt"

def parse_seeds(s):
    if "-" in s:
        a, b = s.split("-"); return list(range(int(a), int(b)+1))
    return [int(x) for x in s.split(",")]

def run(name, inst_file, seeds, jobs, args, save_fm=False, save_plan=False):
    d = os.path.join(RES, name); os.makedirs(d, exist_ok=True)
    exe = os.path.join(d, "AS")
    if not os.path.exists(exe):
        shutil.copy(os.path.join(ROOT, "AS"), exe)
        commit = subprocess.run(["git", "-C", ROOT, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", ROOT, "status", "--porcelain", "src"], capture_output=True, text=True).stdout.strip()
        md5 = hashlib.md5(open(exe, "rb").read()).hexdigest()
        with open(os.path.join(d, "version.txt"), "w") as f:
            f.write(f"commit {commit}{' (+ uncommitted changes in src)' if dirty else ''}\nmd5 {md5}\nargs {' '.join(args)}\n")
    insts = [l.strip() for l in open(inst_file) if l.strip()]
    tasks = []
    for inst in insts:
        for s in seeds:
            out = os.path.join(d, f"{os.path.basename(inst)[:-4]}-s{s}.conv")
            if os.path.exists(out) and open(out).read().count("\n") > 0 and done(out): continue
            tasks.append((inst, s, out))
    def one(t):
        inst, s, out = t
        # "{inst}" in an argument is replaced by the instance name (e.g. a per-instance --initial-plan file)
        cmd = [exe, f"--file-dep={inst}", f"--file-coord={coord_file(inst)}", f"--seed={s}",
               f"--output-file={out}.tmp"] + [a.replace("{inst}", os.path.basename(inst)[:-4]) for a in args]
        if save_fm: cmd.append(f"--output-fm={out[:-5]}.fm")
        if save_plan: cmd.append(f"--output-plan={out[:-5]}.plan")
        r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
        if r.returncode == 0: os.replace(out+".tmp", out)
        else: print("ERROR", inst, s, r.stderr[-300:])
    print(f"{name}: {len(tasks)} runs ({len(insts)} instances x {len(seeds)} seeds, {len(insts)*len(seeds)-len(tasks)} already done)")
    with ThreadPoolExecutor(jobs) as ex: list(ex.map(one, tasks))

def done(path):
    # the final line (best plan) has no neighborhood field
    last = open(path).read().strip().split("\n")[-1].split(";")
    return last[-1] == ""

def load(name):
    """instance -> list of (OF value, final line fields, time)"""
    res = {}
    for f in glob.glob(os.path.join(RES, name, "*.conv")):
        inst = os.path.basename(f).rsplit("-s", 1)[0]
        v = open(f).read().strip().split("\n")[-1].split(";")[:-1]
        res.setdefault(inst, []).append(v)
    return res

def of_value(v, of_index):
    # fields: evals; time; criteria of OF...; evaluators...  -> OF is evaluator of_index
    return float(v[of_index])

def compare(base, names, col):
    from scipy.stats import wilcoxon
    B = load(base)
    # mean over instances of the median per instance (robust to a failed run); #nonadm: runs with OF > 0
    print(f"{'campaign':32s} {'mean':>8s} {'median':>8s} {'#nonadm':>7s} {'better':>6s} {'worse':>6s} {'p':>8s} {'time':>6s}")
    bm = {i: st.mean(float(v[col]) for v in vs) for i, vs in B.items()}
    bt = st.mean(float(v[1]) for vs in B.values() for v in vs)
    bmed = {i: st.median(float(v[col]) for v in vs) for i, vs in B.items()}
    bna = sum(float(v[col]) > 0 for vs in B.values() for v in vs)
    print(f"{base:32s} {st.mean(bm.values()):8.4f} {st.mean(bmed.values()):8.4f} {bna:7d} {'':>6s} {'':>6s} {'':>8s} {bt:6.1f}")
    for n in names:
        R = load(n); common = sorted(set(R) & set(bm))
        nm = {i: st.mean(float(v[col]) for v in R[i]) for i in common}
        nmed = {i: st.median(float(v[col]) for v in R[i]) for i in common}
        na = sum(float(v[col]) > 0 for i in common for v in R[i])
        # paired comparison on the per-instance medians
        a = [bmed[i] for i in common]; b = [nmed[i] for i in common]
        p = wilcoxon(b, a).pvalue if any(x != y for x, y in zip(a, b)) else 1.0
        t = st.mean(float(v[1]) for i in common for v in R[i])
        print(f"{n:32s} {st.mean(nm[i] for i in common):8.4f} {st.mean(b):8.4f} {na:7d} {sum(y<x for x,y in zip(a,b)):6d} {sum(y>x for x,y in zip(a,b)):6d} {p:8.2g} {t:6.1f}")

if __name__ == "__main__":
    if sys.argv[1] == "run":
        rest = sys.argv[2:]; i = rest.index("--"); opts, args = rest[:i], rest[i+1:]
        jobs = os.cpu_count()
        save_fm = "--fm" in opts; save_plan = "--plan" in opts; opts = [o for o in opts if o not in ("--fm", "--plan")]
        if "-j" in opts: jobs = int(opts[opts.index("-j")+1]); opts = [o for k,o in enumerate(opts) if o!="-j" and (k==0 or opts[k-1]!="-j")]
        run(opts[0], opts[1], parse_seeds(opts[2]), jobs, args, save_fm, save_plan)
    elif sys.argv[1] == "compare":
        # column of the OF value in the final line: --col (default 7: gs_oar with two GS evaluators)
        a = sys.argv[2:]; col = 7
        if "--col" in a: col = int(a[a.index("--col")+1]); a = [x for k,x in enumerate(a) if x!="--col" and (k==0 or a[k-1]!="--col")]
        compare(a[0], a[1:], col)
