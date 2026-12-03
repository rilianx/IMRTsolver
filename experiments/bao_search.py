#!/usr/bin/env python3
"""Beam angle optimization (BAO): iterated local search on the beam angles, each angle set evaluated with a short
intensity ILS (the light solver) warm-started from the plan of the current set.

  python3 experiments/bao_search.py <patient> <out.json> [--seed S] [--budget EVALS] [-j N] [--start a1,a2,...]
         [--neval EVALS] [--init-eval EVALS] [--steps 5,10] [--min-sep DEG] [--pert-beams K] [--pert-max DEG]
         [--fixed] [--final F] -- <solver args (objective, ILS parameters)>

Outer ILS on the angles:
- local search: a neighbor moves one beam by +-steps (degrees); neighbors are visited in random order in batches of
  -j parallel solver runs, each batch also has the current set without moves ("stay": the same short ILS on the
  current angles), so a move is accepted only if it beats the extra search of the current angles. The best of the
  batch becomes the current set if it improves the current value (the stay result too, then the angles do not change).
  The local search ends when every neighbor of the current set was tried without improvement (local optimum).
- perturbation: from the best set, --pert-beams beams move by a random multiple of 5 in [10, --pert-max]; local search
  from there; the best set is replaced if the local optimum is better.
- the plan of a moved beam is taken from the old beam: each beamlet gets the intensity of the beamlet of the old angle
  with the nearest beam's-eye-view coordinates (the other stations keep their intensities).
--final F: the last fraction F of the budget continues the short ILS runs on the best angles (no moves).
--fixed: no angle moves (baseline: the same budget of warm-started short ILS runs on the starting angles).
Budget: total solver evaluations (the first ILS on the starting angles has --init-eval evaluations).
"""
import os, sys, json, time, random, argparse, subprocess, tempfile
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bao_data as B

ROOT = B.ROOT

coord_file = B.coord_file

def coords(patient):
    files = dict(l.strip().split(";") for l in open(os.path.join(ROOT, coord_file(patient))) if l.strip())
    return {int(a): np.array([list(map(float, l.split("\t")[1:3])) for l in open(os.path.join(ROOT, f)) if l.strip()])
            for a, f in files.items()}

def circ(a, b):
    d = abs(a - b) % 360; return min(d, 360 - d)

def valid(angles, min_sep, available=B.ANGLES):
    return all(a in available for a in angles) and all(circ(a, b) >= min_sep for i, a in enumerate(angles) for b in angles[i + 1:])

class Search:
    def __init__(self, a, solver_args, tmp):
        self.a, self.args, self.tmp = a, solver_args, tmp
        self.C = coords(a.patient); self.avail = set(B.angles(a.patient)); self.data = B.AngleData(a.patient)
        self.evals = 0; self.runs = 0; self.log = []; self.t0 = time.time()

    def map_plan(self, plan, old, new):
        """plan (dict angle -> intensities) of the angles old, for the angles new (sorted, one beam may differ)"""
        if plan is None: return None
        out, free = {}, [a for a in old if a not in new]
        for a in new:
            if a in plan: out[a] = plan[a]; continue
            src = min(free, key=lambda b: circ(a, b)); free.remove(src)
            d = ((self.C[a][:, None, :] - self.C[src][None, :, :]) ** 2).sum(-1)
            out[a] = plan[src][np.argmin(d, axis=1)]
        return out

    def run(self, angles, plan, neval, seed):
        if self.a.evaluator == "fmo": return self.run_fmo(angles)
        return self.run_ils(angles, plan, neval, seed)

    def timeout(self):
        return self.a.time_budget and time.time() - self.t0 >= self.a.time_budget

    def run_fmo(self, angles):
        """FMO evaluator (literature BAO): LP of fmo_baseline.py (continuous fluences, CVaR coverage) on a fixed random
        subset of at most --fmo-voxels voxels per organ; value = GS of the continuous solution on all the voxels"""
        import lower_bound as LB, fmo_baseline as FM, gscore as G
        mats = LB.load(B.instance(self.a.patient, angles, self.data))
        if not hasattr(self, "rows"):
            r = np.random.RandomState(self.a.seed)
            self.rows = [np.sort(r.choice(M.shape[0], min(M.shape[0], self.a.fmo_voxels), replace=False))
                         for M in mats]
            self.scores = G.load_scores(self.a.fmo_scores)[1]
        x, status = FM.solve_fmo(self.scores, [M[rw] for M, rw in zip(mats, self.rows)], self.a.fmo_time)
        v = G.gs_relu(self.scores, [M @ x for M in mats])[0]
        self.evals += 1; self.runs += 1
        return v, None

    def run_ils(self, angles, plan, neval, seed):
        """short ILS on the angles from the plan (None: uniform intensity); returns (value, plan)"""
        inst = B.instance(self.a.patient, angles, self.data)
        tag = f"{'-'.join(map(str, angles))}_{seed}"
        pin, pout = os.path.join(self.tmp, tag + ".in"), os.path.join(self.tmp, tag + ".out")
        cmd = [os.path.join(ROOT, "AS"), f"--file-dep={inst}", f"--file-coord={coord_file(self.a.patient)}",
               f"--seed={seed}", f"--maxeval={neval}", f"--output-plan={pout}"] + self.args
        if plan is not None:
            with open(pin, "w") as f:
                for a in angles: f.write(" ".join(str(int(v)) for v in plan[a]) + "\n")
            cmd.append(f"--initial-plan={pin}")
        r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
        if r.returncode != 0: raise RuntimeError(r.stderr[-500:])
        v = float(r.stdout.strip().split("\n")[-1].split(":")[-1])
        P = [np.array(l.split(), dtype=int) for l in open(pout)]
        for f in (pin, pout):
            if os.path.exists(f): os.remove(f)
        self.evals += neval; self.runs += 1
        return v, dict(zip(angles, P))

    def batch(self, cands, plan, cur_angles):
        """evaluate the candidate angle sets (warm start from plan) in parallel; returns [(value, angles, plan)]"""
        seeds = [self.rng.randrange(1, 2 ** 30) for _ in cands]
        with ThreadPoolExecutor(self.a.j) as ex:
            res = list(ex.map(lambda t: self.run(t[0], self.map_plan(plan, cur_angles, t[0]), self.a.neval, t[1]),
                              zip(cands, seeds)))
        return [(v, c, p) for (v, p), c in zip(res, cands)]

    def record(self, kind, angles, value):
        self.log.append(dict(evals=self.evals, time=time.time() - self.t0, kind=kind, angles=list(angles), value=value))
        print(f"{self.evals:7d} {time.time() - self.t0:6.0f}s {kind:6s} {'-'.join(map(str, angles)):24s} {value:.5f}",
              flush=True)

    def neighbors(self, angles):
        out = []
        for i in range(len(angles)):
            for s in self.a.steps:
                for d in (-s, s):
                    n = sorted(angles[:i] + [(angles[i] + d) % 360] + angles[i + 1:])
                    if valid(n, self.a.min_sep, self.avail): out.append(n)
        return out

    def local_search(self, angles, value, plan):
        """first improvement (at batch level) with the stay candidate in every batch"""
        tried = set()
        while self.evals < self.a.budget and not self.timeout():
            nb = [n for n in self.neighbors(angles) if tuple(n) not in tried] if not self.a.fixed else []
            if not nb and not self.a.fixed: break
            self.rng.shuffle(nb)
            if self.a.evaluator == "fmo": cands = nb[:self.a.j]        # deterministic: no stay candidate
            else: cands = [angles] + nb[:self.a.j - 1] if not self.a.fixed else [angles] * self.a.j
            tried.update(tuple(c) for c in (cands if self.a.evaluator == 'fmo' else cands[1:]))
            res = self.batch(cands, plan, angles)
            v, c, p = min(res, key=lambda t: t[0])
            if v < value:
                moved = c != angles
                angles, value, plan = c, v, p
                if moved: tried = set()
                self.record("move" if moved else "stay", angles, value)
        return angles, value, plan

    def perturb(self, angles):
        for _ in range(1000):
            n = list(angles)
            for i in self.rng.sample(range(len(n)), self.a.pert_beams):
                n[i] = (n[i] + self.rng.choice([-1, 1]) * 5 * self.rng.randint(2, self.a.pert_max // 5)) % 360
            n = sorted(n)
            if valid(n, self.a.min_sep, self.avail) and len(set(n)) == len(n): return n
        return angles

    def solve(self):
        self.rng = random.Random(self.a.seed)
        angles = sorted(self.a.start)
        plan0 = None
        if self.a.init_plan:                                   # e.g. a rounded FMO plan (fmo_baseline.py)
            plan0 = dict(zip(angles, [np.array(l.split(), dtype=int) for l in open(self.a.init_plan) if l.strip()]))
        value, plan = self.run(angles, plan0, self.a.init_eval, self.a.seed)
        self.record("init", angles, value)
        best = (angles, value, plan)
        budget = self.a.budget
        self.a.budget = int(budget * (1 - self.a.final))      # angle search budget
        angles, value, plan = self.local_search(angles, value, plan)
        if value < best[1]: best = (angles, value, plan)
        while self.evals < self.a.budget and not self.a.fixed and not self.timeout():
            pa = self.perturb(best[0])
            v, p = self.run(pa, self.map_plan_multi(best[2], best[0], pa), self.a.neval, self.rng.randrange(1, 2 ** 30))
            self.record("pert", pa, v)
            angles, value, plan = self.local_search(pa, v, p)
            if value < best[1]:
                best = (angles, value, plan); self.record("best", angles, value)
        if self.evals < budget:                                # final intensification of the best angles
            self.a.budget, self.a.fixed = budget, True
            best = self.local_search(*best)
        return best

    def map_plan_multi(self, plan, old, new):
        """like map_plan for several moved beams: each new angle takes the nearest unused old angle"""
        if plan is None: return None
        out, free = {}, list(old)
        for a in new:
            if a in plan: out[a] = plan[a]; free.remove(a)
        for a in new:
            if a in out: continue
            src = min(free, key=lambda b: circ(a, b)); free.remove(src)
            d = ((self.C[a][:, None, :] - self.C[src][None, :, :]) ** 2).sum(-1)
            out[a] = plan[src][np.argmin(d, axis=1)]
        return out

if __name__ == "__main__":
    argv = sys.argv[1:]; solver = []
    if "--" in argv: k = argv.index("--"); argv, solver = argv[:k], argv[k + 1:]
    ap = argparse.ArgumentParser()
    ap.add_argument("patient"); ap.add_argument("out")
    ap.add_argument("--seed", type=int, default=1); ap.add_argument("-j", type=int, default=4)
    ap.add_argument("--budget", type=int, default=100000); ap.add_argument("--neval", type=int, default=1500)
    ap.add_argument("--init-eval", type=int, default=10000)
    ap.add_argument("--start", default="0,70,140,210,280")
    ap.add_argument("--steps", default="5,10"); ap.add_argument("--min-sep", type=int, default=20)
    ap.add_argument("--pert-beams", type=int, default=2); ap.add_argument("--pert-max", type=int, default=30)
    ap.add_argument("--fixed", action="store_true")
    ap.add_argument("--evaluator", default="ils", choices=["ils", "fmo"],
                    help="evaluation of an angle set: warm-started short ILS (ils) or FMO (fmo; --budget counts FMOs)")
    ap.add_argument("--fmo-voxels", type=int, default=2000); ap.add_argument("--fmo-time", type=float, default=600)
    ap.add_argument("--fmo-scores", default=os.path.join(ROOT, "eval_functions/hd/gs_oar_ptv_0.5.txt"))
    ap.add_argument("--time-budget", type=float, default=0, help="seconds (0: no limit)")
    ap.add_argument("--init-plan", help="initial plan of the first ILS (--initial-plan of the solver; angles of --start, sorted)")
    ap.add_argument("--final", type=float, default=0.0, help="fraction of the budget for the final intensification")
    a = ap.parse_args(argv)
    a.start = [int(x) for x in a.start.split(",")]; a.steps = [int(x) for x in a.steps.split(",")]
    with tempfile.TemporaryDirectory() as tmp:
        S = Search(a, solver, tmp)
        angles, value, plan = S.solve()
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    json.dump(dict(patient=a.patient, seed=a.seed, args=vars(a), solver=solver, angles=angles, value=value,
                   evals=S.evals, runs=S.runs, time=time.time() - S.t0, log=S.log,
                   plan={str(k): v.tolist() for k, v in plan.items()} if plan else None), open(a.out, "w"))
    print("## best", "-".join(map(str, angles)), value, f"evals {S.evals} time {time.time() - S.t0:.0f}s")
