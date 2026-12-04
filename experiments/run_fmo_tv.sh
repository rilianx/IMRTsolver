#!/bin/bash
# FMO 25% voxel sample with total variation penalty along the rows (--tv), then GS ILS 50 000 evaluations.
# 1) lambda calibrated on the TRT bank (20 instances, 2 seeds): 3e-5, 1e-4, 3e-4 (best mean final GS);
# 2) test: CERR 14 and TRT test 50 with 3 seeds (compare with curves0.25_fmo_*).
cd "$(dirname "$0")/.."
E="--evals=eval_functions/hd/gs_ils_ptv_0.5.txt,eval_functions/hd/gs_oar_ptv_0.5.txt"
GS="--maxeval=50000 $E --of=1 --sf=0 --targeted --min-delta=1e-5 --perturbation-size=4 --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
R=experiments/results; SC=eval_functions/hd/gs_oar_ptv_0.5.txt
for L in 3e-5 1e-4 3e-4; do
  python3 experiments/fmo_baseline.py experiments/bank_trt20.txt $R/fmo_tv${L}_bank -j 4 --scores $SC --sample 0.25 --tv $L
  python3 experiments/campaign.py run tv${L}_bank experiments/bank_trt20.txt 1-2 -j 4 -- $GS "--initial-plan=$R/fmo_tv${L}_bank/{inst}.plan"
done
L=$(python3 - <<'PY'
import glob, statistics as st
best = {}
for L in ("3e-5", "1e-4", "3e-4"):
    v = [float(open(f).read().strip().split("\n")[-1].split(";")[9]) for f in glob.glob(f"experiments/results/tv{L}_bank/*.conv")]
    best[L] = st.mean(v); print(L, round(best[L], 5), file=__import__("sys").stderr)
print(min(best, key=best.get))
PY
)
echo "lambda elegido: $L"
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  python3 experiments/fmo_baseline.py ${s#*:} $R/fmo_tv_s0.25 -j 4 --scores $SC --sample 0.25 --tv $L
done
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  python3 experiments/campaign.py run curves0.25tv_fmo_${s%%:*} ${s#*:} 1-3 -j 4 -- $GS "--initial-plan=$R/fmo_tv_s0.25/{inst}.plan"
done
rm -rf output
echo tv done
