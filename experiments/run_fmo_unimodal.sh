#!/bin/bash
# FMO 25% voxel sample + second LP with unimodal rows (--unimodal), then GS ILS 50 000 evaluations, 3 seeds
# (compare with curves0.25_fmo_* of run_fmo_sample.sh).
cd "$(dirname "$0")/.."
E="--evals=eval_functions/hd/gs_ils_ptv_0.5.txt,eval_functions/hd/gs_oar_ptv_0.5.txt"
GS="--maxeval=50000 $E --of=1 --sf=0 --targeted --min-delta=1e-5 --perturbation-size=4 --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
D=experiments/results/fmo_s0.25_uni
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  python3 experiments/fmo_baseline.py ${s#*:} $D -j 4 --scores eval_functions/hd/gs_oar_ptv_0.5.txt --sample 0.25 --unimodal
done
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  python3 experiments/campaign.py run curves0.25u_fmo_${s%%:*} ${s#*:} 1-3 -j 4 -- $GS "--initial-plan=$D/{inst}.plan"
done
rm -rf output
echo unimodal done
