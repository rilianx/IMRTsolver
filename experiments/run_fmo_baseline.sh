#!/bin/bash
# Convex baseline (FMO + deliverable rounding) and the GS+HD ILS warm-started from it (CERR 14, TRT test 50; 3 seeds)
cd "$(dirname "$0")/.."
D=experiments/results/fmo
python3 experiments/fmo_baseline.py experiments/cerr14.txt $D -j 4
python3 experiments/fmo_baseline.py experiments/trt_test50.txt $D -j 4
HD="--evals=eval_functions/hd/gs_ils_rDhighA15_0.5.txt,eval_functions/hd/gs_oar_rDhighA15_0.5.txt"
GS="--maxeval=10000 $HD --of=1 --sf=0 --targeted --min-delta=1e-5 --perturbation-size=4 --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  python3 experiments/campaign.py run fmo_ils_${s%%:*} ${s#*:} 1-3 -j 4 --fm -- $GS "--initial-plan=$D/{inst}.plan"
done
rm -rf output
