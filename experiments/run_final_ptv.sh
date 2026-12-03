#!/bin/bash
# Final method: FMO + GS ILS with GS+HD+PTV (rectum @Dhigh15 <= 75, PTV @Dhigh2 <= 81.32 w=0.5; chosen on the bank,
# run_ptv_sweep.sh), on CERR 14 and TRT test 50 (3 seeds), plus the GS ILS from a uniform plan with the same objective.
cd "$(dirname "$0")/.."
E="--evals=eval_functions/hd/gs_ils_ptv_0.5.txt,eval_functions/hd/gs_oar_ptv_0.5.txt"
GS="--maxeval=10000 --of=1 --sf=0 --targeted --min-delta=1e-5 --perturbation-size=4 --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5 $E"
D=experiments/results/fmo_ptv
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  python3 experiments/fmo_baseline.py ${s#*:} $D -j 4 --scores eval_functions/hd/gs_oar_ptv_0.5.txt
  python3 experiments/campaign.py run fmo_ils_ptv_${s%%:*} ${s#*:} 1-3 -j 4 --fm -- $GS "--initial-plan=$D/{inst}.plan"
  python3 experiments/campaign.py run uni_ils_ptv_${s%%:*} ${s#*:} 1-3 -j 4 --fm -- $GS
done
rm -rf output
