#!/bin/bash
# Final method v3 with the dose files (--fm) for the clinical indicators and DVH (CERR 14, TRT test 50, 3 seeds, 50k).
cd "$(dirname "$0")/.."
E="--evals=eval_functions/hd/gs_ils_ptv_0.5.txt,eval_functions/hd/gs_oar_ptv_0.5.txt"
GS="--maxeval=50000 $E --of=1 --sf=0 --min-delta=1e-5 --perturbation-size=4 --targeted --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  python3 experiments/campaign.py run v3_fm_${s%%:*} ${s#*:} 1-3 -j 4 --fm -- $GS "--initial-plan=experiments/results/fmo_v3/{inst}.plan"
done
rm -rf output
echo v3fm done
