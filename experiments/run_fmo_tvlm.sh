#!/bin/bash
# FMO with total variation (lambda 3e-5), 10% voxel sample raised to at least 6000 voxels (--sample-min), and level LP in the rounding (--level-lp), then GS ILS
# 50 000 evaluations, CERR 14 and TRT test 50 with 3 seeds (compare with curves0.1tvl_fmo_*: small instances get a larger fraction).
cd "$(dirname "$0")/.."
E="--evals=eval_functions/hd/gs_ils_ptv_0.5.txt,eval_functions/hd/gs_oar_ptv_0.5.txt"
GS="--maxeval=50000 $E --of=1 --sf=0 --targeted --min-delta=1e-5 --perturbation-size=4 --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
R=experiments/results; SC=eval_functions/hd/gs_oar_ptv_0.5.txt
for F in 0.1; do
  for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
    python3 experiments/fmo_baseline.py ${s#*:} $R/fmo_tvlm_s$F -j 4 --scores $SC --sample $F --tv 3e-5 --level-lp --sample-min 6000
    python3 experiments/campaign.py run curves${F}tvlm_fmo_${s%%:*} ${s#*:} 1-3 -j 4 -- $GS "--initial-plan=$R/fmo_tvlm_s$F/{inst}.plan"
  done
done
rm -rf output
echo tvlm done
