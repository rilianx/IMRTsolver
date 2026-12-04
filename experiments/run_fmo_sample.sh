#!/bin/bash
# FMO on a random sample of voxels (fraction F of each structure; rounding and evaluation with all voxels),
# then GS ILS from the plan (50 000 evaluations, 3 seeds), as curvef_fmo_* of run_curve_final.sh (full FMO).
cd "$(dirname "$0")/.."
E="--evals=eval_functions/hd/gs_ils_ptv_0.5.txt,eval_functions/hd/gs_oar_ptv_0.5.txt"
C="--maxeval=50000 $E --of=1"
GS="$C --sf=0 --targeted --min-delta=1e-5 --perturbation-size=4 --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
for F in 0.1 0.05 0.25; do
  D=experiments/results/fmo_s$F
  for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
    python3 experiments/fmo_baseline.py ${s#*:} $D -j 4 --scores eval_functions/hd/gs_oar_ptv_0.5.txt --sample $F
  done
  for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
    python3 experiments/campaign.py run curves${F}_fmo_${s%%:*} ${s#*:} 1-3 -j 4 -- $GS "--initial-plan=$D/{inst}.plan"
  done
done
rm -rf output
echo sample done
