#!/bin/bash
# Segments and MU (reviewer): reruns z2, v3_fm and v3d50 (same arguments and seeds; the solver is deterministic,
# the conv files must match those of the original campaigns) saving the final plan (--plan), for plan_stats.py.
cd "$(dirname "$0")/.."
R=experiments/results
E="--evals=eval_functions/hd/gs_ils_ptv_0.5.txt,eval_functions/hd/gs_oar_ptv_0.5.txt"
Z="--maxeval=50000 $E --of=1 --sf=2 --min-delta=1e-5 --perturbation-size=5 --pr-neigh=0.1849,1.0 --w=1,1,18.4473 --zmin=0,0,76.5196 --zmax=67.9543,45.1007,79.7026 --targeted"
G="--maxeval=50000 --of=1 --sf=0 --min-delta=1e-5 --perturbation-size=4 --targeted --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
E50="--evals=eval_functions/hd/gs_ils_ptv_0.5_d50.txt,eval_functions/hd/gs_oar_ptv_0.5_d50.txt"
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  ds=${s%%:*}; f=${s#*:}
  python3 experiments/campaign.py run plans_z2_$ds $f 1-3 -j 4 --plan -- $Z
  python3 experiments/campaign.py run plans_v3_$ds $f 1-3 -j 4 --plan -- $G $E "--initial-plan=$R/fmo_v3/{inst}.plan"
  python3 experiments/campaign.py run plans_v3d50_$ds $f 1-3 -j 4 --plan -- $G $E50 "--initial-plan=$R/fmo_v3_d50/{inst}.plan"
done
rm -rf output
echo plans done
