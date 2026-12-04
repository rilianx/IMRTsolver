#!/bin/bash
# Restarts with fast FMO (10% voxel sample), same ILS budget (50 000 evaluations), ILS seed 1, CERR 14 + TRT test 50:
#  A: 1 FMO (sample seed 0) + ILS 50 000                      (= seed 1 of curves0.1_fmo_*)
#  B: 4 FMO (sample seeds 0-3) + ILS 12 500 each, keep the best    (rs_b{k}_*)
#  C: 4 FMO + ILS 2 500 each, continue the best with ILS 40 000   (rs_c1{k}_*, rs_c2_*)
cd "$(dirname "$0")/.."
E="--evals=eval_functions/hd/gs_ils_ptv_0.5.txt,eval_functions/hd/gs_oar_ptv_0.5.txt"
P="$E --of=1 --sf=0 --targeted --min-delta=1e-5 --perturbation-size=4 --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
R=experiments/results
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  for k in 1 2 3; do
    python3 experiments/fmo_baseline.py ${s#*:} $R/fmo_s0.1_r$k -j 4 --scores eval_functions/hd/gs_oar_ptv_0.5.txt --sample 0.1 --sample-seed $k
  done
done
dir() { if [ $1 = 0 ]; then echo $R/fmo_s0.1; else echo $R/fmo_s0.1_r$1; fi; }
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  n=${s%%:*}; f=${s#*:}
  for k in 0 1 2 3; do
    D=$(dir $k)
    python3 experiments/campaign.py run rs_b${k}_$n $f 1 -j 4 -- --maxeval=12500 $P "--initial-plan=$D/{inst}.plan"
    mkdir -p $R/rs_plans$k
    python3 experiments/campaign.py run rs_c1${k}_$n $f 1 -j 4 -- --maxeval=2500 $P "--initial-plan=$D/{inst}.plan" "--output-plan=$R/rs_plans$k/{inst}.plan"
  done
  python3 experiments/restart_select.py $n $f
  python3 experiments/campaign.py run rs_c2_$n $f 1 -j 4 -- --maxeval=40000 $P "--initial-plan=$R/rs_best/{inst}.plan"
done
rm -rf output
echo restarts done
