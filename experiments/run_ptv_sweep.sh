#!/bin/bash
# PTV hot-spot criterion (@Dhigh 2 of the PTV <= 81.32 Gy, weight w) with FMO + GS ILS, on the training bank (20 TRT x 2 seeds)
cd "$(dirname "$0")/.."
B=experiments/bank_trt20.txt
GS="--maxeval=10000 --of=1 --sf=0 --targeted --min-delta=1e-5 --perturbation-size=4 --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
run(){  # name, gs_ils file, gs_oar file
  D=experiments/results/fmo_$1
  python3 experiments/fmo_baseline.py $B $D -j 4 --scores $3
  python3 experiments/campaign.py run fmo_ils_$1 $B 1-2 -j 4 --fm -- $GS --evals=$2,$3 "--initial-plan=$D/{inst}.plan"
}
run bank_hd eval_functions/hd/gs_ils_rDhighA15_0.5.txt eval_functions/hd/gs_oar_rDhighA15_0.5.txt
for w in 0.5 0.25 1.0; do run bank_ptv$w eval_functions/hd/gs_ils_ptv_$w.txt eval_functions/hd/gs_oar_ptv_$w.txt; done
rm -rf output
