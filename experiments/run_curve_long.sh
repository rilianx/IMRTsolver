#!/bin/bash
# Long uniform GS ILS (400 000 evaluations) to compare with FMO + ILS at equal total CPU time (FMO ≈ 160-340 s).
# CERR 14 with 3 seeds, TRT test 50 with 1 seed. Same parameters as run_curve_final.sh.
cd "$(dirname "$0")/.."
E="--evals=eval_functions/hd/gs_ils_ptv_0.5.txt,eval_functions/hd/gs_oar_ptv_0.5.txt"
C="--maxeval=400000 $E --of=1"
GS="$C --sf=0 --targeted --min-delta=1e-5 --perturbation-size=4 --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
python3 experiments/campaign.py run curvel_uni_cerr experiments/cerr14.txt 1-3 -j 4 -- $GS
python3 experiments/campaign.py run curvel_uni_trt experiments/trt_test50.txt 1 -j 4 -- $GS
rm -rf output
echo long done
