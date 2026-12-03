#!/bin/bash
# Quality-time curve on the 50 TRT test instances (3 seeds, 50 000 evaluations): GS+HD vs z (irace).
# Both campaigns record the GS+HD objective (column 7 of the convergence file); z searches with F (--sf=2).
cd "$(dirname "$0")/.."
HD="--evals=eval_functions/hd/gs_ils_rDhighA15_0.5.txt,eval_functions/hd/gs_oar_rDhighA15_0.5.txt"
C="--maxeval=50000 $HD --of=1"
GS="$C --sf=0 --targeted --min-delta=1e-5 --perturbation-size=4 --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
F="$C --sf=2 --min-delta=1e-5 --pr-neigh=0.2755,1.0 --perturbation-size=3 --w=1,1,8.0863 --zmin=0,0,76.9043 --zmax=65.7403,62.7076,77.3807"
python3 experiments/campaign.py run curve_trt_f experiments/trt_test50.txt 1-3 -j 4 -- $F
python3 experiments/campaign.py run curve_trt_gshd experiments/trt_test50.txt 1-3 -j 4 -- $GS
rm -rf output
