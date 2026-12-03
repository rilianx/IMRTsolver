#!/bin/bash
# Final GS configuration and irace-tuned z configuration, saving the dose of every voxel (clinical indicators, DVH)
cd "$(dirname "$0")/.."
C="--maxeval=10000 --evals=eval_functions/gs_ils76.txt,eval_functions/gs_oar76.txt --of=1"
GS="$C --sf=0 --targeted --min-delta=1e-5 --perturbation-size=4 --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
F="$C --sf=2 --min-delta=1e-5 --pr-neigh=0.2755,1.0 --perturbation-size=3 --w=1,1,8.0863 --zmin=0,0,76.9043 --zmax=65.7403,62.7076,77.3807"
python3 experiments/campaign.py run fm_gs_cerr experiments/cerr14.txt 1-3 -j 4 --fm -- $GS
python3 experiments/campaign.py run fm_f_cerr experiments/cerr14.txt 1-3 -j 4 --fm -- $F
python3 experiments/campaign.py run fm_gs_trt experiments/trt_test50.txt 1-2 -j 4 --fm -- $GS
python3 experiments/campaign.py run fm_f_trt experiments/trt_test50.txt 1-2 -j 4 --fm -- $F
rm -rf output
# GS + high-dose rectum criterion (chosen on the training bank, experiments/run_hd_sweep.sh)
HD="--evals=eval_functions/hd/gs_ils_rDhighA15_0.5.txt,eval_functions/hd/gs_oar_rDhighA15_0.5.txt"
python3 experiments/campaign.py run fm_gshd_cerr experiments/cerr14.txt 1-3 -j 4 --fm -- $GS $HD
python3 experiments/campaign.py run fm_gshd_trt experiments/trt_test50.txt 1-2 -j 4 --fm -- $GS $HD
rm -rf output
