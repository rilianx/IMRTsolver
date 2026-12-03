#!/bin/bash
# GS with a high-dose rectum criterion (V75 < 15%  <=>  D15 <= 75 Gy): criterion type (D, Dhigh) and weight,
# on the training bank (20 TRT instances x 2 seeds), saving the doses for the clinical indicators
cd "$(dirname "$0")/.."
GS="--maxeval=10000 --of=1 --sf=0 --targeted --min-delta=1e-5 --perturbation-size=4 --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
F="--maxeval=10000 --evals=eval_functions/gs_ils76.txt,eval_functions/gs_oar76.txt --of=1 --sf=2 --min-delta=1e-5 --pr-neigh=0.2755,1.0 --perturbation-size=3 --w=1,1,8.0863 --zmin=0,0,76.9043 --zmax=65.7403,62.7076,77.3807"
B=experiments/bank_trt20.txt
python3 experiments/campaign.py run hd_f_bank $B 1-2 -j 4 --fm -- $F
python3 experiments/campaign.py run hd_gs_bank $B 1-2 -j 4 --fm -- $GS --evals=eval_functions/gs_ils76.txt,eval_functions/gs_oar76.txt
for t in Dhigh D; do for w in 0.125 0.0625 0.25; do
  python3 experiments/campaign.py run hd_${t}_${w}_bank $B 1-2 -j 4 --fm -- $GS \
    --evals=eval_functions/hd/gs_ils_r${t}15_${w}.txt,eval_functions/hd/gs_oar_r${t}15_${w}.txt
done; done
rm -rf output

# the search function (GS2) stalls below admissibility when the high-dose term opposes the tumor coverage:
# --rescue continues with the objective function (tumor coverage only while non admissible)
for w in 0.125 0.0625 0.25; do
  python3 experiments/campaign.py run hd_Dhigh_${w}_rescue_bank $B 1-2 -j 4 --fm -- $GS --rescue \
    --evals=eval_functions/hd/gs_ils_rDhigh15_${w}.txt,eval_functions/hd/gs_oar_rDhigh15_${w}.txt
done
rm -rf output

# '@': the high-dose criterion counts only once the plan is admissible (also in the search function)
for w in 0.125 0.25 0.5; do
  python3 experiments/campaign.py run hd_DhighA_${w}_bank $B 1-2 -j 4 --fm -- $GS \
    --evals=eval_functions/hd/gs_ils_rDhighA15_${w}.txt,eval_functions/hd/gs_oar_rDhighA15_${w}.txt
done
rm -rf output
python3 experiments/campaign.py run hd_DhighA_1.0_bank $B 1-2 -j 4 --fm -- $GS \
  --evals=eval_functions/hd/gs_ils_rDhighA15_1.0.txt,eval_functions/hd/gs_oar_rDhighA15_1.0.txt
# RTOG 0415 high-dose limits (rectum V75<15%, V70<25%; bladder V80<15%), total weight w split in three
for w in 0.5 1.0; do
  python3 experiments/campaign.py run hd_rtog_${w}_bank $B 1-2 -j 4 --fm -- $GS \
    --evals=eval_functions/hd/gs_ils_rtog_${w}.txt,eval_functions/hd/gs_oar_rtog_${w}.txt
done
rm -rf output
