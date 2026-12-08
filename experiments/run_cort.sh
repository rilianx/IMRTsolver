#!/bin/bash
# Public CORT prostate case (experiments/cort/build_cort.py -> data/CORT): 5 structures (bladder, rectum, PTV_68,
# femoral heads, body), GS eval_functions/cort/gs_*_cort.txt (criteria of the main GS scaled by 68/76 + femoral
# heads and body). Proposed method (FMO v3 + GS ILS, 50k) vs z with the retuned parameters (run_z_retuned.sh)
# scaled by 68/76 (femoral heads and body: w=1, zmax = the GS normalizers 30 and 20 Gy), 10 seeds, with doses and plans.
cd "$(dirname "$0")/.."
export FMO_SKIP=1
R=experiments/results
I=experiments/cort/cort.txt
E="--evals=eval_functions/cort/gs_ils_cort.txt,eval_functions/cort/gs_oar_cort.txt"
python3 experiments/fmo_baseline.py $I $R/fmo_cort -j 1 --scores eval_functions/cort/gs_oar_cort.txt --sample 0.1 --tv 3e-5 --level-lp --sample-min 3000
G="--maxeval=50000 $E --w=1,1,1,1,1 --zmin=0,0,0,0,0 --zmax=0,0,0,0,0 --of=1 --sf=0 --min-delta=1e-5 --perturbation-size=4 --targeted --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
python3 experiments/campaign.py run v3_cort $I 1-10 -j 4 --fm --plan -- $G "--initial-plan=$R/fmo_cort/{inst}.plan"
Z="--maxeval=50000 $E --of=1 --sf=2 --min-delta=1e-5 --perturbation-size=5 --pr-neigh=0.1849,1.0 --w=1,1,18.4473,1,1 --zmin=0,0,68.4649,0,0 --zmax=60.8012,40.3533,71.3129,30,20 --targeted"
python3 experiments/campaign.py run z2_cort $I 1-10 -j 4 --fm --plan -- $Z
rm -rf output
echo cort done
