#!/bin/bash
# CORT on matRad's own dose engine (experiments/cort/matrad/export_dij.m + build_cort_matrad.py -> data/CORTm), so that
# the proposed method and z are compared with the real matRad plans (matrad_cort.m: FMO, Xia sequencing, DAO) on the
# same dose influence matrix. Same settings as run_cort.sh (GS v1) and run_cort2.sh (GS v2), 10 seeds each.
cd "$(dirname "$0")/.."
export FMO_SKIP=1
R=experiments/results
I=experiments/cort/cortm.txt
for v in "" 2; do
  E="--evals=eval_functions/cort/gs_ils_cort$v.txt,eval_functions/cort/gs_oar_cort$v.txt"
  python3 experiments/fmo_baseline.py $I $R/fmo_cortm$v -j 1 --scores eval_functions/cort/gs_oar_cort$v.txt --sample 0.1 --tv 3e-5 --level-lp --sample-min 3000
  G="--maxeval=50000 $E --w=1,1,1,1,1 --zmin=0,0,0,0,0 --zmax=0,0,0,0,0 --of=1 --sf=0 --min-delta=1e-5 --perturbation-size=4 --targeted --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
  python3 experiments/campaign.py run v3_cortm$v $I 1-10 -j 4 --fm --plan -- $G "--initial-plan=$R/fmo_cortm$v/{inst}.plan"
  Z="--maxeval=50000 $E --of=1 --sf=2 --min-delta=1e-5 --perturbation-size=5 --pr-neigh=0.1849,1.0 --w=1,1,18.4473,1,1 --zmin=0,0,68.4649,0,0 --zmax=60.8012,40.3533,71.3129,30,20 --targeted"
  python3 experiments/campaign.py run z2_cortm$v $I 1-10 -j 4 --fm --plan -- $Z
done
rm -rf output
echo cortm done
