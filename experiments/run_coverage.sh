#!/bin/bash
# Coverage-matched variant (reviewer: compare OAR doses at equal PTV coverage): the final method with an extra
# admissibility criterion D50(PTV) >= 76 Gy (ICRU 83 prescribes to the median dose), in the GS of the search, of the
# FMO and of the evaluation (eval_functions/hd/gs_*_ptv_0.5_d50.txt). CERR 14, TRT test 50, 3 seeds, 50k, with doses.
# NOTE: the extra criterion adds a column to the conv files: gs_oar is column 10 (not 9).
cd "$(dirname "$0")/.."
export FMO_SKIP=1
E="--evals=eval_functions/hd/gs_ils_ptv_0.5_d50.txt,eval_functions/hd/gs_oar_ptv_0.5_d50.txt"
GS="--maxeval=50000 $E --of=1 --sf=0 --min-delta=1e-5 --perturbation-size=4 --targeted --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
R=experiments/results
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  python3 experiments/fmo_baseline.py ${s#*:} $R/fmo_v3_d50 -j 4 --scores eval_functions/hd/gs_oar_ptv_0.5_d50.txt --sample 0.1 --tv 3e-5 --level-lp --sample-min 3000
  python3 experiments/campaign.py run v3d50_${s%%:*} ${s#*:} 1-3 -j 4 --fm -- $GS "--initial-plan=$R/fmo_v3_d50/{inst}.plan"
done
rm -rf output
echo coverage done
