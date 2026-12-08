#!/bin/bash
# Start of the ILS from the matRad-style quadratic FMO (matrad_baseline.py, irace elite 58) instead of the CVaR LP:
# same rounding (unimodal rows, 5 levels, scaling, level LP) and the same GS ILS as the final method (run_final_v3.sh),
# CERR 14 + TRT test 50, 3 seeds, 50k.
cd "$(dirname "$0")/.."
export FMO_SKIP=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export FMO_QUAD=0.0056,0.0171,11.1524,19.656,75.7051,0.1277,74.4201
R=experiments/results
E="--evals=eval_functions/hd/gs_ils_ptv_0.5.txt,eval_functions/hd/gs_oar_ptv_0.5.txt"
GS="--maxeval=50000 $E --of=1 --sf=0 --min-delta=1e-5 --perturbation-size=4 --targeted --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  python3 experiments/fmo_baseline.py ${s#*:} $R/fmo_quad -j 4 --scores eval_functions/hd/gs_oar_ptv_0.5.txt --sample 0.1 --level-lp --sample-min 3000
  python3 experiments/campaign.py run quadstart_${s%%:*} ${s#*:} 1-3 -j 4 -- $GS "--initial-plan=$R/fmo_quad/{inst}.plan"
done
rm -rf output
echo quadstart done
