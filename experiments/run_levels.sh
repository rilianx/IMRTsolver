#!/bin/bash
# Complexity curve of the proposed method: at most L levels (segments) per station, L = 3, 4, 6, 7 (L = 5 is v3_full_*),
# the same FMO (TV, 10% sample, level LP) with FMO_LEVELS=L and the GS ILS with --max-apertures=L, one seed (the
# dispersion over seeds is ~0.002); plans saved (--plan) for plan_stats.py. Results: results/fmo_lev<L>, results/lev<L>_{cerr,trt}.
cd "$(dirname "$0")/.."
E="--evals=eval_functions/hd/gs_ils_ptv_0.5.txt,eval_functions/hd/gs_oar_ptv_0.5.txt"
C="--maxeval=50000 --of=1 --sf=0 --min-delta=1e-5 --perturbation-size=4"
ILS="--targeted --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
R=experiments/results; SC=eval_functions/hd/gs_oar_ptv_0.5.txt
FMO="--scores $SC --sample 0.1 --tv 3e-5 --level-lp --sample-min 3000"
for L in ${LEVELS:-3 4 6 7}; do
  for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
    n=${s%%:*}; f=${s#*:}
    FMO_LEVELS=$L python3 experiments/fmo_baseline.py $f $R/fmo_lev$L -j 4 $FMO
    python3 experiments/campaign.py run lev${L}_$n $f 1 -j 4 --plan -- $C $ILS $E --max-apertures=$L "--initial-plan=$R/fmo_lev$L/{inst}.plan"
  done
done
rm -rf output
echo levels done
