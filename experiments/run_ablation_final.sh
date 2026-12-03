#!/bin/bash
# Ablation of the final method (FMO + GS ILS, GS+HD+PTV) on the test sets (CERR 14, TRT test 50, 3 seeds, 10 000 evaluations).
# Reused campaigns: fmo_ils_ptv_* (full), uni_ils_ptv_* (- FMO start), fmo_ptv (- ILS: rounded FMO),
# fmo_ils_* (- PTV hot-spot criterion: FMO + ILS with GS+HD).
cd "$(dirname "$0")/.."
E="--evals=eval_functions/hd/gs_ils_ptv_0.5.txt,eval_functions/hd/gs_oar_ptv_0.5.txt"
NOAT="--evals=eval_functions/hd/gs_ils_ptv_0.5_noat.txt,eval_functions/hd/gs_oar_ptv_0.5_noat.txt"
C="--maxeval=10000 --of=1 --sf=0 --min-delta=1e-5 --perturbation-size=4 --initial-plan=experiments/results/fmo_ptv/{inst}.plan"
FULL="$C --targeted --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
for set in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  n=${set%%:*}; f=${set#*:}
  run(){ python3 experiments/campaign.py run ablf_${1}_$n $f 1-3 -j 4 --fm -- "${@:2}"; }
  run noat     $FULL $NOAT                                                                              # - '@'
  run noswap   $C --targeted --neighborhoods=aperture,intensity --pr-neigh=0.2268,1.0 --climb-after=0.5 $E  # - swap
  run norescue $C --targeted --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 $E  # - rescue
  run notarget $C --neighborhoods=aperture,intensity --pr-neigh=0.2268,1.0 $E                           # - gradient guidance (and swap, rescue)
done
rm -rf output
