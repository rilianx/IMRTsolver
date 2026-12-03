#!/bin/bash
# Ablation of GS+HD on the test sets (CERR 14 x 3 seeds, TRT test 50 x 3 seeds, 10 000 evaluations).
# All campaigns record the GS+HD objective (gs_oar = column 8), except "nohd" (column 7, evaluated with indicators).
cd "$(dirname "$0")/.."
HD="--evals=eval_functions/hd/gs_ils_rDhighA15_0.5.txt,eval_functions/hd/gs_oar_rDhighA15_0.5.txt"
NOAT="--evals=eval_functions/hd/gs_ils_rDhigh15_0.5.txt,eval_functions/hd/gs_oar_rDhigh15_0.5.txt"
NOHD="--evals=eval_functions/gs_ils76.txt,eval_functions/gs_oar76.txt"
C="--maxeval=10000 --of=1 --sf=0 --min-delta=1e-5 --perturbation-size=4"
FULL="$C --targeted --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
for set in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  n=${set%%:*}; f=${set#*:}
  run(){ python3 experiments/campaign.py run abl_${1}_$n $f 1-3 -j 4 --fm -- "${@:2}"; }
  run full    $FULL $HD                                                                      # GS+HD
  run full2   $FULL $HD                                                                      # GS+HD, climb only before the first admissible plan
  run noat    $FULL $NOAT                                                                    # - '@' (high-dose term always counted)
  run noswap  $C --targeted --neighborhoods=aperture,intensity --pr-neigh=0.2268,1.0 --climb-after=0.5 $HD   # - swap
  run norescue $C --targeted --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 $HD  # - rescue
  run notarget $C --neighborhoods=aperture,intensity --pr-neigh=0.2268,1.0 $HD               # - gradient guidance (and swap, rescue)
  run nohd    $FULL $NOHD                                                                    # - high-dose criterion (GS)
done
rm -rf output
