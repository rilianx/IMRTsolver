#!/bin/bash
# z retuned with irace on the final GS (experiments/irace/scenario-f2.txt, 50k evaluations; elite configuration 64),
# test: CERR 14, TRT test 50, 3 seeds, 50k evaluations, with doses (indicators).
cd "$(dirname "$0")/.."
E="--evals=eval_functions/hd/gs_ils_ptv_0.5.txt,eval_functions/hd/gs_oar_ptv_0.5.txt"
F="--maxeval=50000 $E --of=1 --sf=2 --min-delta=1e-5 --perturbation-size=5 --pr-neigh=0.1849,1.0 --w=1,1,18.4473 --zmin=0,0,76.5196 --zmax=67.9543,45.1007,79.7026 --targeted"
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  python3 experiments/campaign.py run z2_${s%%:*} ${s#*:} 1-3 -j 4 --fm -- $F
done
rm -rf output
echo z2 done
