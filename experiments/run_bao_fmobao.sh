#!/bin/bash
# competitor: the same angle ILS with an FMO evaluator (LP on 2000 voxels per organ), with the wall time of our BAO (p2)
# and with 600 s; run alone (time budgets). Then FMO + ILS on its angles: experiments/run_bao_fmo.sh fmobao / fmobao600
cd "$(dirname "$0")/.."
. experiments/bao_args.sh
D=experiments/results/bao_pilot; GSC="${GS/$E/$ECORT}"
for s in 1 2; do
  for p in CERR TRT001 TRT002 TRT003 TRT004 TRT005 CORTP; do
    G="$GS"; X="--fmo-scores eval_functions/hd/gs_oar_ptv_0.5.txt"
    [ $p = CORTP ] && G="$GSC" && X="--start 0,72,144,216,288 --steps 4,10 --fmo-scores eval_functions/cort/gs_oar_cortp.txt"
    T=$(python3 -c "import json;print(int(json.load(open('$D/p2_${p}_s$s.json'))['time']))")
    for c in "fmobao:$T" "fmobao600:600"; do
      o=$D/${c%%:*}_${p}_s$s.json; [ -f $o ] && continue
      python3 experiments/bao_search.py $p $o --seed $s --evaluator fmo --budget 1000000 --time-budget ${c#*:} \
        --pert-beams 2 $X -- $G > ${o%.json}.log 2>&1
    done
  done
done
