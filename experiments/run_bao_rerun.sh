#!/bin/bash
# fresh run (uniform plan, same scheme and budget as fixed: 200k evaluations) on the best angles found by BAO (p2)
cd "$(dirname "$0")/.."
. experiments/bao_args.sh
D=experiments/results/bao_pilot; GSC="${GS/$E/$ECORT}"
for s in 1 2; do
  for p in CERR TRT001 TRT002 TRT003 TRT004 TRT005 CORTP; do
    o=$D/rerun_${p}_s$s.json; [ -f $o ] && continue
    A=$(python3 -c "import json;print(','.join(map(str,json.load(open('$D/p2_${p}_s$s.json'))['angles'])))")
    G="$GS"; [ $p = CORTP ] && G="$GSC"
    python3 experiments/bao_search.py $p $o --seed $s --budget 200000 --fixed --start $A -- $G > ${o%.json}.log 2>&1
  done
done
