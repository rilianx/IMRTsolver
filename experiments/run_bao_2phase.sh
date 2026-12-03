#!/bin/bash
# two phases, 200k evaluations in total: BAO (perturbing 2 beams) with B1 evaluations, then a fresh run (uniform plan,
# chained short ILS as fixed) on the best angles with 200k - B1
cd "$(dirname "$0")/.."
. experiments/bao_args.sh
D=experiments/results/bao_pilot; GSC="${GS/$E/$ECORT}"
for s in 1 2; do
  for b1 in 50000 100000; do
    for p in CERR TRT001 TRT002 TRT003 TRT004 TRT005 CORTP; do
      c=two$((b1/1000)); o1=$D/ph1${c}_${p}_s$s.json; o=$D/${c}_${p}_s$s.json; [ -f $o ] && continue
      G="$GS"; X=""; [ $p = CORTP ] && G="$GSC" && X="--start 0,72,144,216,288 --steps 4,10"
      [ -f $o1 ] || python3 experiments/bao_search.py $p $o1 --seed $s --budget $b1 --pert-beams 2 $X -- $G > ${o1%.json}.log 2>&1
      A=$(python3 -c "import json;print(','.join(map(str,json.load(open('$o1'))['angles'])))")
      python3 experiments/bao_search.py $p $o --seed $s --budget $((200000-b1)) --fixed --start $A -- $G > ${o%.json}.log 2>&1
    done
  done
done
