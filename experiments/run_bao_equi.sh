#!/bin/bash
# baseline: best equidistant set with the BAO budget (200k evaluations split among the equidistant sets)
cd "$(dirname "$0")/.."
. experiments/bao_args.sh
D=experiments/results/bao_pilot; GSC="${GS/$E/$ECORT}"
for s in 1 2; do
  for p in CERR TRT001 TRT002 TRT003 TRT004 TRT005 CORTP; do
    o=$D/equi_${p}_s$s.json; [ -f $o ] && continue
    A="$GS"; [ $p = CORTP ] && A="$GSC"
    python3 experiments/bao_equi.py $p $o --seed $s -j 2 -- $A
  done
done
