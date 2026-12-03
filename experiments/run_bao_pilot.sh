#!/bin/bash
# BAO pilot: 6 patients from the 0-70-140-210-280 set, 200k evaluations, fixed angles vs BAO (perturbing 1 or 2 beams)
cd "$(dirname "$0")/.."
. experiments/bao_args.sh
D=experiments/results/bao_pilot; mkdir -p $D
for s in 1 2; do
for p in CERR TRT001 TRT002 TRT003 TRT004 TRT005; do
  for c in "fixed:--fixed" "p1:--pert-beams 1" "p2:--pert-beams 2"; do
    o=$D/${c%%:*}_${p}_s$s.json; [ -f $o ] && continue
    python3 experiments/bao_search.py $p $o --seed $s --budget 200000 ${c#*:} -- $GS > ${o%.json}.log 2>&1
  done
done
done
