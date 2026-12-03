#!/bin/bash
# BAO v2: perturbing 2 beams with a final intensification (30% of the budget), 200k evaluations; CORT prostate
cd "$(dirname "$0")/.."
. experiments/bao_args.sh
D=experiments/results/bao_pilot
GSC="${GS/$E/$ECORT}"
for s in 1 2; do
for p in CERR TRT001 TRT002 TRT003 TRT004 TRT005; do
  o=$D/p2f_${p}_s$s.json; [ -f $o ] || python3 experiments/bao_search.py $p $o --seed $s --budget 200000 --pert-beams 2 --final 0.3 -- $GS > ${o%.json}.log 2>&1
done
for c in "fixed:--fixed" "p2:--pert-beams 2" "p2f:--pert-beams 2 --final 0.3"; do
  o=$D/${c%%:*}_CORTP_s$s.json; [ -f $o ] || python3 experiments/bao_search.py CORTP $o --seed $s --budget 200000 --start 0,72,144,216,288 --steps 4,10 ${c#*:} -- $GSC > ${o%.json}.log 2>&1
done
done
