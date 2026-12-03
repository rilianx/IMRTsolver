#!/bin/bash
# FMO + ILS on fixed angles (0-70-140-210-280; CORT 0-72-144-216-288) vs on the angles of BAO (phase 1 of the two-phase
# scheme, config $1, e.g. two50: its ph1two50_* runs). FMO (fmo_baseline.py, LP + deliverable rounding) then chained short
# ILS from the rounded plan with $2 evaluations (default 100k).
cd "$(dirname "$0")/.."
. experiments/bao_args.sh
D=experiments/results/bao_pilot; F=experiments/results/bao_fmo; mkdir -p $F
GSC="${GS/$E/$ECORT}"; PH=${1:-two50}; BUD=${2:-100000}
P6="CERR TRT001 TRT002 TRT003 TRT004 TRT005"
inst() { python3 experiments/bao_data.py instance $1 $(echo $2 | tr ',' ' '); }
# instances: fixed angles, and BAO angles of each seed
: > $F/inst_trt.txt; : > $F/inst_cort.txt
for p in $P6 CORTP; do
  L=$F/inst_trt.txt; [ $p = CORTP ] && L=$F/inst_cort.txt
  A=0,70,140,210,280; [ $p = CORTP ] && A=0,72,144,216,288
  inst $p $A >> $L
  for s in 1 2; do
    inst $p $(python3 -c "import json;print(','.join(map(str,json.load(open('$D/ph1${PH}_${p}_s$s.json'))['angles'])))") >> $L
  done
done
sort -u -o $F/inst_trt.txt $F/inst_trt.txt; sort -u -o $F/inst_cort.txt $F/inst_cort.txt
python3 experiments/fmo_baseline.py $F/inst_trt.txt $F -j 2 --scores eval_functions/hd/gs_oar_ptv_0.5.txt
python3 experiments/fmo_baseline.py $F/inst_cort.txt $F -j 2 --scores eval_functions/cort/gs_oar_cortp.txt
for s in 1 2; do
  for p in $P6 CORTP; do
    G="$GS"; [ $p = CORTP ] && G="$GSC"
    A=0,70,140,210,280; [ $p = CORTP ] && A=0,72,144,216,288
    B=$(python3 -c "import json;print(','.join(map(str,json.load(open('$D/ph1${PH}_${p}_s$s.json'))['angles'])))")
    for c in "fixed:$A" "bao:$B"; do
      a=${c#*:}; o=$F/${c%%:*}_${p}_s$s.json; [ -f $o ] && continue
      plan=$F/$(basename $(inst $p $a) .txt).plan
      python3 experiments/bao_search.py $p $o --seed $s --budget $BUD --fixed --start $a --init-plan $plan -- $G > ${o%.json}.log 2>&1
    done
  done
done
