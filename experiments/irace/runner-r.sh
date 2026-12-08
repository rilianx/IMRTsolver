#!/bin/bash
# irace target runner of the real matRad (experiments/matrad_real/matrad_generic.m): FMO -> Xia sequencing -> DAO with
# the objectives wb,wr,tb,tr,dref,whot,dhot of matrad_baseline.py; prints the GS of the admissibility-normalized DAO
# plan (2.0 if matRad fails). Arguments: <configID> <instanceID> <seed> <instance> [param value ...] (deterministic).
# Needs MATRAD (matRad dir) and WORK (scratch dir; exported instances in $WORK/in).
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cid=$1; iid=$2; inst=$4; shift 4
declare -A p; while [ $# -gt 0 ]; do p[$1]=$2; shift 2; done
obj="${p[wb]},${p[wr]},${p[tb]},${p[tr]},${p[dref]},${p[whot]},${p[dhot]}"
name=$(basename "$inst" .txt); out=$WORK/irace/c${cid}_i${iid}; mkdir -p $out
cd "$ROOT"
[ -f $WORK/in/$name.mat ] || { echo "$inst" > $out/l.txt; python3 experiments/matrad_real/export_instance.py $out/l.txt $WORK/in >/dev/null 2>&1; }
OMP_NUM_THREADS=1 MATRAD_OBJ=$obj timeout 600 octave-cli --no-gui -q experiments/matrad_real/matrad_generic.m $MATRAD $out $WORK/in/$name.mat > $out/log 2>&1
if [ -f $out/$name.mat ]; then OMP_NUM_THREADS=1 python3 experiments/matrad_real/eval_real.py --one "$inst" $out/$name.mat | tail -1; else echo 2.0; fi
rm -rf $out
