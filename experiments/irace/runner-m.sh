#!/bin/bash
# irace target runner of the matRad-style comparator (experiments/matrad_baseline.py): prints the GS (gs_oar_ptv_0.5)
# of the sequenced and normalized plan. Arguments: <configID> <instanceID> <seed> <instance> [param value ...]
# (the method is deterministic: the seed is ignored)
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
inst=$4; shift 4
args=()
while [ $# -gt 0 ]; do args+=("--$1=$2"); shift 2; done
cd "$ROOT" && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 experiments/matrad_baseline.py --one "$inst" "${args[@]}" ${MATRAD_EXTRA} | tail -1
