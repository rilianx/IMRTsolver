#!/bin/bash
# matRad-style comparator (matrad_baseline.py) with the irace elite (experiments/irace/scenario-m.txt, configuration 58,
# same training bank and budget of experiments as z), on the test sets, with doses.
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
P="--wb 0.0056 --wr 0.0171 --tb 11.1524 --tr 19.656 --dref 75.7051 --whot 0.1277 --dhot 74.4201"
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  python3 experiments/matrad_baseline.py ${s#*:} experiments/results/matrad_${s%%:*} -j 4 --fm $P
done
echo matrad done
