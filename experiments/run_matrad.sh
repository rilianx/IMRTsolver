#!/bin/bash
# matRad-style comparator (matrad_baseline.py) on the test sets, with doses:
#  matrad_seq_*: sequencing only, irace elite 58 (experiments/irace/scenario-m.txt);
#  matrad_swo_*: sequencing + segment weight optimization, irace elite 59 (scenario-m2.txt).
# Both tuned on the same training bank and with the same budget of experiments (1500) as z.
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
P58="--wb 0.0056 --wr 0.0171 --tb 11.1524 --tr 19.656 --dref 75.7051 --whot 0.1277 --dhot 74.4201"
P59="--wb 0.0018 --wr 0.0228 --tb 23.2846 --tr 12.7359 --dref 75.5377 --whot 30.1152 --dhot 79.3367 --swo 1"
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  python3 experiments/matrad_baseline.py ${s#*:} experiments/results/matrad_seq_${s%%:*} -j 4 --fm $P58
  python3 experiments/matrad_baseline.py ${s#*:} experiments/results/matrad_swo_${s%%:*} -j 4 --fm $P59
done
echo matrad done
