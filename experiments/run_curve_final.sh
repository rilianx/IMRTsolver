#!/bin/bash
# Quality-time curves of the final method (GS+HD+PTV) on CERR 14 and TRT test 50 (3 seeds, 50 000 evaluations):
# z (irace, searches with F), GS ILS from a uniform plan, and FMO + GS ILS (the FMO CPU time, single thread, is
# added to the curve: curve.py --offset). All campaigns record the final GS (gs_oar).
cd "$(dirname "$0")/.."
E="--evals=eval_functions/hd/gs_ils_ptv_0.5.txt,eval_functions/hd/gs_oar_ptv_0.5.txt"
C="--maxeval=50000 $E --of=1"
GS="$C --sf=0 --targeted --min-delta=1e-5 --perturbation-size=4 --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
F="$C --sf=2 --min-delta=1e-5 --pr-neigh=0.2755,1.0 --perturbation-size=3 --w=1,1,8.0863 --zmin=0,0,76.9043 --zmax=65.7403,62.7076,77.3807"
D=experiments/results/fmo_ptv_cpu
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  python3 experiments/fmo_baseline.py ${s#*:} $D -j 4 --scores eval_functions/hd/gs_oar_ptv_0.5.txt
done
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  n=${s%%:*}; f=${s#*:}
  python3 experiments/campaign.py run curvef_fmo_$n $f 1-3 -j 4 -- $GS "--initial-plan=$D/{inst}.plan"
  python3 experiments/campaign.py run curvef_uni_$n $f 1-3 -j 4 -- $GS
  python3 experiments/campaign.py run curvef_z_$n $f 1-3 -j 4 -- $F
done
rm -rf output
