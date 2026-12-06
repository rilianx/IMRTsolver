#!/bin/bash
# Final method v3: FMO with total variation (lambda 3e-5), voxel sample 10% with a floor of N voxels, level LP in the
# rounding, then GS ILS. 1) floor N calibrated on the TRT bank (20 instances, 2 seeds, 50k evaluations): 3000, 6000,
# 10000 (best mean final GS); 2) ablation on the test sets (CERR 14, TRT test 50, 3 seeds, 50k evaluations), one
# component removed at a time (FMO components with 50k evaluations, ILS components with 10k). Reused: curves0.1tvl_fmo_* (- floor), curvef_uni_* (- FMO start), json of the FMO (- ILS).
cd "$(dirname "$0")/.."
export FMO_SKIP=1   # resume: FMOs already computed are kept, campaign.py skips finished runs
E="--evals=eval_functions/hd/gs_ils_ptv_0.5.txt,eval_functions/hd/gs_oar_ptv_0.5.txt"
NOAT="--evals=eval_functions/hd/gs_ils_ptv_0.5_noat.txt,eval_functions/hd/gs_oar_ptv_0.5_noat.txt"
C="--maxeval=50000 --of=1 --sf=0 --min-delta=1e-5 --perturbation-size=4"
C10="${C/--maxeval=50000/--maxeval=10000}"
ILS="--targeted --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5"
R=experiments/results; SC=eval_functions/hd/gs_oar_ptv_0.5.txt; B=experiments/bank_trt20.txt
FMO="--scores $SC --sample 0.1 --tv 3e-5 --level-lp"
for N in 3000 6000 10000; do
  python3 experiments/fmo_baseline.py $B $R/fmo_floor${N}_bank -j 4 $FMO --sample-min $N
  python3 experiments/campaign.py run floor${N}_bank $B 1-2 -j 4 -- $C $ILS $E "--initial-plan=$R/fmo_floor${N}_bank/{inst}.plan"
done
N=$(python3 - <<'PY'
import glob, statistics as st
best = {}
for N in ("3000", "6000", "10000"):
    v = [float(open(f).read().strip().split("\n")[-1].split(";")[9]) for f in glob.glob(f"experiments/results/floor{N}_bank/*.conv")]
    best[N] = st.mean(v); print(N, round(best[N], 5), file=__import__("sys").stderr)
print(min(best, key=best.get))
PY
)
echo "piso elegido: $N"
D=$R/fmo_v3; [ "$N" = 6000 ] && D=$R/fmo_tvlm_s0.1
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  n=${s%%:*}; f=${s#*:}
  run(){ python3 experiments/campaign.py run v3_${1}_$n $f 1-3 -j 4 -- "${@:2}"; }
  [ "$N" != 6000 ] && python3 experiments/fmo_baseline.py $f $D -j 4 $FMO --sample-min $N   # N=6000: curves0.1tvlm_fmo_* is the full method
  python3 experiments/fmo_baseline.py $f $R/fmo_v3_notv -j 4 --scores $SC --sample 0.1 --level-lp --sample-min $N
  python3 experiments/fmo_baseline.py $f $R/fmo_v3_nolp -j 4 --scores $SC --sample 0.1 --tv 3e-5 --sample-min $N
  python3 experiments/fmo_baseline.py $f $R/fmo_v3_nosample -j 4 --scores $SC --tv 3e-5 --level-lp
  [ "$N" != 6000 ] && run full $C $ILS $E "--initial-plan=$D/{inst}.plan"
  run notv     $C $ILS $E "--initial-plan=$R/fmo_v3_notv/{inst}.plan"
  run nolp     $C $ILS $E "--initial-plan=$R/fmo_v3_nolp/{inst}.plan"
  run nosample $C $ILS $E "--initial-plan=$R/fmo_v3_nosample/{inst}.plan"
  run full10k  $C10 $ILS $E "--initial-plan=$D/{inst}.plan"     # ILS components: 10 000 evaluations (as the previous ablation)
  run noat     $C10 $ILS $NOAT "--initial-plan=$D/{inst}.plan"
  run noswap   $C10 --targeted --neighborhoods=aperture,intensity --pr-neigh=0.2268,1.0 --climb-after=0.5 $E "--initial-plan=$D/{inst}.plan"
  run notarget $C10 --neighborhoods=aperture,intensity --pr-neigh=0.2268,1.0 $E "--initial-plan=$D/{inst}.plan"
done
rm -rf output
echo v3 done
