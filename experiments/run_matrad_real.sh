#!/bin/bash
# Real matRad (Octave 8.4 + IPOPT, master 008bfd7) on the CERR and TRT test sets, on our dose matrices
# (matrad_real/export_instance.py + matrad_generic.m): FMO -> Xia sequencing (5 levels) -> DAO. Two objective sets:
# matRad's prostate defaults scaled to 76 Gy (matrad_real_*), and the irace elite of the matRad-style comparator
# with segment weight optimization (P59, matrad_realt_*), and the elite of irace tuning the real matRad itself
# (scenario-r, R61, matrad_realr_*). ONLY=<tag> runs one objective set. Evaluation: matrad_real/eval_real.py.
#   MATRAD=<matRad dir> WORK=<scratch dir> experiments/run_matrad_real.sh
cd "$(dirname "$0")/.."
R61="0.0054,0.0055,22.6236,17.7679,75.6233,19.0429,78.3912"  # irace scenario r on the real matRad (DAO)
P59="0.0018,0.0228,23.2846,12.7359,75.5377,30.1152,79.3367"
for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
  ds=${s%%:*}; L=${s#*:}
  [ -z "$ONLY" ] && python3 experiments/matrad_real/export_instance.py $L $WORK/in
  for v in def:"" tuned:$P59 irace:$R61; do
    [ -n "$ONLY" ] && [ "$ONLY" != "${v%%:*}" ] && continue
    tag=${v%%:*}; mkdir -p $WORK/out_$tag
    files=$(for i in $(cat $L); do echo $WORK/in/$(basename $i .txt).mat; done)
    echo $files | tr ' ' '\n' | split -n r/4 - $WORK/chunk_${ds}_${tag}_
    for c in $WORK/chunk_${ds}_${tag}_*; do
      MATRAD_OBJ=${v#*:} octave-cli --no-gui -q experiments/matrad_real/matrad_generic.m $MATRAD $WORK/out_$tag $(cat $c) > $c.log 2>&1 &
    done
    wait
    python3 experiments/matrad_real/eval_real.py $L $WORK/out_$tag $ds$([ $tag != def ] && echo -$tag)
  done
done
echo matrad_real done
