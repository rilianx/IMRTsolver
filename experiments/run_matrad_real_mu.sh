#!/bin/bash
# Real matRad (objectives R61, 5 Xia levels) with a monitor-unit penalty in the DAO: lambda * sum of the aperture
# weights, lambda = MATRAD_MUPEN * f0 / MU0 at the start of the DAO (patch experiments/matrad_real/mu_penalty.patch,
# applied to the matRad clone: git -C $MATRAD apply mu_penalty.patch). Results: results/matrad_realrmu<tag>_*.
#   MATRAD=<matRad dir> WORK=<scratch> PENS="0.3:03 1:1 3:3" $0
cd "$(dirname "$0")/.."
R61="0.0054,0.0055,22.6236,17.7679,75.6233,19.0429,78.3912"
for pt in ${PENS:-0.1:01 0.3:03 1:1 3:3}; do
  pen=${pt%%:*}; tag=${pt#*:}
  for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
    ds=${s%%:*}; L=${s#*:}; out=$WORK/out_mu$tag; mkdir -p $out
    for i in $(cat $L); do echo $WORK/in/$(basename $i .txt).mat; done | split -n r/4 - $WORK/chunk_${ds}_mu${tag}_
    for c in $WORK/chunk_${ds}_mu${tag}_*; do
      MATRAD_MUPEN=$pen MATRAD_OBJ=$R61 octave-cli --no-gui -q experiments/matrad_real/matrad_generic.m $MATRAD $out $(cat $c) > $c.log 2>&1 &
    done
    wait
    python3 experiments/matrad_real/eval_real.py $L $out $ds-rmu$tag
  done
done
echo mu done
