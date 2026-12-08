#!/bin/bash
# Complexity-matched real matRad: the irace elite R61 (irace scenario r) with fewer Xia sequencing levels (3, 4), so
# that the number of apertures and the monitor units approach those of the IBO plans (<=25 segments).
# Results: results/matrad_realr<L>_{fmo,seq,dao}_{cerr,trt}.   MATRAD=<matRad dir> WORK=<scratch> LEVELS="3 4" $0
cd "$(dirname "$0")/.."
R61="0.0054,0.0055,22.6236,17.7679,75.6233,19.0429,78.3912"
for lev in ${LEVELS:-3 4}; do
  for s in cerr:experiments/cerr14.txt trt:experiments/trt_test50.txt; do
    ds=${s%%:*}; L=${s#*:}; out=$WORK/out_r$lev; mkdir -p $out
    for i in $(cat $L); do echo $WORK/in/$(basename $i .txt).mat; done | split -n r/4 - $WORK/chunk_${ds}_r${lev}_
    for c in $WORK/chunk_${ds}_r${lev}_*; do
      MATRAD_SEQLEVEL=$lev MATRAD_OBJ=$R61 octave-cli --no-gui -q experiments/matrad_real/matrad_generic.m $MATRAD $out $(cat $c) > $c.log 2>&1 &
    done
    wait
    python3 experiments/matrad_real/eval_real.py $L $out $ds-r$lev
  done
done
echo levels done
