#!/bin/sh
for lam in 0.0 4.0 8.0 32.0; do
  tag=g$(echo $lam | cut -d. -f1)
  for s in 0 1 2 3 4 5 6 7 8 9; do
    /private/tmp/claude-501/s/085758198646/scratchpad/run_gcn4_lam.sh $s $lam $tag \
      > /private/tmp/claude-501/s/085758198646/scratchpad/gcn4_${tag}_s${s}.log 2>&1 \
      && echo "$tag seed $s ok" || echo "$tag seed $s FAILED"
  done
done
echo LAMDONE
