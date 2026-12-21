#!/bin/sh
for s in 1 2 3 4 5 6 7 8 9; do
  echo "=== seed $s ==="
  /private/tmp/claude-501/s/085758198646/scratchpad/run_gcn4.sh $s 16.0 g16 > /private/tmp/claude-501/s/085758198646/scratchpad/gcn4_s${s}.log 2>&1 \
    && echo "seed $s ok" || echo "seed $s FAILED"
done
echo ALLDONE
