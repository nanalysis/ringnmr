#!/bin/sh
for s in 1 2 3 4 5 6 7 8 9; do
  echo "=== seed $s ==="
  /private/tmp/claude-501/s/085758198646/scratchpad/run_route1.sh $s || echo "SEED $s FAILED"
done
echo ALLDONE
