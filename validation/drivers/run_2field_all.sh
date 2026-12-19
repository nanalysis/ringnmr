#!/bin/sh
S=/private/tmp/claude-501/s/085758198646/scratchpad
for s in 0 1 2 3 4 5 6 7 8 9; do
  $S/run_2field.sh $s f2L8S10 > $S/f2L8S10_s${s}.log 2>&1 \
    && echo "f2L8S10 seed $s ok" || echo "f2L8S10 seed $s FAILED"
done
echo TWOFIELDDONE
