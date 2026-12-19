#!/bin/sh
S=/private/tmp/claude-501/s/085758198646/scratchpad
for s in 0 1 2 3 4 5 6 7 8 9; do
  $S/run_2f79_ref.sh $s f79ref > $S/f79ref_s${s}.log 2>&1 \
    && echo "f79ref seed $s ok" || echo "f79ref seed $s FAILED"
done
echo F79REFDONE
