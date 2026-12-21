#!/bin/sh
S=/private/tmp/claude-501/s/085758198646/scratchpad
# 1. top up lambda=4 / stringency 0.25 to 10 seeds (lambda=8/0.25 already has 10)
for s in 5 6 7 8 9; do
  $S/run_str.sh p80 $s 4.0 0.25 pL4S025 > $S/pL4S025_s${s}.log 2>&1 \
    && echo "pL4S025 seed $s ok" || echo "pL4S025 seed $s FAILED"
done
# 2. extend the stringency axis below 0.25 at the best lambda, 10 seeds
for s in 0 1 2 3 4 5 6 7 8 9; do
  $S/run_str.sh p80 $s 8.0 0.1 p8st01 > $S/p8st01_s${s}.log 2>&1 \
    && echo "p8st01 seed $s ok" || echo "p8st01 seed $s FAILED"
done
echo CONFDONE
