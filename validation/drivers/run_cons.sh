#!/bin/sh
S=/private/tmp/claude-501/s/085758198646/scratchpad
# 1. the conservative cell at 10 seeds on the 80-residue design (has 5)
for s in 5 6 7 8 9; do
  $S/run_str.sh p80 $s 16.0 1.0 pL16S10 > $S/pL16S10_s${s}.log 2>&1 \
    && echo "pL16S10 seed $s ok" || echo "pL16S10 seed $s FAILED"
done
# 2. does the conservative cell hold on GCN4?  lambda 16, stringency 1.0, 10 seeds
for s in 0 1 2 3 4 5 6 7 8 9; do
  $S/run_str.sh gcn4 $s 16.0 1.0 gL16S10 > $S/gL16S10_s${s}.log 2>&1 \
    && echo "gL16S10 seed $s ok" || echo "gL16S10 seed $s FAILED"
done
echo CONSDONE
