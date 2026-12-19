#!/bin/sh
S=/private/tmp/claude-501/s/085758198646/scratchpad
# 80-residue design: 0.25/0.5/1.0 plus a 2.0 baseline on the current build
for pair in "0.25 p8st025" "0.5 p8st05" "1.0 p8st10" "2.0 p8st20"; do
  set -- $pair; str=$1; tag=$2
  for s in 0 1 2 3 4 5 6 7 8 9; do
    [ -d /Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_500_700_900_n2f/trial_relax_n1_s${s}/${tag}/fitpars ] && { echo "$tag s$s already done"; continue; }
    $S/run_str.sh p80 $s 8.0 $str $tag > $S/${tag}_s${s}.log 2>&1 \
      && echo "$tag seed $s ok" || echo "$tag seed $s FAILED"
  done
done
# GCN4 design: 0.25/0.5/1.0 (stringency 2.0 already exists as g8)
for pair in "0.25 g8st025" "0.5 g8st05" "1.0 g8st10"; do
  set -- $pair; str=$1; tag=$2
  for s in 0 1 2 3 4 5 6 7 8 9; do
    $S/run_str.sh gcn4 $s 8.0 $str $tag > $S/${tag}_s${s}.log 2>&1 \
      && echo "$tag seed $s ok" || echo "$tag seed $s FAILED"
  done
done
echo STRDONE
