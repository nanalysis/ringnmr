#!/bin/sh
# lambda sweep, pair 57, lambda 4.0 and 16.0 at stringency 1.0, ten seeds
S=/private/tmp/claude-501/s/085758198646/scratchpad
B=/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_500_700_2field
for lv in "4.0 4" "16.0 16"; do
  set -- $lv; lam=$1; n=$2
  tag="f57L${n}S10"
  for s in 0 1 2 3 4 5 6 7 8 9; do
    if [ -d "$B/trial_relax_n1_s${s}/${tag}/fitpars" ]; then
      echo "$tag s$s already done"; continue
    fi
    $S/run_2fsweep.sh 57 $s $lam 1.0 $tag > $S/${tag}_s${s}.log 2>&1 \
      && echo "$tag seed $s ok" || echo "$tag seed $s FAILED"
  done
done
echo "SWEEPDONE f57_4_16"
