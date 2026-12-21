#!/bin/sh
# stringency sweep at lambda 8, pair 79, stringency 0.1 and 0.25, ten seeds
S=/private/tmp/claude-501/s/085758198646/scratchpad
B=/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_700_900_2field
for sv in "0.1 01" "0.25 025"; do
  set -- $sv; str=$1; n=$2
  tag="f79L8S${n}"
  for s in 0 1 2 3 4 5 6 7 8 9; do
    if [ -d "$B/trial_relax_n1_s${s}/${tag}/fitpars" ]; then
      echo "$tag s$s already done"; continue
    fi
    $S/run_2fsweep.sh 79 $s 8.0 $str $tag > $S/${tag}_s${s}.log 2>&1 \
      && echo "$tag seed $s ok" || echo "$tag seed $s FAILED"
  done
done
echo "STRDONE f79_01_025"
