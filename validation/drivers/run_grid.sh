#!/bin/sh
# lambda x stringency surface, 80-residue design, 5 seeds for the map.
# lambda = 0 is excluded: at lambda 0 this build routes the fit to the
# '2sf Control' column and leaves Regularization degenerate, so it is not
# a comparable point on a lambda axis.
S=/private/tmp/claude-501/s/085758198646/scratchpad
for lam in 2.0 4.0 16.0; do
  L=$(echo $lam | cut -d. -f1)
  for pair in "0.25 025" "0.5 05" "1.0 10" "2.0 20"; do
    set -- $pair; str=$1; st=$2
    tag="pL${L}S${st}"
    for s in 0 1 2 3 4; do
      $S/run_str.sh p80 $s $lam $str $tag > $S/${tag}_s${s}.log 2>&1 \
        && echo "$tag seed $s ok" || echo "$tag seed $s FAILED"
    done
  done
done
echo GRIDDONE
