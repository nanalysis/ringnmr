#!/bin/sh
# Arm B both-live ladder, one cell: one rung, one seed, one arm.
# lambda 8 and 16 at stringency 1.0, against AICc and bagging on the same data.
# usage: run_ladder.sh <rung> <seed> <arm>   arm = l8 | l16 | ref | bag
set -e
RUNG=$1; SEED=$2; ARM=$3
RC=/Users/brucejohnson/Development/nanalysis/ringnmr-lambdaopt/validation/drivers/ringcmd-lambdaopt
BASE=/Users/brucejohnson/Development/nanalysis/sandbox/mffit
PY=/opt/homebrew/Caskroom/miniforge/base/envs/npmatplot/bin/python
ROOT=$BASE/sim_ladder/$RUNG
DATA=$ROOT/trial_relax_n1_s${SEED}.csv
PROJ=$ROOT/trial_relax_n1_s${SEED}/${ARM}
RES=$PROJ/results
mkdir -p "$RES"
COMMON="-tauM 8.0 -fitTauM -r2Limit 0.0 -tauMFraction 0.35 -bootstrapMode bayesian
        -nReplicates 100 -useMedian -j0Mode independent"
case $ARM in
  l8)  $RC fit "$DATA" "$RES" $COMMON -method regularization -lambdaScale 8.0  -stringency 1.0 -complexityMode hybrid ;;
  l16) $RC fit "$DATA" "$RES" $COMMON -method regularization -lambdaScale 16.0 -stringency 1.0 -complexityMode hybrid ;;
  ref) $RC fit "$DATA" "$RES" $COMMON -method conventional ;;
  bag) $RC fit "$DATA" "$RES" $COMMON -method bagging ;;
  *) echo "unknown arm $ARM" >&2; exit 2 ;;
esac
cd "$BASE"
$PY src/protein_result.py --simfile "$ROOT/trial_truth.csv" --dir "$PROJ" --data-dir "$RES"
