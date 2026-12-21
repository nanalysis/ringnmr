#!/bin/sh
# Re-run lambda = 16 with the route-1 error-estimator fixes.
# Settings copied verbatim from the pars115 fit records.
set -e
SEED=$1
OUTNAME=${2:-pars115r1}
RC=/private/tmp/claude-501/s/085758198646/scratchpad/ringcmd-lambdaopt
BASE=/Users/brucejohnson/Development/nanalysis/sandbox/mffit
ROOT=$BASE/sim_500_700_900_n2f
PY=/opt/homebrew/Caskroom/miniforge/base/envs/npmatplot/bin/python

DATA=$ROOT/trial_relax_n1_s${SEED}.csv
PROJ=$ROOT/trial_relax_n1_s${SEED}/${OUTNAME}
RES=$PROJ/results
mkdir -p "$RES"

COMMON="-tauM 10.0 -fitTauM -r2Limit 0.0 -tauMFraction 0.35 \
-bootstrapMode bayesian -nReplicates 100 -useMedian -j0Mode independent"

$RC fit "$DATA" "$RES" $COMMON -method conventional
$RC fit "$DATA" "$RES" $COMMON -method bagging
$RC fit "$DATA" "$RES" $COMMON -method regularization \
   -lambdaScale 16.0 -stringency 2.0 -complexityMode hybrid

cd "$BASE"
$PY src/protein_result.py --simfile "$ROOT/trial_truth.csv" \
    --dir "$PROJ" --data-dir "$RES"
