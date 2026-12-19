#!/bin/sh
# GCN4 arm: same fit settings as pars115r1, tauM from gcn4params.csv.
set -e
SEED=$1
LAM=${2:-16.0}
OUTNAME=${3:-g16}
RC=/private/tmp/claude-501/s/085758198646/scratchpad/ringcmd-lambdaopt
BASE=/Users/brucejohnson/Development/nanalysis/sandbox/mffit
ROOT=$BASE/gcn4sim
PY=/opt/homebrew/Caskroom/miniforge/base/envs/npmatplot/bin/python

DATA=$ROOT/trial_relax_n1_s${SEED}.csv
PROJ=$ROOT/trial_relax_n1_s${SEED}/${OUTNAME}
RES=$PROJ/results
mkdir -p "$RES"

COMMON="-tauM 17.5 -fitTauM -r2Limit 0.0 -tauMFraction 0.35 \
-bootstrapMode bayesian -nReplicates 100 -useMedian -j0Mode independent"

$RC fit "$DATA" "$RES" $COMMON -method conventional
$RC fit "$DATA" "$RES" $COMMON -method bagging
$RC fit "$DATA" "$RES" $COMMON -method regularization \
   -lambdaScale $LAM -stringency 2.0 -complexityMode hybrid

cd "$BASE"
$PY src/protein_result.py --simfile "$ROOT/trial_truth.csv" \
    --dir "$PROJ" --data-dir "$RES"
