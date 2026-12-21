#!/bin/sh
# Stringency sweep, regularization arm only.
# usage: run_str.sh <design: gcn4|p80> <seed> <lambda> <stringency> <outname>
set -e
DESIGN=$1; SEED=$2; LAM=$3; STR=$4; OUT=$5
RC=/private/tmp/claude-501/s/085758198646/scratchpad/ringcmd-lambdaopt
BASE=/Users/brucejohnson/Development/nanalysis/sandbox/mffit
PY=/opt/homebrew/Caskroom/miniforge/base/envs/npmatplot/bin/python
if [ "$DESIGN" = "gcn4" ]; then ROOT=$BASE/gcn4sim; TAUM=17.5
else ROOT=$BASE/sim_500_700_900_n2f; TAUM=10.0; fi
DATA=$ROOT/trial_relax_n1_s${SEED}.csv
PROJ=$ROOT/trial_relax_n1_s${SEED}/${OUT}
RES=$PROJ/results
mkdir -p "$RES"
$RC fit "$DATA" "$RES" -tauM $TAUM -fitTauM -r2Limit 0.0 -tauMFraction 0.35 \
  -bootstrapMode bayesian -nReplicates 100 -useMedian -j0Mode independent \
  -method regularization -lambdaScale $LAM -stringency $STR -complexityMode hybrid
cd "$BASE"
$PY src/protein_result.py --simfile "$ROOT/trial_truth.csv" --dir "$PROJ" --data-dir "$RES"
