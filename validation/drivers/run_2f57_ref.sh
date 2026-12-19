#!/bin/sh
# Two-field (500+700) AICc + bagging reference arm. Flags copied verbatim from
# run_route1.sh, which produced pars115r1 on the parent 3-field design --
# only the data file differs, so the comparison isolates field count.
# usage: run_2field_ref.sh <seed> <outname>
set -e
SEED=$1
OUTNAME=${2:-f57ref}
RC=/private/tmp/claude-501/s/085758198646/scratchpad/ringcmd-lambdaopt
BASE=/Users/brucejohnson/Development/nanalysis/sandbox/mffit
ROOT=$BASE/sim_500_700_2field
PY=/opt/homebrew/Caskroom/miniforge/base/envs/npmatplot/bin/python

DATA=$ROOT/trial_relax_n1_s${SEED}.csv
PROJ=$ROOT/trial_relax_n1_s${SEED}/${OUTNAME}
RES=$PROJ/results
mkdir -p "$RES"

COMMON="-tauM 10.0 -fitTauM -r2Limit 0.0 -tauMFraction 0.35 \
-bootstrapMode bayesian -nReplicates 100 -useMedian -j0Mode independent"

$RC fit "$DATA" "$RES" $COMMON -method conventional
$RC fit "$DATA" "$RES" $COMMON -method bagging

cd "$BASE"
$PY src/protein_result.py --simfile "$ROOT/trial_truth.csv" \
    --dir "$PROJ" --data-dir "$RES"
