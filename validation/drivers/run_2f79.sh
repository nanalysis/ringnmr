#!/bin/sh
# Two-field (700+900) arm: the 500+900 subset of the 80-residue design, lambda 8,
# stringency 1.0 -- paired cell-for-cell with p8st10 on the parent dataset.
# usage: run_2field.sh <seed> <outname>
set -e
SEED=$1; OUT=$2
RC=/private/tmp/claude-501/s/085758198646/scratchpad/ringcmd-lambdaopt
BASE=/Users/brucejohnson/Development/nanalysis/sandbox/mffit
PY=/opt/homebrew/Caskroom/miniforge/base/envs/npmatplot/bin/python
ROOT=$BASE/sim_700_900_2field
DATA=$ROOT/trial_relax_n1_s${SEED}.csv
PROJ=$ROOT/trial_relax_n1_s${SEED}/${OUT}
RES=$PROJ/results
mkdir -p "$RES"
$RC fit "$DATA" "$RES" -tauM 10.0 -fitTauM -r2Limit 0.0 -tauMFraction 0.35 \
  -bootstrapMode bayesian -nReplicates 100 -useMedian -j0Mode independent \
  -method regularization -lambdaScale 8.0 -stringency 1.0 -complexityMode hybrid
cd "$BASE"
$PY src/protein_result.py --simfile "$ROOT/trial_truth.csv" --dir "$PROJ" --data-dir "$RES"
