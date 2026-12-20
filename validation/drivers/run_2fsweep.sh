#!/bin/sh
# Lambda sweep on a two-field subset of the 80-residue design.
# Parameterized over the pair, unlike run_2field/run_2f57/run_2f79, which are
# fixed at lambda 8 / stringency 1.0 and had already produced published numbers
# before the sweep existed.
# usage: run_2fsweep.sh <pair: 59|57|79> <seed> <lambda> <stringency> <outname>
set -e
PAIR=$1; SEED=$2; LAM=$3; STR=$4; OUT=$5
RC=/private/tmp/claude-501/s/085758198646/scratchpad/ringcmd-lambdaopt
BASE=/Users/brucejohnson/Development/nanalysis/sandbox/mffit
PY=/opt/homebrew/Caskroom/miniforge/base/envs/npmatplot/bin/python
case "$PAIR" in
  59) ROOT=$BASE/sim_500_900_2field ;;
  57) ROOT=$BASE/sim_500_700_2field ;;
  79) ROOT=$BASE/sim_700_900_2field ;;
  *)  echo "unknown pair: $PAIR (want 59, 57 or 79)" >&2; exit 2 ;;
esac
DATA=$ROOT/trial_relax_n1_s${SEED}.csv
PROJ=$ROOT/trial_relax_n1_s${SEED}/${OUT}
RES=$PROJ/results
mkdir -p "$RES"
$RC fit "$DATA" "$RES" -tauM 10.0 -fitTauM -r2Limit 0.0 -tauMFraction 0.35 \
  -bootstrapMode bayesian -nReplicates 100 -useMedian -j0Mode independent \
  -method regularization -lambdaScale $LAM -stringency $STR -complexityMode hybrid
cd "$BASE"
$PY src/protein_result.py --simfile "$ROOT/trial_truth.csv" --dir "$PROJ" --data-dir "$RES"
