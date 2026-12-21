#!/bin/sh
# ---------------------------------------------------------------------------
# Arm B both-live ladder -- portable driver.
#
#   5 rungs x 7 seeds x 4 arms = 140 fit cells.
#   Rungs differ only in --model-mix; lambda 8 and 16 at stringency 1.0, against
#   AICc and bagging on the same data.
#
# Usage:
#   ./run_ladder_cluster.sh check                 preflight: tools and deps
#   ./run_ladder_cluster.sh gen                   generate the 5 rungs, verify
#   ./run_ladder_cluster.sh list                  print the 140 cells, one per line
#   ./run_ladder_cluster.sh fit [JOBS]            run every unfinished cell
#   ./run_ladder_cluster.sh cell <rung> <seed> <arm>   run exactly one cell
#
# For a scheduler, use 'list' + 'cell':
#   ./run_ladder_cluster.sh list > cells.txt      # then one array task per line
#   read rung seed arm <<< "$(sed -n ${SLURM_ARRAY_TASK_ID}p cells.txt)"
#   ./run_ladder_cluster.sh cell "$rung" "$seed" "$arm"
#
# Every mode is resumable: a cell whose fitpars/tau_f.txt exists is skipped.
# ---------------------------------------------------------------------------
set -e

# absolute path to this script, so 'fit' can re-invoke it from any cwd
SELF=$(cd "$(dirname "$0")" && pwd)/$(basename "$0")

# ----- configure these four ------------------------------------------------
MFFIT=${MFFIT:-$HOME/mffit}                      # holds gen_model_free.py and src/
RINGDIST=${RINGDIST:-$HOME/ringnmr-1.41}         # holds ringnmr-1.41.jar and lib/
PY=${PY:-python3}                                # needs numpy and matplotlib
JAVA=${JAVA:-java}
# ---------------------------------------------------------------------------

OUT=${OUT:-$MFFIT/sim_ladder}
JVM_MX=${JVM_MX:-2048m}
TAUM=8.0

# rung:model-mix:parameter-seed -- the mix is the ONLY thing that differs.
# Percentages are the realized both-live fraction, not the model-6 weight:
# a model-6 residue counts only where both modes clear TAU_MIN_PS and WEIGHT_MIN.
RUNGS="bl15|1:0.30,2:0.30,5:0.25,6:0.15|21|11.5
bl25|1:0.25,2:0.25,5:0.25,6:0.25|22|16.0
bl50|1:0.20,2:0.15,5:0.15,6:0.50|23|36.5
bl75|1:0.10,2:0.10,5:0.05,6:0.75|24|53.0
bl90|1:0.04,2:0.03,5:0.03,6:0.90|25|72.0"

SEEDS="0 1 2 3 4 5 6"
ARMS="l8 l16 ref bag"

ringcmd () {
  # The dist's own ringcmd script uses [[ -v ]], which some /bin/sh cannot parse.
  "$JAVA" -Djava.awt.headless=true -mx"$JVM_MX" \
    -cp "$RINGDIST/ringnmr-1.41.jar:$RINGDIST/lib/Manifest.jar" \
    org.comdnmr.datasets.RingCmd "$@"
}

cmd_check () {
  fail=0
  command -v "$JAVA" >/dev/null 2>&1 || { echo "MISSING: java ($JAVA)"; fail=1; }
  command -v "$PY"   >/dev/null 2>&1 || { echo "MISSING: python ($PY)"; fail=1; }
  [ -f "$RINGDIST/ringnmr-1.41.jar" ] || { echo "MISSING: $RINGDIST/ringnmr-1.41.jar"; fail=1; }
  [ -f "$RINGDIST/lib/Manifest.jar" ] || { echo "MISSING: $RINGDIST/lib/Manifest.jar"; fail=1; }
  [ -f "$MFFIT/gen_model_free.py" ]   || { echo "MISSING: $MFFIT/gen_model_free.py"; fail=1; }
  [ -f "$MFFIT/src/protein_result.py" ] || { echo "MISSING: $MFFIT/src/protein_result.py"; fail=1; }
  if command -v "$PY" >/dev/null 2>&1; then
    "$PY" -c 'import numpy, matplotlib' 2>/dev/null || { echo "MISSING: numpy and/or matplotlib in $PY"; fail=1; }
  fi
  [ "$fail" -eq 0 ] && echo "preflight OK" || { echo; echo "Fix the above, or set MFFIT / RINGDIST / PY / JAVA."; exit 1; }
}

cmd_gen () {
  mkdir -p "$OUT"
  echo "$RUNGS" | while IFS='|' read -r rung mix pseed want; do
    if [ -f "$OUT/$rung/trial_truth.csv" ]; then
      echo "$rung already generated, skipping"
      continue
    fi
    mkdir -p "$OUT/$rung"
    ( cd "$MFFIT" && "$PY" gen_model_free.py --out "$OUT/$rung/trial" --suite mixed \
        --sampling stratified --n-residues 200 --model-mix "$mix" \
        --tau-m 8 --d-ratio 1.2 --csa -172 --fields 500 700 900 \
        --amp-f 0.0026 0.12 --amp-s 0.002 0.50 --ratio-f 0.0008 0.012 \
        --ratio-s 0.03 0.40 --noise-model intensities --snr 100 --noise 1 \
        --replicates 7 --crlb-frac 1.0 --seed "$pseed" ) > "$OUT/$rung/gen.log" 2>&1
    echo "$rung generated (expect ${want}% both-live)"
  done
  cmd_verify
}

cmd_verify () {
  echo
  echo "Realized both-live fractions -- these must match, or the rungs are not"
  echo "the ones the write-up describes:"
  MFFIT="$MFFIT" OUT="$OUT" RUNGS="$RUNGS" "$PY" - <<'INNER'
import csv, os, sys
sys.path.insert(0, os.environ["MFFIT"]); sys.argv = [sys.argv[0]]
import mf_figures as M
out = os.environ["OUT"]
bad = False
print(f"  {'rung':6}{'n':>5}{'both-live':>11}{'expected':>11}")
for line in os.environ["RUNGS"].strip().splitlines():
    f = line.split("|"); rung, want = f[0], float(f[-1])
    path = os.path.join(out, rung, "trial_truth.csv")
    if not os.path.exists(path):
        print(f"  {rung:6}{'--':>5}{'not generated':>11}"); bad = True; continue
    T = [(float(r["Sf2"]), float(r["Ss2"]), float(r["Tau_f"])*1000.0,
          float(r["Tau_s"]), float(r["TauM"])) for r in csv.DictReader(open(path))]
    nb = sum(1 for a in T if {c for _,_,_,c in M.internal_motions(*a)} >= {"f","s"})
    pct = 100.0*nb/len(T)
    ok = abs(pct - want) < 0.75
    bad = bad or not ok
    print(f"  {rung:6}{len(T):>5}{pct:>10.1f}%{want:>10.1f}%" + ("" if ok else "   <-- MISMATCH"))
if bad:
    print("\n  A mismatch means a different numpy RNG or generator version. Copy")
    print("  sim_ladder across from the original machine (11 MB) instead of")
    print("  regenerating, or the ladder is not comparable with the write-up.")
    raise SystemExit(1)
print("\n  all rungs match")
INNER
}

cmd_list () {
  echo "$RUNGS" | while IFS='|' read -r rung _ _ _; do
    for s in $SEEDS; do for a in $ARMS; do echo "$rung $s $a"; done; done
  done
}

cmd_cell () {
  rung=$1; seed=$2; arm=$3
  [ -n "$rung" ] && [ -n "$seed" ] && [ -n "$arm" ] || { echo "usage: $0 cell <rung> <seed> <arm>" >&2; exit 2; }
  root=$OUT/$rung
  data=$root/trial_relax_n1_s${seed}.csv
  proj=$root/trial_relax_n1_s${seed}/${arm}
  res=$proj/results
  [ -f "$data" ] || { echo "no data: $data -- run '$0 gen' first" >&2; exit 2; }
  if [ -f "$proj/fitpars/tau_f.txt" ]; then echo "skip $rung s$seed $arm"; return 0; fi
  rm -rf "$proj"; mkdir -p "$res"
  set -- "$data" "$res" -tauM "$TAUM" -fitTauM -r2Limit 0.0 -tauMFraction 0.35 \
         -bootstrapMode bayesian -nReplicates 100 -useMedian -j0Mode independent
  case $arm in
    l8)  ringcmd fit "$@" -method regularization -lambdaScale 8.0  -stringency 1.0 -complexityMode hybrid ;;
    l16) ringcmd fit "$@" -method regularization -lambdaScale 16.0 -stringency 1.0 -complexityMode hybrid ;;
    ref) ringcmd fit "$@" -method conventional ;;
    bag) ringcmd fit "$@" -method bagging ;;
    *) echo "unknown arm: $arm (want l8, l16, ref or bag)" >&2; exit 2 ;;
  esac
  ( cd "$MFFIT" && "$PY" src/protein_result.py --simfile "$root/trial_truth.csv" \
      --dir "$proj" --data-dir "$res" )
  echo "done $rung s$seed $arm"
}

cmd_fit () {
  jobs=${1:-1}
  [ -d "$OUT" ] || { echo "nothing generated -- run '$0 gen' first" >&2; exit 2; }
  echo "running 140 cells, $jobs at a time"
  echo "NOTE: one fit already uses ~8 cores by itself. Set JOBS to cores/8,"
  echo "      and keep JOBS x ${JVM_MX} of RAM free."
  cmd_list | xargs -P "$jobs" -L 1 sh -c 'exec "$0" cell $1 $2 $3' "$SELF"
  echo "ladder complete"
}

case ${1:-} in
  check)  cmd_check ;;
  gen)    cmd_check; cmd_gen ;;
  verify) cmd_verify ;;
  list)   cmd_list ;;
  cell)   shift; cmd_cell "$@" ;;
  fit)    shift; cmd_fit "$@" ;;
  *) sed -n '2,30p' "$0" | sed 's/^# \{0,1\}//'; exit 2 ;;
esac
