#!/bin/sh
# Drives the whole Arm B both-live ladder: 5 rungs x 7 seeds x 4 arms = 140 cells.
# Serial on purpose -- one ringcmd fit already runs at ~870% CPU, so concurrent
# JVMs only contend. Resumable: a cell whose fitpars are already written is
# skipped, so a restart costs nothing.
BASE=/Users/brucejohnson/Development/nanalysis/sandbox/mffit
HERE=/Users/brucejohnson/Development/nanalysis/ringnmr-lambdaopt/validation/drivers
LOG=$BASE/sim_ladder/progress.log
n=0
for rung in bl15 bl25 bl50 bl75 bl90; do
  for seed in 0 1 2 3 4 5 6; do
    for arm in l8 l16 ref bag; do
      n=$((n+1))
      out=$BASE/sim_ladder/$rung/trial_relax_n1_s${seed}/${arm}/fitpars/tau_f.txt
      if [ -f "$out" ]; then
        echo "$(date '+%H:%M:%S') [$n/140] skip $rung s$seed $arm" >> "$LOG"
        continue
      fi
      echo "$(date '+%H:%M:%S') [$n/140] start $rung s$seed $arm" >> "$LOG"
      if "$HERE/run_ladder.sh" "$rung" "$seed" "$arm" > "$BASE/sim_ladder/$rung/fit_s${seed}_${arm}.log" 2>&1; then
        echo "$(date '+%H:%M:%S') [$n/140] ok   $rung s$seed $arm" >> "$LOG"
      else
        echo "$(date '+%H:%M:%S') [$n/140] FAIL $rung s$seed $arm" >> "$LOG"
      fi
    done
  done
done
echo "$(date '+%H:%M:%S') ladder complete" >> "$LOG"
