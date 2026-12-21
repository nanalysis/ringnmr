# Validation harness for the regularization arm

The scripts that produced every number in the model-free regularization validation
work: the λ sweeps, the λ × stringency surface, the stringency sweep, the detection
and accuracy tallies, the bagging and Clore-form comparators, and the error-bar
checks.

They are committed verbatim, as they ran. Nothing has been rewritten for
portability — the paths below are hardcoded and must be adjusted before a rerun.
Verbatim is deliberate: these are the record of what produced the published
numbers, and a cleanup that silently changed a result would be worse than an
inconvenient path.

## Layout

    drivers/    shell drivers + the ringcmd launchers; one invocation per fit
    analysis/   python scorers; all read the fitpars tables the drivers write

## The unit of work

`drivers/run_str.sh <gcn4|p80> <seed> <lambda> <stringency> <outname>` is one cell
of every sweep. It resolves the design to a data root and a τM, runs one fit, then
scores it:

    ringcmd-lambdaopt fit $DATA $RES -tauM $TAUM -fitTauM -r2Limit 0.0 \
      -tauMFraction 0.35 -bootstrapMode bayesian -nReplicates 100 -useMedian \
      -j0Mode independent -method regularization -lambdaScale $LAM \
      -stringency $STR -complexityMode hybrid

    python src/protein_result.py --simfile $ROOT/trial_truth.csv \
      --dir $PROJ --data-dir $RES

Only `-lambdaScale` and `-stringency` vary across the whole grid. The three
bootstrap flags are error-bar machinery and are present in every regularization
run; they are not the bagging comparator, which needs `-method bagging` and takes
neither λ nor stringency.

`drivers/ringcmd-lambdaopt` is a six-line launcher for
`org.comdnmr.datasets.RingCmd` from this tree's built dist. It exists only because
the dist's own `ringcmd` uses `[[ -v ]]`, which bash 3.2 — `/bin/sh` on macOS —
cannot parse. `ringcmd-clore` is the same thing against the Clore-form build.

## Drivers

| Driver | What it sweeps | Seeds |
| --- | --- | --- |
| `run_str_all.sh` | stringency at λ = 8 — p80 at 0.25 / 0.5 / 1.0 / 2.0, GCN4 at 0.25 / 0.5 / 1.0 | 0–9 |
| `run_grid.sh` | the surface — λ ∈ {2, 4, 16} × stringency ∈ {0.25, 0.5, 1.0, 2.0}, p80 | 0–4 |
| `run_conf.sh` | λ = 4 / 0.25 topped to 10 seeds; λ = 8 / 0.1 added | 0–9 |
| `run_cons.sh` | λ = 16 / 1.0 topped on p80; λ = 16 / 1.0 on GCN4 | 0–9 |
| `run_gcn4*.sh` | the GCN4 λ ladder (`g0`, `g4`, `g8`, `g16`, `g32`) | 0–9 |
| `run_2field*.sh` | the two-field arm — see below | 0–9 |
| `run_2f57*.sh`, `run_2f79*.sh` | the other two field pairs — see below | 0–9 |
| `run_2fsweep.sh`, `sweep_*.sh` | λ ∈ {1, 2, 4, 16} at stringency 1.0 on each pair | 0–9 |
| `run_clore*.sh`, `ablate*.jsh` | the Clore three-Lorentzian form ablation | — |
| `run_route1.sh`, `run_rest.sh` | the Bayesian-sampler error-accuracy comparison | — |
| `run_ladder.sh`, `run_ladder_all.sh` | the Arm B both-live ladder on this machine, serial | 0–6 |
| `run_ladder_cluster.sh` | the same ladder, portable: `check` / `gen` / `list` / `fit [JOBS]` / `cell` | 0–6 |

The λ = 8 row of the surface comes from `run_str_all.sh` rather than being re-run,
which is why `surface.py` maps λ = 8 to the `p8st*` output tags and every other λ to
`pL<λ>S<str>`. `run_grid.sh` excludes λ = 0 deliberately — at λ = 0 the build routes
the fit to the `2sf Control` column and leaves `Regularization` degenerate, so it is
not a comparable point on a λ axis. The reason is repeated in a comment in the
script.

## Analysis

All of `analysis/` reads the `fitpars/*.txt` tables with `csv.DictReader`, prepends
the mffit sandbox to `sys.path`, clears `sys.argv`, and imports `mf_figures` for
`internal_motions` and `match_motions`. `hoist_equiv.py` is the exception: it is a
self-contained transcription of `calc()`'s term arithmetic and needs no data.

| Script | Produces |
| --- | --- |
| `str_analyze.py` | the stringency sweep tables, both designs |
| `surface.py` | the 16-cell λ × stringency surface, 5 seeds |
| `confirm.py` | the 10-seed confirmation of four grid cells |
| `cons_analyze.py` | the λ = 16 / 1.0 conservative cell, both designs |
| `spur_weights.py`, `spur_thresh.py` | spurious-motion amplitudes; the weight-floor re-tally |
| `spurious.py` | how much J a spurious channel carries |
| `bag_analyze.py`, `vs_bagging.py` | the bagging comparator |
| `gcn4_analyze.py`, `gcn4_sweep.py`, `gcn4_lam0.py`, `gcn4_region.py` | the GCN4 arm |
| `gcn4_rom.py` | both GCN4 tables in ratio-of-means — the tables as the write-up prints them |
| `lambda_full.py`, `lambda_paired.py`, `lambda_tables.py` | the λ ladder on the 80-residue design |
| `lambda_rom.py` | the λ ladder in ratio-of-means — the table as the write-up prints it |
| `lam_detect.py` | detection across all eight λ, and which arms lie on the frontier |
| `design_power.py` | paired SE of the geo ratio and of detection F1; how many seeds and residues the larger design needs |
| `ladder_rom.py` | the both-live ladder: whether the λ 8 / λ 16 ordering moves with marginality |
| `compare_clore2.py` | product form vs Clore three-Lorentzian, same λ |
| `compare_route1.py` | the Bayesian-sampler route comparison |
| `errcheck_final.py`, `boot_ci.py`, `boot_det.py` | reported error vs across-seed SD; bootstrap CIs |
| `bothlive.py` | whether the penalty earns its keep on genuinely two-timescale residues |
| `livecount3.py` | channel detection in live-mode strata |
| `roughness3.py` | paired test on residue-to-residue scatter |
| `agg_check.py` | pooled vs per-seed RMSE estimator isolation |
| `hoist_equiv.py` | the slow-channel collapse hoist, term by term |
| `figs12.py` | figure 1 and 2 regeneration |
| `fieldpair_analyze.py` | all three field configurations, degradation, and the lever arm |
| `conv_check.py` | which averaging convention is in force, and what the other one costs |
| `pooled_check.py` | all three RMSE aggregations side by side — run before quoting a geoRMSE |
| `twofield_analyze.py` | 500+900 only; superseded by `fieldpair_analyze.py`, kept as that run's record |
| `xfield_test.py` | two-field regularization vs three-field AICc, paired |
| `absolute.py` | absolute RMSE across designs, referred to one fixed denominator |
| `lambda2f_analyze.py` | the λ axis at two fields, plus the three-field λ curve for comparison |
| `str2f_analyze.py` | the stringency axis at two fields |
| `degrade.py` | **superseded and retracted** — wrong averaging convention, see its header |

`fieldpair_analyze.py` is the one to use. `xfield_test.py` and `degrade.py` reuse
`twofield_analyze.py`'s setup, and `conv_check.py` reuses
`fieldpair_analyze.py`'s, by `exec`-ing a preamble from an absolute path in this
directory; renaming either file breaks its dependants.

## Averaging convention

Ratios are formed as a **ratio of per-seed means**, `mean(arm) / mean(ref)`, and
the geometric mean runs over the four parameters' ratios. The t beside a ratio is
computed from the **per-seed ratio vector**, `arm/ref` seed by seed.

Averaging the per-seed ratios instead — `mean(arm/ref)` — is not the same thing,
and the difference is large enough to change a conclusion: on the three-field to
two-field degradation the two conventions give 1.050 vs 1.037 for AICc and 1.050
vs 1.013 for regularization, which is the difference between "they degrade
identically" and "regularization degrades least". `degrade.py` used the wrong one
and its numbers were reported and then retracted.

Ratio-of-means is the convention in force: it alone reproduces the published
0.727 (three-field regularization) and 0.988 (three-field bagging).
`conv_check.py` demonstrates this. Anything new that reports a ratio here should
use it.

Earlier numbered drafts of several scorers (`livecount`, `livecount2`;
`roughness`, `roughness2`; `errcheck`, `errcheck2`) are not committed. Only the
final version of each is here, and some of the earlier ones are wrong —
`livecount3.py` fixed a ps/ns unit error that the first two had.

## Paths that must be adjusted

Four families, all absolute:

1. **The scratchpad**, `/private/tmp/claude-501/s/085758198646/scratchpad` — every
   driver resolves `run_str.sh` and its sibling drivers through `$S`. Point `S` at
   `validation/drivers` instead.
2. **The mffit sandbox**, `/Users/brucejohnson/Development/nanalysis/sandbox/mffit`
   — the data root and the import path for `mf_figures`. Appears in nearly every
   file.
3. **The python interpreter**,
   `/opt/homebrew/Caskroom/miniforge/base/envs/npmatplot/bin/python` — in the five
   drivers that score in-process.
4. **The built dist**, `ringnmr/target/ringnmr-1.41-bin/ringnmr-1.41` — in the two
   `ringcmd-*` launchers. Relative to this tree, so it only needs the tree rebuilt.

## Data is not in this repo

The simulated datasets live in the mffit sandbox (about 14 GB across 41
directories, unversioned). The sweeps read two designs:

| Design | Input, one per seed | τM (ns) | Rows | Truth |
| --- | --- | --- | --- | --- |
| p80 | `sim_500_700_900_n2f/trial_relax_n1_s{0..9}.csv` | 10.0 | 240 = 80 × 3 fields | `trial_truth.csv`, 22 Sep 2026 |
| GCN4 | `gcn4sim/trial_relax_n1_s{0..9}.csv` | 17.5 | 147 = 49 × 3 fields | `trial_truth.csv`, 18 Dec 2026 |
| p80, 500+900 | `sim_500_900_2field/trial_relax_n1_s{0..9}.csv` | 10.0 | 160 = 80 × 2 fields | byte copy of p80's |
| p80, 500+700 | `sim_500_700_2field/trial_relax_n1_s{0..9}.csv` | 10.0 | 160 = 80 × 2 fields | byte copy of p80's |
| p80, 700+900 | `sim_700_900_2field/trial_relax_n1_s{0..9}.csv` | 10.0 | 160 = 80 × 2 fields | byte copy of p80's |
| ladder, 5 rungs | `sim_ladder/bl{15,25,50,75,90}/trial_relax_n1_s{0..6}.csv` | 8.0 | 600 = 200 × 3 fields | one `trial_truth.csv` per rung, 21 Dec 2026 |

Only the `n1` relax files are ever read. The `n2` files beside them carry exactly
twice the error bars on an independent noise draw and no sweep has ever touched
them; `trial_dens_*` is not read either.

The seed selects a noise realization already on disk, not a fit-side random seed, so
a cell is fully determined by (design, seed, λ, stringency). That is what makes the
paired-by-seed t-tests legitimate and lets a sweep be topped up from 5 to 10 seeds
without re-running the first five.

**Known provenance defect.** The p80 `trial_truth.csv` is a 22 September 2026 file
that `gendata.sh` no longer reproduces. Every p80 number in these sweeps is scored
against a dataset whose generation cannot be replayed. The GCN4 design does not have
this problem.

## The two-field arm

`sim_500_900_2field` is a row filter of `sim_500_700_900_n2f`, not a regenerated
simulation: the 500 and 900 MHz rows are bit-identical to the parent and the 700
MHz rows are dropped. Seed *s* is therefore the same experiment minus one field,
which makes every per-seed pairing against the parent exact. The derivation is in
that directory's `PROVENANCE.md`.

No code change was needed on the fit side. `getNFields()` reads the per-residue
data list, so the fit adapts to whatever fields the file holds; there is no
`-fields` option on `fit` (`--fields` exists only on `simulate`). The scorers read
only `Residue`, `Sf2`, `Ss2`, `TauM`, `Tau_f`, `Tau_s` from truth, so the parent's
field-dependent CRLB columns never enter — but they are stale for this design and
anything new that reads them will be wrong.

All three two-field pairs were built. They differ only in which field is
dropped, which separates two things that the first pair alone confounded — the
lever arm (the field ratio) and whether the top field is present:

| Design | Lever arm | Contains 900 |
| --- | --- | --- |
| 500+900 | 1.80× | yes |
| 500+700 | 1.40× | no |
| 700+900 | 1.29× | yes |

Six arms, all at ten seeds:

| Tag | Design | Method | Pairs with |
| --- | --- | --- | --- |
| `f2L8S10` | 500+900 | regularization, λ = 8, stringency 1.0 | `p8st10` |
| `f2ref` | 500+900 | conventional + bagging, flags verbatim from `run_route1.sh` | `pars115r1` |
| `f57L8S10` | 500+700 | regularization, λ = 8, stringency 1.0 | `p8st10` |
| `f57ref` | 500+700 | conventional + bagging, same flags | `pars115r1` |
| `f79L8S10` | 700+900 | regularization, λ = 8, stringency 1.0 | `p8st10` |
| `f79ref` | 700+900 | conventional + bagging, same flags | `pars115r1` |

The 500+700 and 700+900 drivers (`run_2f57*.sh`, `run_2f79*.sh`) are copies of
the 500+900 pair with `ROOT` and the default tag changed, rather than a
parameterization of them — the originals had already produced numbers in the
write-up, and the harness already pairs designs this way (`run_gcn4.sh` beside
`run_str.sh`).

What the third pair settled: parameter accuracy degrades monotonically with the
lever arm for every selector, but detection does not. AICc and bagging lose
motions according to whether 900 MHz is present (−55 / −72 / −55 and −52 / −62 /
−49), while regularization is protected only by the wide arm (−4 / −34 / −32).
The two selector families are limited by different things.

## The lambda sweep at two fields

Every two-field number above is lambda 8, inherited from the three-field
operating point. `run_2fsweep.sh` (parameterized over the pair, unlike the fixed
`run_2field`/`run_2f57`/`run_2f79` drivers, which had already produced published
numbers) sweeps lambda in {1, 2, 4, 16} at stringency 1.0 on each pair, ten
seeds; lambda 8 is reused, not refit. Launchers are `sweep_<pfx>_<a>_<b>.sh`,
one per pair per lambda half, six running concurrently. Scorer:
`lambda2f_analyze.py`. Each launcher skips a cell whose `fitpars` already
exists, so a restart is free.

lambda 0 is excluded for the reason `run_grid.sh` gives: this build routes it to
the `2sf Control` column and leaves `Regularization` degenerate, so it is not a
comparable point on a lambda axis.

The result is a negative one, and it is the useful kind. The geoRMSE curves are
nearly flat over lambda 2-16 -- total range 0.012, 0.019 and 0.060 on the three
pairs -- and lambda 8 is within 1% of the best grid point on all of them, so no
published number moves. The optimum does not shift downward with less data as
expected: it is lambda 2, 4 and 16 on the three pairs, tracking nothing, and on
700+900 the curve still decreases at the grid edge, so that pair's optimum is
not bracketed and lambda 16 must not be reported as its optimum.

What lambda does control is the precision/recall trade, which moves 15x across
the same grid (spurious motions 88 -> 6 on 500+900) while accuracy moves under
2%. Per parameter, tau_f improves as lambda falls and S2s improves as lambda
rises, with both effects significant and opposite in sign, so they cancel in the
geometric mean -- a scalar accuracy summary is close to blind to lambda by
construction. lambda 8 is the F1 optimum on 500+900 and lambda 4 on the other
two, which is consistent with the operating point having been chosen on F1 and
precision rather than on accuracy.

Note for anyone re-deriving the operating point: at three fields, stringency
1.0, seeds 0-4, the geoRMSE optimum is lambda 4 (0.748) and not lambda 8
(0.761). lambda 8 is an F1-selected point throughout, not an accuracy-selected
one.

Having `f2ref` is what makes the comparison honest: without a two-field AICc
baseline the only available denominator is a three-field conventional run, which
confounds selector with field count.

## The stringency axis at two fields

`sweepstr_f*_*.sh` drive `run_2fsweep.sh` over stringency {0.1, 0.25, 0.5, 2.0} at
lambda 8 on each pair, ten seeds -- 120 fits. Stringency 1.0 was already on disk
from the field-pair study and is reused, not refit, giving 150 cells in all. The
grid matches the three-field axis cell for cell (`run_str_all.sh` laid down
0.25/0.5/1.0/2.0 and `run_conf.sh` added 0.1, all at lambda 8 and ten seeds), so
unlike the lambda curve -- where the three-field surface was mapped at five seeds
-- every cell here is comparable to a three-field cell at the same seed count.
`str2f_analyze.py` scores it. No new driver was needed: `run_2fsweep.sh` already
took stringency as an argument.

Stringency moves accuracy three to four times as far as lambda does: the geoRMSE
range across the axis is 0.071, 0.051 and 0.026 by pair against lambda's 0.012,
0.019 and 0.060. The published stringency 1.0 is dominated on accuracy, detection
and F1 together by every looser setting on all three pairs, exactly as at three
fields -- so the GCN4 cross-design evidence is the only thing holding that choice,
and there is no two-field GCN4 arm.

Monotonicity breaks on the narrowest pair: 700+900 bottoms out at stringency 0.25
(0.789) and rises again at 0.1 (0.804). The gain from loosening tracks the lever
arm, -0.065, -0.037 and -0.020 from stringency 1.0 to each pair's best as the
spread narrows.

## The both-live ladder

Five datasets generated 21 December at τM 8, 200 residues and seven
replicates, differing only in `--model-mix`, to test whether the λ optimum
moves with marginality. The rungs realize **11.5, 16.0, 36.5, 53.0 and 72.0%**
both-live -- not the 15/25/50/75/90% their model-6 weights imply, because a
residue drawn as model 6 counts as both-live only when both modes clear
`TAU_MIN_PS` and `WEIGHT_MIN`. Quote the realized percentages.

That matters twice. The bottom rung's 11.5% is almost exactly the 80-residue
design's 11%, so the ladder is anchored to the existing result. The 0.75 rung
reaches only 53%, short of GCN4's 61%, so the ladder as first specified stopped
before the design it was built to explain; the 0.90 rung was added for that and
realizes 72%, bracketing GCN4 from above.

Each rung is fitted at λ 8 and λ 16 (stringency 1.0) against AICc and bagging
on the same data -- 5 × 7 × 4 = 140 cells. `run_ladder_cluster.sh` is the
portable driver: set `MFFIT`, `RINGDIST`, `PY` and `JAVA` at its top, then
`check`, `gen`, and either `fit [JOBS]` or `list` piped into a scheduler array
calling `cell <rung> <seed> <arm>`. Its `verify` step re-measures the both-live
fractions and refuses to proceed on a mismatch, which is the guard against a
different numpy RNG regenerating rungs that are not the ones described here --
copying `sim_ladder` across (11 MB) avoids the question entirely. `run_ladder_all.sh` drives them
serially and is resumable: one ringcmd fit already runs at about 870% CPU, so
concurrent JVMs only contend, and a cell whose fitpars exist is skipped.

## Seeds against residues

`design_power.py` settles how the larger design should be sized, and the answer
is that seeds and residues are interchangeable. The spread of the per-seed
paired geo ratio scales as one over the square root of the residue count with a
flat constant -- SD × √n is 0.944, 0.939, 0.932 and 0.912 at 20, 40, 60 and 80
residues -- so no irreducible per-seed term is detectable and only the product,
the residue-draw count, matters. Seed counts follow from that rather than from the
size of the method effect, which is the reason the plan originally gave: Arm A
stands at five seeds on 150 residues per τM, and Arm B takes seven, reaching
5,600 residue-draws pooled.

What that costs per axis: the stringency move of 0.065 is resolved by roughly
800 residue-draws, which every planned cell has. λ = 0 against λ = 16 (0.034)
needs about 2,900 and λ = 8 against λ = 16 (0.024) about 5,600. Arm B at seven seeds meets the
second almost exactly, landing λ = 8 against λ = 16 at 1.99 σ. λ = 16 against
λ = 32 is 0.006 and is unresolvable at any affordable size -- report it as a
tie rather than ordering it.

The same script shows the detection F1 ordering is not significant: λ = 8 beats
λ = 16 by 0.0083 ± 0.0049 and AICc by 0.0055 ± 0.0048 across ten seeds, needing
14 and 31 seeds to separate. The write-up quotes the ordering, so it has to
quote the uncertainty with it.

`absolute.py` carries the result worth citing, and exists because the geoRMSE
column in `str2f_analyze.py` CANNOT be read across designs -- each pair's ratio is
against its own weaker AICc arm. On absolute RMSE referred to one fixed
denominator, 500+900 at stringency 0.1 reaches 0.669 of the three-field AICc arm
with 643 of 740 motions found and 74 spurious, against three fields at the same
gate on 0.658 and 644/72. Two fields with a loose gate therefore land within 0.011
of three fields with a loose gate, on accuracy and detection alike and with no
specificity cost, and beat three fields at stringency 1.0 outright (0.727, 581
found). The gate setting is worth more than the third field -- on the 1.80x pair
only: 500+700 reaches 0.773 and 700+900 only 0.907.

## Three RMSE aggregations, and which one to quote

`pooled_check.py` prints all three side by side. They are not interchangeable:

| name | definition | used by |
| --- | --- | --- |
| pooled | `sqrt(nanmean over seeds AND residues)`, then ratio | `str_analyze.py`, `surface.py`, `gcn4_sweep.py`, `gcn4_region.py` |
| rom | mean over seeds of per-seed RMSE, then ratio | **the published convention** -- `fieldpair_analyze.py`, `lambda2f_analyze.py`, `str2f_analyze.py`, `lambda_rom.py`, `gcn4_rom.py` |
| decomp | `bias^2 + mean within-residue variance`, then ratio | `lambda_tables.py`, via `mf_figures.mse_decomp()[2]` |

pooled runs a uniform ~0.025 above rom on the 80-residue stringency axis, ~0.020
above on the lambda axis, and ~0.000 where arms are near parity; decomp runs
~0.010 above pooled. Ordering is preserved under all three, so no conclusion in
the write-up turned on the choice -- but the write-up had been quoting pooled for
the stringency axis, rom for the headline and field-pair tables, and decomp for
the lambda table, including one sentence that mixed pooled with decomp.

Every table identified as carrying this sweep's ratios is now rom.
`lambda_rom.py` reproduces the 80-residue lambda table and the "at lambda = 16"
per-parameter table beside it -- that one is the lambda = 16 column of the same
sweep carrying absolute RMSEs, so it had to move with the table and was missed on
the first pass, leaving the two contradicting each other for one commit.
`gcn4_rom.py` reproduces the two GCN4 tables. Each prints the
old aggregation in a column beside the new one, and those columns must keep
reproducing `lambda_tables.py`, `gcn4_sweep.py` and `gcn4_region.py` cell for
cell -- that is the check that the arm dirs, live strata, region masks and tau_f
units still line up, and it is what makes the rom column beside them
trustworthy. Those three scorers still print their original aggregation and so
no longer match the document; the two rom scorers are the reference for what it
shows.

The two GCN4 tables had to be converted together: they share five cells on the
basic region, so converting either alone would have put them in contradiction.
The only cells where pooled and rom diverge by more than about 0.01 are that
region table's extreme ones -- tau_s unpenalized goes 56.52 -> 49.69 on the
folded region and 7.982 -> 7.500 across all 49. Neither carries an argument;
both are there to show the unpenalized fit is unusable off the disordered
region. `conv_check.py` covers rom against mean-of-per-seed-ratios, a separate
and much smaller difference.

One table is not accounted for. The second "at lambda = 16" table, the one
carrying Bagging and scatter columns with t-statistics -- Reg/AICc of tau_f
0.691, S2f 0.656, tau_s 0.956, S2s 0.829 -- reproduces under none of the three
aggregations from any arm directory checked, and `pL16S10`, the lambda 16 /
stringency 1.0 cell it most resembles, gives a Bagging column nothing like it
(1.201, 2.371, 1.240, 5.824 against the table's 1.036, 1.016, 1.008, 0.874).
Its provenance could not be established from the scorers here, so it was left
as it stands rather than converted on a guess. Identify its arm before quoting
it, and do not assume it is on the same convention as the tables around it.

Run `pooled_check.py` before quoting any geoRMSE figure whose provenance is not
obvious from the script that produced it.

## Which build these ran against

| Runs | Build |
| --- | --- |
| stringency sweep (`p8st*`, `g8st*`), 18 Dec 13:26–15:58 | `5093a408` |
| λ × stringency grid, confirmation, conservative cell, 18 Dec 16:41 onward | `a3e615cf` |

The split is safe: the only change between them is the slow-channel collapse hoist,
verified a no-op on these fits by re-running one GCN4 cell on both builds — the
`g8st10_rehoist` arm, whose `sf2`, `ss2`, `tau_f`, `tau_s` and `tau_m` are identical
to `g8st10`. `hoist_equiv.py` shows the same thing from the arithmetic.

## Two traps in the output tables

`tau_f` in `fitpars` is in **ps** while `tau_s` is in **ns**, and `trial_truth.csv`
stores both in ns — hence the ×1000 applied to `Tau_f` in every scorer.

In a `-method regularization` run the `Bagging` and `Conventional` columns of
`fitpars` are **placeholders** (`sf2 = 1.0`, `tau = 0`), not computed arms. Only
`pars115r1` (80-residue) and `g16` (GCN4) carry real values for those columns, which
is why `bag_analyze.py` reads from those two directories and not from the sweep
output.
