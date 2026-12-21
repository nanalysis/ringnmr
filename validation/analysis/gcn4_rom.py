"""Both GCN4 tables -- the lambda sweep and the region breakdown -- in ratio-of-means.

This reproduces the two GCN4 tables as the write-up now prints them.  gcn4_sweep.py
and gcn4_region.py score the same arms with sqrt(nanmean(...)) over seeds AND
residues -- the 'pooled' aggregation -- which is what the write-up carried until
these tables were converted.  Both are correct for their own estimator; see
pooled_check.py for all three aggregations side by side.

The pooled columns are printed beside rom on purpose: they must keep reproducing
gcn4_sweep.py and gcn4_region.py cell for cell.  That is the check that the arm
directories, live strata, region masks and tau_f units still line up, and it is
what makes the rom columns beside them trustworthy.

The two tables share five cells (tau_f and tau_s at lambda 16 and lambda 0 on the
basic region, and tau_f bagging there), which is why they have to be converted
together -- converting one alone puts them in contradiction.  This script prints
both so that shared-cell agreement can be read straight off the output.

Two things the conversion changes, both in the region table's extreme cells,
where pooled and rom diverge much further than the ~0.01 seen elsewhere:
tau_s unpenalized on the folded region goes 56.52 -> 49.69, and on all 49
residues 7.982 -> 7.500.  Neither carries an argument; both are there to show
the unpenalized fit is unusable off the disordered region.  Orderings are
unchanged throughout, and the GCN4 optimum stays at lambda = 8 at 1.012, which
is the same to three decimals under either aggregation.
"""
import sys, csv, math
sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

ROOT  = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/gcn4sim")
SEEDS = list(range(10))
PARS  = ["sf2", "ss2", "tau_f", "tau_s"]
AICC  = ("g16", "Conventional")

T = {}
for r in csv.DictReader((ROOT / "trial_truth.csv").open()):
    T[int(r["Residue"])] = dict(sf2=float(r["Sf2"]), ss2=float(r["Ss2"]),
        tau_f=float(r["Tau_f"]) * 1000.0, tau_s=float(r["Tau_s"]), tau_m=float(r["TauM"]))
res = sorted(T); idx = {k: i for i, k in enumerate(res)}; n = len(res)
live = {"f": np.zeros(n, bool), "s": np.zeros(n, bool)}
for k in res:
    t = T[k]
    for _, _, _, c in M.internal_motions(t["sf2"], t["ss2"], t["tau_f"], t["tau_s"], t["tau_m"]):
        live[c][idx[k]] = True
STRAT = {"sf2": live["f"], "tau_f": live["f"], "ss2": live["s"], "tau_s": live["s"]}
print(f"live strata: {int(live['f'].sum())} live-fast, {int(live['s'].sum())} live-slow, of {n}")
print(f"seeds: {len(SEEDS)}   AICc arm: {AICC[0]} '{AICC[1]}'")

_cache = {}
def load(d, c, par):
    if (d, c, par) in _cache:
        return _cache[(d, c, par)]
    out = np.full((len(SEEDS), n), np.nan)
    for si, s in enumerate(SEEDS):
        p = ROOT / f"trial_relax_n1_s{s}" / d / "fitpars" / f"{par}.txt"
        if not p.exists():
            raise SystemExit(f"missing arm cell: {p}")
        for r in csv.DictReader(p.open()):
            k = int(r["Residue"])
            if k in idx:
                out[si, idx[k]] = float(r[c])
    _cache[(d, c, par)] = out
    return out

def pooled(a, m, tv): return float(np.sqrt(np.nanmean((a[:, m] - tv) ** 2)))
def rom(a, m, tv):    return float(np.mean(np.sqrt(np.nanmean((a[:, m] - tv) ** 2, axis=1))))

def ratio(fn, arm, par, m):
    tv = np.array([T[k][par] for k in res])[m]
    return fn(load(*arm, par), m, tv) / fn(load(*AICC, par), m, tv)

rnum     = np.array(res)
REG_ALL  = np.ones(n, bool)
REG_BAS  = (rnum >= 3) & (rnum <= 25)
REG_FOLD = (rnum >= 26) & (rnum <= 55)

# the lambda sweep.  At lambda = 0 this build writes the unpenalized fit to
# '2sf Control' and leaves 'Regularization' degenerate at Sf2 = 1.
ARMS = [("lam 0 ctl", ("g0", "2sf Control")), ("lam 4", ("g4", "Regularization")),
        ("lam 8", ("g8", "Regularization")), ("lam 16", ("g16", "Regularization")),
        ("lam 32", ("g32", "Regularization")), ("Bagging", ("g16", "Bagging"))]
LAM_REGIONS = [("all 49", REG_ALL), ("basic 3-25", REG_BAS), ("folded 26-55", REG_FOLD)]

# the region breakdown
ROWS = [("tau_f, Reg lam 16",     "tau_f", ("g16", "Regularization")),
        ("tau_f, unpenalized l0", "tau_f", ("g0",  "2sf Control")),
        ("tau_s, Reg lam 16",     "tau_s", ("g16", "Regularization")),
        ("tau_s, unpenalized l0", "tau_s", ("g0",  "2sf Control")),
        ("S2f, Reg lam 16",       "sf2",   ("g16", "Regularization")),
        ("S2f, unpenalized l0",   "sf2",   ("g0",  "2sf Control")),
        ("tau_f, Bagging",        "tau_f", ("g16", "Bagging"))]

for cname, fn in (("rom -- the tables the write-up prints", rom),
                  ("pooled -- what gcn4_sweep.py / gcn4_region.py print", pooled)):
    print(f"\n{'=' * 78}\n{cname}\n{'=' * 78}")

    print("\n--- lambda sweep ---")
    print(f"{'row':24}" + "".join(f"{lab:>12}" for lab, _ in ARMS))
    for rlabel, rmask in LAM_REGIONS:
        vals = []
        for lab, arm in ARMS:
            rr = [ratio(fn, arm, par, STRAT[par] & rmask) for par in PARS
                  if (STRAT[par] & rmask).sum() >= 3]
            vals.append(math.exp(sum(math.log(x) for x in rr) / len(rr)))
        print(f"{'geo ' + rlabel:24}" + "".join(f"{v:>12.3f}" for v in vals))
    for par in ("tau_f", "tau_s"):
        m = STRAT[par] & REG_BAS
        print(f"{par + ' basic':24}" + "".join(f"{ratio(fn, arm, par, m):>12.3f}" for _, arm in ARMS))

    print("\n--- region breakdown ---")
    print(f"{'row':24}{'all 49':>12}{'basic 3-25':>12}{'folded':>12}")
    for lab, par, arm in ROWS:
        cells = []
        for rmask in (REG_ALL, REG_BAS, REG_FOLD):
            v = ratio(fn, arm, par, STRAT[par] & rmask)
            cells.append(f"{v:>12.4g}" if v >= 10 else f"{v:>12.3f}")
        print(f"{lab:24}" + "".join(cells))

# The lambda table carries only tau_f and tau_s rows, so those are the cells the
# two tables share; the region table's S2f rows have no counterpart in it.
SHARED = [(lab, par, arm) for lab, par, arm in ROWS if par in ("tau_f", "tau_s")]
print(f"\nshared cells -- the two tables must agree on these {len(SHARED)} (rom):")
for lab, par, arm in SHARED:
    m = STRAT[par] & REG_BAS
    print(f"  {lab + ', basic':34}{ratio(rom, arm, par, m):.3f}")
