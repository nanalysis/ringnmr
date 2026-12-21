"""The lambda table (80-residue design, stringency 2.0) in ratio-of-means.

This reproduces the lambda table as the write-up now prints it.  lambda_tables.py
scores the same arms with mf_figures.mse_decomp()[2] -- the 'decomp' aggregation
-- which is what the write-up carried until the table was converted; its numbers
run ~0.035 above these and are no longer what the document shows.  Both are
correct for their own estimator; see pooled_check.py for all three side by side.

The decomp column is printed beside rom here on purpose: it must keep
reproducing lambda_tables.py cell for cell.  That is the check that the arm
directories, live strata and tau_f units still line up, and it is what makes the
rom column beside it trustworthy.

Orderings agree under both: lambda = 0 is the best geometric mean either way,
S2s still bottoms at lambda = 32 and tau_f still degrades monotonically.  The one
thing the conversion changes is tau_s, where lambda = 2 and lambda = 4 land
0.0005 apart and print as the same 0.933.
"""
import sys, csv, math
sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

ROOT  = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_500_700_900_n2f")
PARS  = ["tau_s", "tau_f", "ss2", "sf2"]
LABEL = {"tau_s": "tau_s", "tau_f": "tau_f", "ss2": "S2s", "sf2": "S2f"}
SEEDS = list(range(10))
LAMS  = [0, 1, 2, 4, 8, 16, 32, 64]
DIRS  = {0: "pars110", 1: "pars111", 2: "pars112", 4: "pars113",
         8: "pars114", 16: "pars115", 32: "pars116", 64: "pars117"}
AICC  = ("pars115r1", "Conventional")      # AICc arm is lambda-independent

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
print(f"seeds: {len(SEEDS)}   stringency: 2.0   AICc arm: {AICC[0]} '{AICC[1]}'")

def load(d, col, par):
    out = np.full((len(SEEDS), n), np.nan)
    for si, s in enumerate(SEEDS):
        p = ROOT / f"trial_relax_n1_s{s}" / d / "fitpars" / f"{par}.txt"
        if not p.exists():
            raise SystemExit(f"missing arm cell: {p}")
        for r in csv.DictReader(p.open()):
            k = int(r["Residue"])
            if k in idx:
                out[si, idx[k]] = float(r[col])
    return out

rom = {p: [] for p in PARS}
dec = {p: [] for p in PARS}
for lam in LAMS:
    for par in PARS:
        m  = STRAT[par]
        tv = np.array([T[k][par] for k in res])[m]
        a  = load(DIRS[lam], "Regularization", par)[:, m]
        b  = load(AICC[0],   AICC[1],          par)[:, m]
        # rom: mean over seeds of per-seed RMSE, then ratio
        rom[par].append(float(np.mean(np.sqrt(np.nanmean((a - tv) ** 2, axis=1))))
                        / float(np.mean(np.sqrt(np.nanmean((b - tv) ** 2, axis=1)))))
        # decomp: mf_figures orients grids (residues, seeds); transpose to match
        fa, fb = a.T, b.T
        da = M.mse_decomp(fa, tv, np.ones(fa.shape[0], bool))[2]
        db = M.mse_decomp(fb, tv, np.ones(fb.shape[0], bool))[2]
        dec[par].append(math.sqrt(da) / math.sqrt(db))

def geo_row(tab):
    return [math.exp(sum(math.log(tab[p][i]) for p in PARS) / len(PARS))
            for i in range(len(LAMS))]

for name, tab in (("rom -- the table the write-up prints", rom),
                  ("decomp -- what lambda_tables.py prints", dec)):
    g = geo_row(tab)
    print(f"\n=== {name} ===")
    print(f"{'par':10}" + "".join(f"{l:>8d}" for l in LAMS) + "     best")
    for par in PARS:
        v = tab[par]
        print(f"{LABEL[par]:10}" + "".join(f"{x:>8.3f}" for x in v)
              + f"     lam {LAMS[int(np.argmin(v))]}")
    print(f"{'geo':10}" + "".join(f"{x:>8.3f}" for x in g)
          + f"     lam {LAMS[int(np.argmin(g))]}")

print("\ntau_s near-tie, 4 dp (why lambda 2 and lambda 4 both print 0.933):")
v = rom["tau_s"]
print("  " + "  ".join(f"lam {l}: {x:.4f}" for l, x in zip(LAMS, v) if l in (2, 4)))
