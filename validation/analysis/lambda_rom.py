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

This also prints the "at lambda = 16" per-parameter table, which is the lambda = 16
column of the same sweep carrying absolute RMSEs, and which therefore had to be
converted with it; its decomp column reproduces what the write-up carried before
(0.955 / 0.703 / 0.838 / 0.674, plateau 0.867 and 1.07).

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

# ---- the "at lambda = 16" per-parameter table, same sweep, same convention.
# ---- The write-up carries this beside the lambda table; it is the lambda = 16
# ---- column with absolute RMSEs, so it has to move with it.
REG16 = ("pars115", "Regularization")
UNIT  = {"tau_s": ("ns", 1.0), "tau_f": ("ps", 1.0), "ss2": ("", 1.0), "sf2": ("", 1.0)}
ROWS16 = [("tau_s, live-slow", "tau_s"), ("tau_f, live-fast", "tau_f"),
          ("S2s, live-slow",   "ss2"),   ("S2f, live-fast",   "sf2")]

for cname, fn in (("rom", "rom"), ("decomp", "decomp")):
    print(f"\n=== at lambda = 16, per parameter -- {cname} ===")
    print(f"{'row':24}{'Reg':>12}{'AICc':>12}{'ratio':>9}")

    def score(a, m, tv, which=cname):
        if which == "rom":
            return float(np.mean(np.sqrt(np.nanmean((a[:, m] - tv) ** 2, axis=1))))
        f = (a[:, m]).T
        return math.sqrt(M.mse_decomp(f, tv, np.ones(f.shape[0], bool))[2])

    for lab, par in ROWS16:
        m  = STRAT[par]
        tv = np.array([T[k][par] for k in res])[m]
        a  = score(load(*REG16, par), m, tv)
        b  = score(load(*AICC, par),  m, tv)
        unit = UNIT[par][0]
        fmt = (lambda v: f"{v:.4g} {unit}") if unit else (lambda v: f"{v:.4f}")
        print(f"{lab:24}{fmt(a):>12}{fmt(b):>12}{a / b:>9.3f}")
    # plateau = S2s * S2f; complex = live-slow, simple = the rest
    for sub, m in (("complex", STRAT["tau_s"]), ("simple", ~STRAT["tau_s"])):
        tv = np.array([T[k]["ss2"] * T[k]["sf2"] for k in res])[m]
        a = score(load(*REG16, "ss2") * load(*REG16, "sf2"), m, tv)
        b = score(load(*AICC, "ss2")  * load(*AICC, "sf2"),  m, tv)
        print(f"{'plateau, ' + sub + f' (n={int(m.sum())})':24}{a:>12.5f}{b:>12.5f}{a / b:>9.3f}")

print("\ntau_s near-tie, 4 dp (why lambda 2 and lambda 4 both print 0.933):")
v = rom["tau_s"]
print("  " + "  ".join(f"lam {l}: {x:.4f}" for l, x in zip(LAMS, v) if l in (2, 4)))
