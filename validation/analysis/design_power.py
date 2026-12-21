"""How many seeds and residues the final manuscript design needs.

Measures the paired per-seed geoRMSE ratio and the per-seed detection F1 on the
existing 10-seed x 80-residue data, then subsamples residues to split the
per-seed spread into a residue-sampling part (which more residues per seed
fixes) and a genuine per-seed part (which only more seeds fixes).

The headline result is that there is no detectable per-seed part: SD x sqrt(n)
is flat at ~0.92 from 20 to 80 residues, so seeds and residues buy precision
interchangeably and only their product -- the residue-draw count -- matters.
That is what sizes the larger design; the size of the method effect, the reason
the plan originally gave, is not the relevant quantity. Arm A stands at five
seeds on 150 residues per tau_M; Arm B takes seven, which is what its lambda
row needs to separate lambda 8 from lambda 16 at two standard errors.

Run with the npmatplot interpreter, which is the only one carrying matplotlib:
  /opt/homebrew/Caskroom/miniforge/base/envs/npmatplot/bin/python3 design_power.py
"""
import sys, csv, math
sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

ROOT  = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_500_700_900_n2f")
SEEDS = list(range(10))
PARS  = ["tau_f", "tau_s", "sf2", "ss2"]
# On this design pars110 writes the unpenalized fit to 'Regularization'. GCN4's
# g0 writes it to '2sf Control' instead -- see gcn4_rom.py.
ARMS  = {"lam 0":  ("pars110", "Regularization"), "lam 4":  ("pars113", "Regularization"),
         "lam 8":  ("pars114", "Regularization"), "lam 16": ("pars115", "Regularization"),
         "lam 32": ("pars116", "Regularization")}
AICC  = ("pars115r1", "Conventional")
rng   = np.random.default_rng(20261221)

T = {}
for r in csv.DictReader((ROOT/"trial_truth.csv").open()):
    T[int(r["Residue"])] = dict(sf2=float(r["Sf2"]), ss2=float(r["Ss2"]),
        tau_f=float(r["Tau_f"])*1000.0, tau_s=float(r["Tau_s"]), tau_m=float(r["TauM"]))
res = sorted(T); idx = {k: i for i, k in enumerate(res)}; n = len(res)
truth = [M.internal_motions(T[k]["sf2"], T[k]["ss2"], T[k]["tau_f"],
                            T[k]["tau_s"], T[k]["tau_m"]) for k in res]
tm_true = np.array([T[k]["tau_m"] for k in res])
live = {"f": np.zeros(n, bool), "s": np.zeros(n, bool)}
for k in res:
    for _, _, _, c in truth[idx[k]]:
        live[c][idx[k]] = True
STRAT = {"sf2": live["f"], "tau_f": live["f"], "ss2": live["s"], "tau_s": live["s"]}

_cache = {}
def load(d, c, par):
    if (d, c, par) not in _cache:
        out = np.full((len(SEEDS), n), np.nan)
        for si, s in enumerate(SEEDS):
            for r in csv.DictReader((ROOT/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt").open()):
                k = int(r["Residue"])
                if k in idx: out[si, idx[k]] = float(r[c])
        _cache[(d, c, par)] = out
    return _cache[(d, c, par)]

def per_seed_geo(arm, cols=None):
    lg = np.zeros(len(SEEDS))
    for par in PARS:
        m = STRAT[par].copy()
        if cols is not None:
            keep = np.zeros(n, bool); keep[cols] = True; m &= keep
        tv = np.array([T[k][par] for k in res])[m]
        ra = np.sqrt(np.nanmean((load(*arm, par)[:, m] - tv) ** 2, axis=1))
        rb = np.sqrt(np.nanmean((load(*AICC, par)[:, m] - tv) ** 2, axis=1))
        lg += np.log(ra / rb)
    return np.exp(lg / len(PARS))

def per_seed_f1(arm):
    g = {p: load(*arm, p) for p in ("sf2", "ss2", "tau_f", "tau_s")}
    tm = load(*arm, "tau_m"); tm = np.where(np.isfinite(tm) & (tm > 0), tm, tm_true)
    out = []
    for si in range(len(SEEDS)):
        fo = mi = ex = 0
        for i in range(n):
            fm = M.internal_motions(g["sf2"][si, i], g["ss2"][si, i],
                                    g["tau_f"][si, i], g["tau_s"][si, i], tm[si, i])
            p, nm, nx = M.match_motions(truth[i], fm)
            fo += len(p); mi += nm; ex += nx
        prec = fo/(fo+ex) if fo+ex else 0.0
        rec  = fo/(fo+mi) if fo+mi else 0.0
        out.append(2*prec*rec/(prec+rec) if prec+rec else 0.0)
    return np.array(out)

def contrasts(vals, pairs, label):
    print(f"\n{label}")
    print(f"{'contrast':18}{'mean diff':>11}{'paired SD':>11}{'SE at 10':>10}"
          f"{'seeds for 2se':>15}{'draws':>12}")
    for a, b in pairs:
        d = vals[a] - vals[b]; sd = d.std(ddof=1); md = abs(d.mean())
        need = math.ceil((2*sd/md) ** 2) if md > 1e-9 else None
        ns = f"{need:,}" if need is not None else "inf"
        dr = f"{need*n:,}" if need is not None else "inf"
        print(f"{a+' vs '+b:18}{d.mean():>11.4f}{sd:>11.4f}{sd/math.sqrt(10):>10.4f}{ns:>15}{dr:>12}")

print(f"{n} residues, {len(SEEDS)} seeds. Per-seed paired geo ratio against AICc.\n")
print(f"{'arm':8}{'mean':>8}{'SD across seeds':>18}{'SE at 5':>9}{'SE at 10':>10}")
geo = {}
for lab, arm in ARMS.items():
    v = per_seed_geo(arm); geo[lab] = v; sd = v.std(ddof=1)
    print(f"{lab:8}{v.mean():>8.3f}{sd:>18.4f}{sd/math.sqrt(5):>9.4f}{sd/math.sqrt(10):>10.4f}")
contrasts(geo, [("lam 0","lam 8"), ("lam 8","lam 16"), ("lam 16","lam 32"), ("lam 0","lam 16")],
          "Paired geo differences -- what choosing an operating point has to resolve:")

print("\n\nHow the per-seed spread scales with residues (lam 16, 200 subsamples each):")
print(f"{'residues':>9}{'SD of per-seed geo':>20}{'x sqrt(nres)':>14}")
for frac in (0.25, 0.5, 0.75, 1.0):
    k = max(8, int(round(n * frac)))
    if k == n:
        s = per_seed_geo(ARMS["lam 16"]).std(ddof=1)
    else:
        s = float(np.mean([per_seed_geo(ARMS["lam 16"],
                           rng.choice(n, size=k, replace=False)).std(ddof=1)
                           for _ in range(200)]))
    print(f"{k:>9}{s:>20.4f}{s*math.sqrt(k):>14.3f}")

f1 = {k: per_seed_f1(v) for k, v in list(ARMS.items())[1:4]}
f1["AICc"] = per_seed_f1(AICC)
print("\n\nPer-seed detection F1:\n")
print(f"{'arm':8}{'mean':>8}{'SD':>9}{'SE at 5':>9}{'SE at 10':>10}")
for k, v in f1.items():
    sd = v.std(ddof=1)
    print(f"{k:8}{v.mean():>8.4f}{sd:>9.4f}{sd/math.sqrt(5):>9.4f}{sd/math.sqrt(10):>10.4f}")
contrasts(f1, [("lam 8","lam 16"), ("lam 8","AICc"), ("lam 8","lam 4"), ("lam 16","AICc")],
          "The F1 ordering the write-up now quotes -- neither headline gap clears 2 SE:")

K = 0.92  # measured above: SD(per-seed geo) x sqrt(residues), flat 20 to 80
print(f"\n\nProjected paired SE, K = {K} / sqrt(residues) / sqrt(seeds):\n")
print(f"{'design':44}{'res/seed':>9}{'seeds':>7}{'draws':>8}{'SE':>8}")
for lab, r_, s_ in [("current 80-residue, as published", 80, 10),
                    ("Arm A within one tau_M, 75 as first planned", 75, 5),
                    ("Arm A within one tau_M, 150 as now set", 150, 5),
                    ("Arm A pooled over tau_M", 600, 5),
                    ("Arm B within one tau_M", 200, 7),
                    ("Arm B pooled over tau_M", 800, 7)]:
    print(f"{lab:44}{r_:>9}{s_:>7}{r_*s_:>8,}{K/math.sqrt(r_)/math.sqrt(s_):>8.4f}")
