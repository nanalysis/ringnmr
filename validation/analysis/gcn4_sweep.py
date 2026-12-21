"""GCN4 lambda sweep: RMSE ratio to AICc by region, and detection across lambda.

NOTE: the ratios here are the 'pooled' aggregation -- sqrt(nanmean(...)) over
seeds AND residues. The write-up's GCN4 tables are ratio-of-means and no longer
match this output. Use gcn4_rom.py for the tables as published; it keeps a pooled
column that reproduces this script. See pooled_check.py for all three.
"""
import sys, csv, math
sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

ROOT = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/gcn4sim")
SEEDS = list(range(10))
PARS = ["sf2", "ss2", "tau_f", "tau_s"]
# lambda -> (dir, column).  At lambda = 0 this build writes the unpenalized
# fit to '2sf Control' and leaves 'Regularization' degenerate at Sf2 = 1.
LAMS = [(0.0, "g0", "2sf Control"), (4.0, "g4", "Regularization"),
        (8.0, "g8", "Regularization"), (16.0, "g16", "Regularization"),
        (32.0, "g32", "Regularization")]
LAMS = [(l, d, c) for l, d, c in LAMS
        if len(list(ROOT.glob(f"trial_relax_n1_s*/{d}/fitpars/tau_f.txt"))) == len(SEEDS)]

T = {}
for r in csv.DictReader((ROOT / "trial_truth.csv").open()):
    T[int(r["Residue"])] = dict(sf2=float(r["Sf2"]), ss2=float(r["Ss2"]),
        tau_f=float(r["Tau_f"])*1000.0, tau_s=float(r["Tau_s"]), tau_m=float(r["TauM"]))
res = sorted(T); idx = {k: i for i, k in enumerate(res)}; n = len(res)
live = {"f": np.zeros(n, bool), "s": np.zeros(n, bool)}
for k in res:
    t = T[k]
    for _, _, _, c in M.internal_motions(t["sf2"], t["ss2"], t["tau_f"], t["tau_s"], t["tau_m"]):
        live[c][idx[k]] = True
STRAT = {"sf2": live["f"], "tau_f": live["f"], "ss2": live["s"], "tau_s": live["s"]}

def load(d, c, par):
    out = np.full((len(SEEDS), n), np.nan)
    for si, s in enumerate(SEEDS):
        p = ROOT / f"trial_relax_n1_s{s}" / d / "fitpars" / f"{par}.txt"
        for r in csv.DictReader(p.open()):
            k = int(r["Residue"])
            if k in idx:
                out[si, idx[k]] = float(r[c])
    return out

AICC = {par: load("g16", "Conventional", par) for par in PARS}
BAG  = {par: load("g16", "Bagging", par) for par in PARS}
REG  = {(l, par): load(d, c, par) for l, d, c in LAMS for par in PARS}

# sanity: a degenerate arm shows Sf2 pinned at 1.0
print("sanity check - fraction of Sf2 values exactly 1.0 (degenerate if ~1.00):")
for l, d, c in LAMS:
    v = REG[(l, "sf2")]
    print(f"  lambda {l:5g}  {d:4} '{c}'  frac(Sf2==1) = {np.mean(v == 1.0):.3f}")

rnum = np.array(res)
REGION = {"all 49": np.ones(n, bool),
          "basic 3-25": (rnum >= 3) & (rnum <= 25),
          "folded 26-55": (rnum >= 26) & (rnum <= 55)}

def rmse(a, mask, tv):
    return float(np.sqrt(np.nanmean((a[:, mask] - tv) ** 2)))

for rlabel, rmask in REGION.items():
    print(f"\n=== {rlabel}: RMSE ratio to AICc across lambda")
    hdr = f"{'par':7}{'n':>4}" + "".join(f"{'l='+str(int(l)):>9}" for l, _, _ in LAMS) + f"{'Bag':>9}"
    print(hdr)
    for par in PARS:
        mask = STRAT[par] & rmask
        if mask.sum() < 3:
            continue
        tv = np.array([T[k][par] for k in res])[mask]
        a0 = rmse(AICC[par], mask, tv)
        cells = "".join(f"{rmse(REG[(l, par)], mask, tv)/a0:>9.3f}" for l, _, _ in LAMS)
        cells += f"{rmse(BAG[par], mask, tv)/a0:>9.3f}"
        print(f"{par:7}{int(mask.sum()):>4}{cells}")

# geometric mean across the four parameters, per region
print("\n=== geometric mean of the four ratios")
print(f"{'region':14}" + "".join(f"{'l='+str(int(l)):>9}" for l, _, _ in LAMS) + f"{'Bag':>9}")
for rlabel, rmask in REGION.items():
    gm = []
    for l, _, _ in LAMS:
        rr = []
        for par in PARS:
            mask = STRAT[par] & rmask
            if mask.sum() < 3: continue
            tv = np.array([T[k][par] for k in res])[mask]
            rr.append(rmse(REG[(l, par)], mask, tv) / rmse(AICC[par], mask, tv))
        gm.append(math.exp(sum(math.log(x) for x in rr) / len(rr)))
    rr = []
    for par in PARS:
        mask = STRAT[par] & rmask
        if mask.sum() < 3: continue
        tv = np.array([T[k][par] for k in res])[mask]
        rr.append(rmse(BAG[par], mask, tv) / rmse(AICC[par], mask, tv))
    bg = math.exp(sum(math.log(x) for x in rr) / len(rr))
    print(f"{rlabel:14}" + "".join(f"{g:>9.3f}" for g in gm) + f"{bg:>9.3f}")

# detection across lambda
print("\n=== motion detection across lambda (label-free, weight-rank matched)")
print(f"{'arm':12}{'found':>8}{'missed':>8}{'spurious':>10}{'precision':>11}{'F1':>8}")
truth_sets = [M.internal_motions(T[k]["sf2"], T[k]["ss2"], T[k]["tau_f"],
                                 T[k]["tau_s"], T[k]["tau_m"]) for k in res]
tm_true = np.array([T[k]["tau_m"] for k in res])
def detect(get, tm):
    found = missed = extra = 0
    for si in range(len(SEEDS)):
        for i in range(n):
            fm = M.internal_motions(get["sf2"][si, i], get["ss2"][si, i],
                                    get["tau_f"][si, i], get["tau_s"][si, i], tm[si, i])
            p, nm, nx = M.match_motions(truth_sets[i], fm)
            found += len(p); missed += nm; extra += nx
    prec = found / max(found + extra, 1); rec = found / max(found + missed, 1)
    return found, missed, extra, prec, 2*prec*rec/max(prec+rec, 1e-9)
for l, d, c in LAMS:
    tm = load(d, c, "tau_m"); tm = np.where(np.isfinite(tm) & (tm > 0), tm, tm_true)
    g = {par: REG[(l, par)] for par in PARS}
    f, m_, x, p, f1 = detect(g, tm)
    print(f"{'lambda '+str(int(l)):12}{f:>8}{m_:>8}{x:>10}{p:>11.3f}{f1:>8.3f}")
for lab, g, col in (("AICc", AICC, "Conventional"), ("Bagging", BAG, "Bagging")):
    tm = load("g16", col, "tau_m"); tm = np.where(np.isfinite(tm) & (tm > 0), tm, tm_true)
    f, m_, x, p, f1 = detect(g, tm)
    print(f"{lab:12}{f:>8}{m_:>8}{x:>10}{p:>11.3f}{f1:>8.3f}")
