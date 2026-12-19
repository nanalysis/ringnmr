import sys, csv, math
sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

ROOT = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/gcn4sim")
TRUTH = ROOT / "trial_truth.csv"
SEEDS = list(range(10))
DIR = "g16"
METH = ["Regularization", "Bagging", "Conventional"]
PARS = ["sf2", "ss2", "tau_f", "tau_s"]

# ---- truth
T = {}
for r in csv.DictReader(TRUTH.open()):
    k = int(r["Residue"])
    T[k] = dict(sf2=float(r["Sf2"]), ss2=float(r["Ss2"]),
                tau_f=float(r["Tau_f"]) * 1000.0,   # ns -> ps
                tau_s=float(r["Tau_s"]),            # ns
                tau_m=float(r["TauM"]))             # ns
res = sorted(T)
idx = {k: i for i, k in enumerate(res)}
n = len(res)

live = {"f": np.zeros(n, bool), "s": np.zeros(n, bool)}
for k in res:
    t = T[k]
    for tau_ps, amp, w, chan in M.internal_motions(
            t["sf2"], t["ss2"], t["tau_f"], t["tau_s"], t["tau_m"]):
        live[chan][idx[k]] = True
both = live["f"] & live["s"]
print(f"residues {n}; live-fast {live['f'].sum()}, live-slow {live['s'].sum()}, "
      f"both {both.sum()} ({100*both.sum()/n:.0f}%), neither {(~live['f'] & ~live['s']).sum()}")

STRAT = {"sf2": live["f"], "tau_f": live["f"], "ss2": live["s"], "tau_s": live["s"]}

# ---- fits: F[par][method] = (nseed, n) array
def read(par, seed):
    p = ROOT / f"trial_relax_n1_s{seed}" / DIR / "fitpars" / f"{par}.txt"
    out = {m: np.full(n, np.nan) for m in METH}
    for r in csv.DictReader(p.open()):
        k = int(r["Residue"])
        if k not in idx:
            continue
        for m in METH:
            out[m][idx[k]] = float(r[m])
    return out

F = {par: {m: np.array([read(par, s)[m] for s in SEEDS]) for m in METH}
     for par in PARS}
S2 = {m: F["sf2"][m] * F["ss2"][m] for m in METH}
s2_true = np.array([T[k]["sf2"] * T[k]["ss2"] for k in res])

# ---- 1. accuracy on live strata
print("\n=== RMSE on live strata, ratio to AICc (Conventional)")
print(f"{'par':6}{'n':>4}{'Reg':>11}{'Bag':>11}{'AICc':>11}{'Reg/AICc':>11}{'Bag/AICc':>11}")
for par in PARS:
    mask = STRAT[par]
    tv = np.array([T[k][par] for k in res])[mask]
    rms = {}
    for m in METH:
        d = F[par][m][:, mask] - tv
        rms[m] = float(np.sqrt(np.nanmean(d ** 2)))
    print(f"{par:6}{int(mask.sum()):>4}{rms['Regularization']:>11.4g}"
          f"{rms['Bagging']:>11.4g}{rms['Conventional']:>11.4g}"
          f"{rms['Regularization']/rms['Conventional']:>11.3f}"
          f"{rms['Bagging']/rms['Conventional']:>11.3f}")

# ---- 2. spurious residue-to-residue scatter of the error profile
# only pairs that are genuinely adjacent in sequence (the file has gaps)
adj = [(i, i + 1) for i in range(n - 1) if res[i + 1] - res[i] == 1]
print(f"\n=== error-profile roughness, ratio to AICc, paired over {len(SEEDS)} seeds"
      f"  ({len(adj)} adjacent-residue pairs in sequence)")
print(f"{'par':6}{'pairs':>7}{'Bag/AICc':>20}{'Reg/AICc':>20}")

def rough(err, pairs):
    v = [abs(err[j] - err[i]) for i, j in pairs
         if np.isfinite(err[i]) and np.isfinite(err[j])]
    return float(np.mean(v)) if v else np.nan

rows = [("S2", s2_true, S2, np.ones(n, bool))]
rows += [(par, np.array([T[k][par] for k in res]), F[par], STRAT[par]) for par in PARS]
for name, tv, data, mask in rows:
    pairs = [(i, j) for i, j in adj if mask[i] and mask[j]]
    if len(pairs) < 3:
        print(f"{name:6}{len(pairs):>7}   too few adjacent pairs in stratum")
        continue
    cells = []
    for m in ("Bagging", "Regularization"):
        ratios = []
        for si in range(len(SEEDS)):
            rc = rough(data["Conventional"][si] - tv, pairs)
            rm = rough(data[m][si] - tv, pairs)
            ratios.append(rm / rc)
        a = np.array(ratios)
        t = (a.mean() - 1.0) / (a.std(ddof=1) / math.sqrt(len(a)))
        cells.append(f"{a.mean():.3f} ± {a.std(ddof=1):.3f} (t {t:+.1f})")
    print(f"{name:6}{len(pairs):>7}{cells[0]:>26}{cells[1]:>26}")

# ---- 3. S2 profile roughness vs the truth's own
print("\n=== S2 backbone-profile roughness (truth's own roughness = reference)")
rt = rough(s2_true, adj)
print(f"truth {rt:.4f}")
for m in METH:
    per = np.array([rough(S2[m][si], adj) for si in range(len(SEEDS))])
    exc = per - rt
    t = exc.mean() / (exc.std(ddof=1) / math.sqrt(len(exc)))
    rmse = float(np.sqrt(np.nanmean((S2[m] - s2_true) ** 2)))
    print(f"{m:16} {per.mean():.4f}  excess {exc.mean():+.4f} ± {exc.std(ddof=1):.4f}"
          f"  (t {t:+.1f})   RMSE(S2) {rmse:.4f}")

# ---- 4. label-free motion detection (weight-rank matching, never reads truth values)
print("\n=== motion detection over 10 seeds (truth has "
      f"{sum(len(M.internal_motions(T[k]['sf2'], T[k]['ss2'], T[k]['tau_f'], T[k]['tau_s'], T[k]['tau_m'])) for k in res) * len(SEEDS)} resolvable motions)")
print(f"{'method':16}{'found':>8}{'missed':>8}{'spurious':>10}{'precision':>11}{'F1':>8}")
truth_sets = [M.internal_motions(T[k]["sf2"], T[k]["ss2"], T[k]["tau_f"],
                                 T[k]["tau_s"], T[k]["tau_m"]) for k in res]
# each method's own fitted tau_m, falling back to truth where it is not finite
TM = {m: np.array([read("tau_m", s)[m] for s in SEEDS]) for m in METH}
tm_true = np.array([T[k]["tau_m"] for k in res])
for m in METH:
    tmF = np.where(np.isfinite(TM[m]), TM[m], tm_true)
    found = missed = extra = 0
    for si in range(len(SEEDS)):
        for i in range(n):
            fm = M.internal_motions(F["sf2"][m][si, i], F["ss2"][m][si, i],
                                    F["tau_f"][m][si, i], F["tau_s"][m][si, i],
                                    tmF[si, i])
            p, nm, nx = M.match_motions(truth_sets[i], fm)
            found += len(p); missed += nm; extra += nx
    prec = found / max(found + extra, 1)
    rec = found / max(found + missed, 1)
    f1 = 2 * prec * rec / max(prec + rec, 1e-9)
    print(f"{m:16}{found:>8}{missed:>8}{extra:>10}{prec:>11.3f}{f1:>8.3f}")
