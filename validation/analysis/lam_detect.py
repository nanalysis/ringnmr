"""Detection across all eight lambda on the 80-residue design, stringency 2.0,
and which arms lie on the accuracy/detection frontier.

The found/missed/spurious/precision figures here are ALREADY in the write-up, in
the lambda detection table kept under the superseded "detection is better than
AICc" item.  This script is an independent reproduction of all 36 of those cells
from the fit files, using the same label-free weight-rank matching as
gcn4_sweep.py: M.internal_motions on the fitted parameters, M.match_motions
against the truth motion set per residue-seed.  It adds recall and F1, which that
table does not carry, and the dominance analysis below.

What the dominance pass is for: the write-up calls the sweep "a frontier, not an
optimization", and that is checkable.  Scored on accuracy against spurious count
alone, only lambda 0, 2, 8 and 32 survive -- and lambda 32 then appears to
dominate lambda 16, which is the operating point the headline comparison uses.
That is an artifact of collapsing detection to one axis: it discards recall, and
lambda 32 buys its zero false positives by missing 31 more true motions than
lambda 16.  Scored on the three quantities the sweep actually trades -- accuracy,
missed, spurious -- only lambda 64 is dominated.  Both passes are printed so the
difference is visible rather than asserted.

Accuracy here is the geoRMSE ratio from lambda_rom.py (ratio-of-means), hard-coded
rather than recomputed; run lambda_rom.py to regenerate it.
"""
import sys, csv, math
sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

ROOT  = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_500_700_900_n2f")
SEEDS = list(range(10))
PARS  = ["sf2", "ss2", "tau_f", "tau_s"]
LAMS  = [0, 1, 2, 4, 8, 16, 32, 64]
DIRS  = {0: "pars110", 1: "pars111", 2: "pars112", 4: "pars113",
         8: "pars114", 16: "pars115", 32: "pars116", 64: "pars117"}
AICC  = ("pars115r1", "Conventional")

# geoRMSE ratio to AICc, ratio-of-means, from lambda_rom.py
GEO = {0: 0.717, 1: 0.726, 2: 0.724, 4: 0.732, 8: 0.730, 16: 0.754, 32: 0.750, 64: 0.790}

T = {}
for r in csv.DictReader((ROOT / "trial_truth.csv").open()):
    T[int(r["Residue"])] = dict(sf2=float(r["Sf2"]), ss2=float(r["Ss2"]),
        tau_f=float(r["Tau_f"]) * 1000.0, tau_s=float(r["Tau_s"]), tau_m=float(r["TauM"]))
res = sorted(T); idx = {k: i for i, k in enumerate(res)}; n = len(res)

def load(d, c, par):
    out = np.full((len(SEEDS), n), np.nan)
    for si, s in enumerate(SEEDS):
        p = ROOT / f"trial_relax_n1_s{s}" / d / "fitpars" / f"{par}.txt"
        if not p.exists():
            raise SystemExit(f"missing arm cell: {p}")
        for r in csv.DictReader(p.open()):
            k = int(r["Residue"])
            if k in idx:
                out[si, idx[k]] = float(r[c])
    return out

truth_sets = [M.internal_motions(T[k]["sf2"], T[k]["ss2"], T[k]["tau_f"],
                                 T[k]["tau_s"], T[k]["tau_m"]) for k in res]
n_true  = sum(len(t) for t in truth_sets) * len(SEEDS)
tm_true = np.array([T[k]["tau_m"] for k in res])

def detect(g, tm):
    found = missed = extra = 0
    for si in range(len(SEEDS)):
        for i in range(n):
            fm = M.internal_motions(g["sf2"][si, i], g["ss2"][si, i],
                                    g["tau_f"][si, i], g["tau_s"][si, i], tm[si, i])
            p, nm, nx = M.match_motions(truth_sets[i], fm)
            found += len(p); missed += nm; extra += nx
    prec = found / max(found + extra, 1)
    rec  = found / max(found + missed, 1)
    return found, missed, extra, prec, rec, 2 * prec * rec / max(prec + rec, 1e-9)

print(f"true motions across {len(SEEDS)} seeds x {n} residues: {n_true}\n")
print(f"{'arm':>10}{'geo':>8}{'found':>8}{'missed':>8}{'spur':>7}{'prec':>8}{'rec':>8}{'F1':>8}")
rows = {}
for lab, d, c in ([("AICc", AICC[0], AICC[1])]
                  + [(f"lam {l}", DIRS[l], "Regularization") for l in LAMS]):
    tm = load(d, c, "tau_m")
    tm = np.where(np.isfinite(tm) & (tm > 0), tm, tm_true)
    g  = {par: load(d, c, par) for par in PARS}
    f, m_, x, p, r, f1 = detect(g, tm)
    rows[lab] = dict(found=f, missed=m_, spur=x, prec=p, rec=r, f1=f1)
    geo = f"{GEO[int(lab.split()[1])]:.3f}" if lab != "AICc" else "1.000"
    print(f"{lab:>10}{geo:>8}{f:>8}{m_:>8}{x:>7}{p:>8.3f}{r:>8.3f}{f1:>8.3f}")

# ---- dominance.  An arm is dominated if another is <= on every objective and
# ---- strictly better on at least one.  All objectives are minimized.
def frontier(objs):
    pts = {l: tuple(o(l) for o in objs) for l in LAMS}
    out = {}
    for l, v in pts.items():
        dom = [k for k, w in pts.items()
               if k != l and all(a <= b for a, b in zip(w, v)) and any(a < b for a, b in zip(w, v))]
        out[l] = dom
    return out

for name, objs in (
        ("accuracy + spurious (two axes)",
         [lambda l: GEO[l], lambda l: rows[f"lam {l}"]["spur"]]),
        ("accuracy + missed + spurious (three axes)",
         [lambda l: GEO[l], lambda l: rows[f"lam {l}"]["missed"],
          lambda l: rows[f"lam {l}"]["spur"]])):
    res_d = frontier(objs)
    keep  = [l for l in LAMS if not res_d[l]]
    print(f"\n=== frontier on {name}")
    print(f"  non-dominated: {', '.join('lam ' + str(l) for l in keep)}")
    for l in LAMS:
        if res_d[l]:
            print(f"  lam {l:<2} dominated by {', '.join('lam ' + str(k) for k in res_d[l])}")

best_f1 = max(rows, key=lambda k: rows[k]["f1"])
print(f"\nhighest detection F1: {best_f1} at {rows[best_f1]['f1']:.3f}")
