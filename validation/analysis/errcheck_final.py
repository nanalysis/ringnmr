"""Reported error vs actual across-seed SD. 1.0 = honest; <1 = optimistic.
Needs no truth: compares each method's own error bar to the scatter of its own estimates."""
import numpy as np, csv
from pathlib import Path
R = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_500_700_900_n2f")
SEEDS = list(range(10)); METH = ["Regularization", "Bagging", "Conventional"]
PARS = ["tau_f", "sf2", "tau_s", "ss2"]

def ratios(d, par, m):
    est, err = [], []
    for s in SEEDS:
        rows = list(csv.DictReader((R/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt").open()))
        est.append([float(r[m]) for r in rows])
        err.append([float(r[f"{m}-err"]) for r in rows])
    est = np.array(est); err = np.array(err)
    sd = est.std(axis=0, ddof=1)
    me = np.median(err, axis=0)
    ok = (sd > 1e-9) & np.isfinite(sd) & np.isfinite(me) & (me > 0)
    return me[ok] / sd[ok], int(ok.sum())

for d, label in (("pars115", "before route 1 (pars115)"),
                 ("pars115r1", "after route 1  (pars115r1)")):
    print(f"=== {label}: median reported-err / across-seed SD")
    print(f"{'par':8}" + "".join(f"{m:>17}" for m in METH))
    for par in PARS:
        cells = []
        for m in METH:
            r, n = ratios(d, par, m)
            cells.append(f"{np.median(r):.3f} (n={n})")
        print(f"{par:8}" + "".join(f"{c:>17}" for c in cells))
    print()
