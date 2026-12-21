"""Reported bootstrap error vs across-seed SD, baseline vs route-1.

The across-seed SD at fixed truth is pure sampling variance, which is exactly
what the bootstrap error is meant to estimate, so the ratio should sit at 1.
"""
import numpy as np, csv, sys
from pathlib import Path

ROOT = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_500_700_900_n2f")
NOISE = "1"
PARS = ["tau_f", "sf2", "tau_s", "ss2"]
METHODS = ["Regularization", "Bagging", "Conventional"]

def load(par, parsdir, seeds):
    out = {m: ([], []) for m in METHODS}; truth = None
    for s in seeds:
        p = ROOT / f"trial_relax_n{NOISE}_s{s}" / parsdir / "fitpars" / f"{par}.txt"
        rows = list(csv.DictReader(p.open()))
        for m in METHODS:
            out[m][0].append([float(r[m]) for r in rows])
            out[m][1].append([float(r[m + "-err"]) for r in rows])
        if truth is None:
            truth = np.array([float(r["Simulated"]) for r in rows])
    return {m: (np.array(v[0]), np.array(v[1])) for m, v in out.items()}, truth

def ratios(parsdir, seeds):
    res = {}
    for par in PARS:
        d, truth = load(par, parsdir, seeds)
        live = truth > 0
        for m in METHODS:
            fit, err = d[m]
            f, e = fit[:, live], err[:, live]
            ok = (f > 0).all(axis=0) & (e > 0).all(axis=0)
            if ok.sum() < 3:
                res[(par, m)] = (np.nan, 0); continue
            sd = f[:, ok].std(axis=0, ddof=1)
            me = np.median(e[:, ok], axis=0)
            res[(par, m)] = (float(np.median(me / sd)), int(ok.sum()))
    return res

if __name__ == "__main__":
    base, new = sys.argv[1], sys.argv[2]
    seeds = [int(x) for x in sys.argv[3].split(",")]
    b, n = ratios(base, seeds), ratios(new, seeds)
    print(f"median (reported err / across-seed SD), {len(seeds)} seeds")
    print(f"{'par':6} {'method':15} {'n':>4} {base:>10} {new:>10} {'gain':>7}")
    gains = []
    for par in PARS:
        for m in METHODS:
            rb, nb = b[(par, m)]; rn, nn = n[(par, m)]
            g = rn / rb if rb and np.isfinite(rb) and np.isfinite(rn) else np.nan
            if np.isfinite(g): gains.append(g)
            print(f"{par:6} {m:15} {nn:4d} {rb:10.3f} {rn:10.3f} {g:7.3f}")
    print(f"\nmean gain {np.mean(gains):.3f}  (predicted 2.00 = 4/3 x sqrt(9/4))")
