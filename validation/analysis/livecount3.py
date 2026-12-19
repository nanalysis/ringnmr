"""Channel detection, correct units: tau_f in ps, tau_s in ns."""
import numpy as np, csv
from pathlib import Path
R = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_500_700_900_n2f")
SEEDS = list(range(10)); NS = len(SEEDS)

def grab(par, d, m):
    v, t = [], None
    for s in SEEDS:
        rows = list(csv.DictReader((R/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt").open()))
        v.append([float(r[m]) for r in rows])
        if t is None: t = np.array([float(r["Simulated"]) for r in rows])
    return np.array(v), t

AMP = 0.02
def live(tau, s2, lo, hi):
    return (tau > lo) & (tau < hi) & ((1.0 - s2) > AMP)

for d in ["pars115r1", "pars115clore"]:
    print(f"########## {d} ##########")
    for m in ["Regularization", "Conventional", "Bagging"]:
        tf, tft = grab("tau_f", d, m); ts, tst = grab("tau_s", d, m)
        sf, sft = grab("sf2", d, m);   ss, sst = grab("ss2", d, m)
        T = lambda a: np.repeat(a[None,:], NS, 0)
        F  = live(tf, sf, 1.0, 150.0);        S  = live(ts, ss, 0.15, 10.0)
        Ft = live(T(tft), T(sft), 1.0, 150.0); St = live(T(tst), T(sst), 0.15, 10.0)
        print(f"  --- {m}")
        for nm, fit, tru in (("FAST", F, Ft), ("SLOW", S, St)):
            tp = (fit & tru).sum(); fp = (fit & ~tru).sum(); fn = (~fit & tru).sum()
            print(f"      {nm}: truth {tru.sum():4d}  declared {fit.sum():4d}"
                  f"   TP {tp:4d}  FP {fp:4d}  FN {fn:4d}"
                  f"   sens {tp/max(tru.sum(),1):5.2f}  FPR {fp/max((~tru).sum(),1):5.2f}")
        print(f"      BOTH: truth {(Ft&St).sum():4d}  declared {(F&S).sum():4d}"
              f"   correct {(F&S&Ft&St).sum():4d}")
    print()
