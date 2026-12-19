"""Recovery: product form vs Clore three-Lorentzian form, same lambda."""
import numpy as np, csv, sys
from pathlib import Path
R = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_500_700_900_n2f")
SEEDS = range(10); PARS = ["tau_f","sf2","tau_s","ss2"]
METHODS = ["Regularization","Conventional"]

def grab(par, d, m):
    v, t = [], None
    for s in SEEDS:
        rows = list(csv.DictReader((R/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt").open()))
        v.append([float(r[m]) for r in rows])
        if t is None: t = np.array([float(r["Simulated"]) for r in rows])
    return np.array(v), t

def ccc(x, y):
    mx, my = x.mean(), y.mean()
    sx, sy = x.var(), y.var()
    return 2*np.mean((x-mx)*(y-my)) / (sx + sy + (mx-my)**2)

def report(dirs):
    print(f"{'par':7}{'method':15}{'n':>4}" + "".join(f"{d:>14}" for d in dirs) + f"{'ratio':>8}")
    for par in PARS:
        for m in METHODS:
            vals, truth = {}, None
            for d in dirs:
                v, t = grab(par, d, m); vals[d] = v; truth = t
            live = truth > 0
            rm = {}
            for d in dirs:
                v = vals[d][:, live]; tt = truth[live]
                rm[d] = float(np.sqrt(np.mean((v - tt[None, :])**2)))
            a, b = rm[dirs[0]], rm[dirs[1]]
            print(f"{par:7}{m:15}{live.sum():4d}" + "".join(f"{rm[d]:14.5g}" for d in dirs)
                  + f"{b/a:8.3f}")

    print("\ntau_f recovery on live-fast residues (slope of fitted on true, and CCC)")
    for m in METHODS:
        for d in dirs:
            v, t = grab("tau_f", d, m)
            live = t > 0
            x = np.repeat(t[live][None, :], len(list(SEEDS)), 0).ravel()
            y = v[:, live].ravel()
            ok = np.isfinite(x) & np.isfinite(y)
            slope = np.polyfit(x[ok], y[ok], 1)[0]
            print(f"  {m:15} {d:14} slope {slope:6.3f}   CCC {ccc(x[ok], y[ok]):6.3f}")

    print("\nchannel relabelling: truth slow-only (tau_f=0, tau_s>0), fit puts it in fast")
    for m in METHODS:
        for d in dirs:
            tf, t_tf = grab("tau_f", d, m)
            ts, t_ts = grab("tau_s", d, m)
            slow_only = (t_tf == 0) & (t_ts > 0)
            mis = ((tf[:, slow_only] > 1.0) & (ts[:, slow_only] <= 1e-9)).sum()
            print(f"  {m:15} {d:14} {mis:4d} of {slow_only.sum()*len(list(SEEDS))} residue-seeds")

if __name__ == "__main__":
    report([sys.argv[1], sys.argv[2]])
