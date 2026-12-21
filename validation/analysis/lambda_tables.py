import sys; sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
"""Ratio table and lambda table, scored on the live strata, truth from trial_truth.csv.

NOTE: the ratios here are the 'decomp' aggregation (mf_figures.mse_decomp()[2]).
The write-up's lambda table is ratio-of-means and no longer matches this output --
it runs ~0.035 below these. Use lambda_rom.py for the table as published; it keeps
a decomp column that reproduces this script. See pooled_check.py for all three.
"""
import sys, numpy as np
sys.argv = [sys.argv[0]]
import mf_figures as M

PARS  = ["tau_s", "tau_f", "ss2", "sf2"]
NAME  = {"tau_s": "tau_s", "tau_f": "tau_f", "ss2": "S2s", "sf2": "S2f"}
live  = M.live_masks()
lams  = sorted(M.STRINGENCY_DIRS[M.STRINGENCY])

def rmse(arr, truth, mask):
    return float(np.sqrt(M.mse_decomp(arr, truth, mask)[2]))

print("live strata (truth from trial_truth.csv):",
      f"{int(live['f'].sum())} live-fast, {int(live['s'].sum())} live-slow, of 80\n")

print("=" * 72)
print(f"RATIO TABLE  (lambda = {M.FIG2_MARK:g}, stringency {M.STRINGENCY:g})")
print("=" * 72)
print(f"{'par':8}{'n':>5}{'Regularization':>18}{'AICc':>14}{'ratio':>9}")
for par in PARS:
    m = live[M.PAR_MODE[par]]
    _, reg, conv, truth = M.load_grid(par, M.FIG2_MARK)
    r, c = rmse(reg, truth, m), rmse(conv, truth, m)
    unit = M.UNITS[par]
    fmt = (lambda v: f"{v:.4g} {unit}") if unit else (lambda v: f"{v:.4f}")
    print(f"{NAME[par]:8}{int(m.sum()):>5}{fmt(r):>18}{fmt(c):>14}{r/c:>9.3f}")

print()
print("=" * 72)
print("LAMBDA TABLE  (Regularization RMSE / AICc RMSE, live strata)")
print("=" * 72)
hdr = f"{'par':8}" + "".join(f"{l:>8g}" for l in lams)
print(hdr)
rows = {}
for par in PARS:
    m = live[M.PAR_MODE[par]]
    _, _, conv, truth = M.load_grid(par, lams[0])      # AICc is lambda-independent
    c = rmse(conv, truth, m)
    vals = []
    for lam in lams:
        _, reg, _, truth_l = M.load_grid(par, lam)
        vals.append(rmse(reg, truth_l, m) / c)
    rows[par] = vals
    print(f"{NAME[par]:8}" + "".join(f"{v:>8.3f}" for v in vals))
geo = [float(np.exp(np.mean([np.log(rows[p][i]) for p in PARS]))) for i in range(len(lams))]
print(f"{'geo':8}" + "".join(f"{v:>8.3f}" for v in geo))
best = int(np.argmin(geo))
print(f"\nbest geometric mean: lambda = {lams[best]:g} at {geo[best]:.3f}")
