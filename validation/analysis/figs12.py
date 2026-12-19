import sys; sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np, mf_figures as M

lam = M.FIG1_LSCALE

# ---- Figure S1: pooled matched internal motions, log-log slope and r
residues, truth_sets, tables = M.motion_tables(lam)
print(f"Figure S1 -- pooled matched motions, lambda = {lam:g}")
for key, name in (("Regularization", "Regularization"), ("Conventional", "AICc")):
    xs, ys = [], []
    missed = extra = 0
    for i, j, fm in tables[key]:
        pairs, nm, nx = M.match_motions(truth_sets[i], fm)
        missed += nm; extra += nx
        for (t_tau, _, _, _), (f_tau, _, _, _) in pairs:
            xs.append(t_tau); ys.append(f_tau)
    xs, ys = np.array(xs), np.array(ys)
    ok = (xs > 0) & (ys > 0)
    slope, icpt = np.polyfit(np.log10(xs[ok]), np.log10(ys[ok]), 1)
    r = float(np.corrcoef(np.log10(xs[ok]), np.log10(ys[ok]))[0, 1])
    print(f"  {name:15} n pairs {ok.sum():4d}   log-log slope {slope:.3f}   r {r:.3f}"
          f"   (missed {missed}, extra {extra})")

# ---- Figure S2: by-label tau_f slope on the complex stratum
masks, _ = M.strata_masks()
cx = masks["complex"]
_, reg, conv, truth = M.load_grid("tau_f", lam)
t = np.repeat(truth[cx][:, None], reg.shape[1], 1).ravel()
print(f"\nFigure S2 -- by-label tau_f slope, complex stratum (n = {int(cx.sum())})")
for name, arr in (("Regularization", reg), ("AICc", conv)):
    s, ic = M.ols_slope(t, arr[cx].ravel())
    print(f"  {name:15} slope {s:.3f}   intercept {ic:+.1f} ps")

# ---- Figure 1 reference: resolvable (live-fast) subset
live = M.live_masks()
f = live["f"]
tf = np.repeat(truth[f][:, None], reg.shape[1], 1).ravel()
print(f"\nFigure 1 reference -- live-fast subset (n = {int(f.sum())})")
for name, arr in (("Regularization", reg), ("AICc", conv)):
    s, ic = M.ols_slope(tf, arr[f].ravel())
    print(f"  {name:15} slope {s:.3f}   intercept {ic:+.1f} ps")
