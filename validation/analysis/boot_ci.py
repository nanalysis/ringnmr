import sys; sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np, mf_figures as M

rng = np.random.default_rng(20261218)
B = 4000
lam = M.FIG2_MARK
live = M.live_masks(); strata, _ = M.strata_masks()
cplx = np.flatnonzero(strata["complex"])
fast = np.flatnonzero(live["f"])

G = {p: M.load_grid(p, lam) for p in ("tau_s", "tau_f", "ss2", "sf2")}

def ratio(par, idx):
    _, reg, conv, truth = G[par]
    r = np.sqrt(np.nanmean((reg[idx] - truth[idx][:, None]) ** 2))
    c = np.sqrt(np.nanmean((conv[idx] - truth[idx][:, None]) ** 2))
    return float(r / c)

def slope_diff(idx):
    _, reg, conv, truth = G["tau_f"]
    t = np.repeat(truth[idx][:, None], reg.shape[1], 1).ravel()
    sr = M.ols_slope(t, reg[idx].ravel())[0]
    sc = M.ols_slope(t, conv[idx].ravel())[0]
    return float(sr - sc)

def geo(idx):
    return float(np.exp(np.mean([np.log(ratio(p, idx)) for p in
                                ("tau_s", "tau_f", "ss2", "sf2")])))

def ci(fn, base_idx, label, point):
    vals = []
    for _ in range(B):
        samp = rng.choice(base_idx, size=len(base_idx), replace=True)
        try:
            v = fn(samp)
            if np.isfinite(v):
                vals.append(v)
        except Exception:
            pass
    lo, hi = np.percentile(vals, [2.5, 97.5])
    print(f"  {label:42}{point:>8.3f}   {lo:.2f} to {hi:.2f}")

print(f"residue bootstrap, B = {B}, lambda = {lam:g}, complex n = {len(cplx)}, live-fast n = {len(fast)}")
print(f"  {'endpoint':42}{'value':>8}   95% CI")
ci(geo, cplx, "geometric mean of the four complex ratios", geo(cplx))
for par, nm in (("tau_s", "complex tau_s ratio"), ("tau_f", "complex tau_f ratio"),
                ("sf2", "complex S2f ratio"), ("ss2", "complex S2s ratio")):
    ci(lambda i, p=par: ratio(p, i), cplx, nm, ratio(par, cplx))
ci(slope_diff, fast, "tau_f recovery slope, reg - AICc", slope_diff(fast))
