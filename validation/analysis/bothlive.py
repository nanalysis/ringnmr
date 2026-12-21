"""Does the penalty earn its keep on genuinely two-timescale residues?"""
import sys; sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np, mf_figures as M

lams = sorted(M.STRINGENCY_DIRS[M.STRINGENCY])
live = M.live_masks()
both   = live["f"] & live["s"]        # 9 residues
fonly  = live["f"] & ~live["s"]
sonly  = live["s"] & ~live["f"]
print(f"both-live {int(both.sum())}   fast-only {int(fonly.sum())}   slow-only {int(sonly.sum())}")

def ratio(par, lam, mask):
    _, reg, conv, truth = M.load_grid(par, lam)
    r = np.sqrt(np.nanmean((reg[mask]  - truth[mask][:, None]) ** 2))
    c = np.sqrt(np.nanmean((conv[mask] - truth[mask][:, None]) ** 2))
    return float(r / c)

print("\nRegularization / AICc RMSE ratio by stratum (lower = better)")
for par, m, nm in (("tau_f", both, "tau_f, both-live"),
                   ("tau_f", fonly, "tau_f, fast-only"),
                   ("sf2",   both, "S2f,   both-live"),
                   ("sf2",   fonly, "S2f,   fast-only"),
                   ("tau_s", both, "tau_s, both-live"),
                   ("tau_s", sonly, "tau_s, slow-only")):
    vals = [ratio(par, l, m) for l in lams]
    best = lams[int(np.argmin(vals))]
    print(f"  {nm:20} " + " ".join(f"{v:5.3f}" for v in vals) + f"   best lam {best:g}")
print("  " + " " * 20 + " " + " ".join(f"{l:>5g}" for l in lams) + "   <- lambda")
