"""Is the interior optimum in label-free J error real? Paired per-fit tests."""
import sys; sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np, mf_figures as M

lams = sorted(M.STRINGENCY_DIRS[M.STRINGENCY])
J = {lam: np.asarray(M.j_fidelity(lam)["Regularization"], float) for lam in lams}
Jc = np.asarray(M.j_fidelity(lams[0])["Conventional"], float)

def paired(a, b, label):
    """Wilcoxon-style sign test + bootstrap CI on the median difference."""
    ok = np.isfinite(a) & np.isfinite(b)
    d = a[ok] - b[ok]
    n = d.size
    wins = int((d < 0).sum()); losses = int((d > 0).sum())
    # normal approx sign test
    z = (wins - losses) / np.sqrt(wins + losses) if (wins + losses) else 0.0
    rng = np.random.default_rng(7)
    boot = [np.median(d[rng.integers(0, n, n)]) for _ in range(2000)]
    lo, hi = np.percentile(boot, [2.5, 97.5])
    print(f"  {label:34} median diff {np.median(d):+6.3f}%  "
          f"[{lo:+.3f}, {hi:+.3f}]  better in {wins}/{wins+losses}  z {z:+.1f}")

print("Paired per-fit J error, 800 fits.  Negative = first arm better.")
paired(J[8.0],  J[0.0],  "lambda 8  vs lambda 0")
paired(J[8.0],  J[16.0], "lambda 8  vs lambda 16")
paired(J[4.0],  J[0.0],  "lambda 4  vs lambda 0")
paired(J[16.0], J[0.0],  "lambda 16 vs lambda 0")
paired(J[8.0],  Jc,      "lambda 8  vs AICc")
paired(J[0.0],  Jc,      "lambda 0  vs AICc")

print("\n=== unconditional tau_f accuracy: scored on truth-live OR fit-declared")
print("    (a fit that invents a fast mode is charged the full error)")
print(f"{'lam':>5}{'n scored':>10}{'RMSE reg':>11}{'RMSE AICc':>11}{'ratio':>8}")
live = M.live_masks()
for lam in lams:
    _, reg, conv, truth = M.load_grid("tau_f", lam)
    _, rsf, _, tsf = M.load_grid("sf2", lam)
    T = np.repeat(truth[:, None], reg.shape[1], 1)
    declared_r = (reg > 1.0) & (reg < 150.0) & ((1.0 - rsf) > 0.02)
    truth_live = np.repeat(live["f"][:, None], reg.shape[1], 1)
    sel = truth_live | declared_r
    err_r = np.sqrt(np.nanmean((reg[sel] - T[sel]) ** 2))
    # AICc scored on its own union, same construction
    _, _, csf, _ = M.load_grid("sf2", lam)
    declared_c = (conv > 1.0) & (conv < 150.0) & ((1.0 - csf) > 0.02)
    selc = truth_live | declared_c
    err_c = np.sqrt(np.nanmean((conv[selc] - T[selc]) ** 2))
    print(f"{lam:>5g}{int(sel.sum()):>10d}{err_r:>11.2f}{err_c:>11.2f}{err_r/err_c:>8.3f}")
