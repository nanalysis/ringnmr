import sys; sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np, mf_figures as M

lam = M.FIG2_MARK
residues, truth_sets, tables = M.motion_tables(lam)
nres = len(truth_sets)

# matched motions per residue, per method
found = {}
for name, rows in tables.items():
    per = np.zeros(nres)
    for i, j, fit_m in rows:
        pairs, missed, extra = M.match_motions(truth_sets[i], fit_m)
        per[i] += len(pairs)
    found[name] = per

diff = found["Regularization"] - found["Conventional"]
print(f"total found: Reg {found['Regularization'].sum():.0f}  "
      f"AICc {found['Conventional'].sum():.0f}  diff {diff.sum():.0f}")

rng = np.random.default_rng(20261218)
idx = np.arange(nres)
vals = [diff[rng.choice(idx, nres, replace=True)].sum() for _ in range(4000)]
lo, hi = np.percentile(vals, [2.5, 97.5])
print(f"residue-bootstrap 95% CI on (reg - AICc) found motions: {lo:.0f} to {hi:.0f}")
print(f"bootstrap SD: {np.std(vals):.1f} motions")
