"""Does lambda=0 win on anything other than conditional accuracy?"""
import sys; sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np, mf_figures as M

lams = sorted(M.STRINGENCY_DIRS[M.STRINGENCY])

print("=== detection across lambda (740 true internal motions)")
print(f"{'lam':>5}{'found':>7}{'missed':>8}{'spurious':>10}{'precision':>11}{'recall':>8}{'F1':>7}")
det = {}
for lam in lams:
    d = M.detection_counts(lam)
    f, m, s = d["Regularization"]
    prec = f / (f + s) if (f + s) else 0.0
    rec  = f / (f + m)
    f1   = 2 * prec * rec / (prec + rec)
    det[lam] = (f, m, s, prec, rec, f1)
    print(f"{lam:>5g}{f:>7d}{m:>8d}{s:>10d}{prec:>11.3f}{rec:>8.3f}{f1:>7.3f}")
f, m, s = M.detection_counts(lams[0])["Conventional"]
prec = f / (f + s); rec = f / (f + m); f1 = 2*prec*rec/(prec+rec)
print(f"{'AICc':>5}{f:>7d}{m:>8d}{s:>10d}{prec:>11.3f}{rec:>8.3f}{f1:>7.3f}")

print("\n=== spectral-density fidelity across lambda (label-free, % error in J)")
print(f"{'lam':>5}{'median':>9}{'p75':>9}{'p90':>9}")
for lam in lams:
    j = M.j_fidelity(lam)["Regularization"]
    a = np.asarray(j, float); a = a[np.isfinite(a)]
    print(f"{lam:>5g}{np.median(a):>8.2f}%{np.percentile(a,75):>8.2f}%{np.percentile(a,90):>8.2f}%")
j = M.j_fidelity(lams[0])["Conventional"]
a = np.asarray(j, float); a = a[np.isfinite(a)]
print(f"{'AICc':>5}{np.median(a):>8.2f}%{np.percentile(a,75):>8.2f}%{np.percentile(a,90):>8.2f}%")
