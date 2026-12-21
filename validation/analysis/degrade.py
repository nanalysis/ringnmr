"""SUPERSEDED -- kept only as the record of a retracted calculation.

This script averages the PER-SEED RATIOS. Every other scorer here, and the
geoRMSE column throughout the write-up, uses the RATIO OF PER-SEED MEANS. The
two differ: on the 3f -> 2f degradation they give 1.050 vs 1.037 for AICc and
1.050 vs 1.013 for regularization, which is the difference between "AICc and
regularization degrade identically" and "regularization degrades least". The
first of those was reported and then retracted.

conv_check.py demonstrates the discrepancy and shows that ratio-of-means is the
convention in force (it alone reproduces the published 0.727 and 0.988).

Use fieldpair_analyze.py instead. Do not take numbers from this file.
"""
import sys
sys.path.insert(0,"/Users/brucejohnson/Development/nanalysis/sandbox/mffit"); sys.argv=[sys.argv[0]]
import numpy as np, csv
from pathlib import Path
import mf_figures as M
exec(open("/Users/brucejohnson/Development/nanalysis/ringnmr-lambdaopt/validation/analysis/twofield_analyze.py").read()
     .split("print(f\"80 residues")[0].split('"""',2)[2])

PAIRS=[("AICc",           (F3,"pars115r1","Conventional"), (F2,"f2ref","Conventional")),
       ("bagging",        (F3,"pars115r1","Bagging"),      (F2,"f2ref","Bagging")),
       ("regularization", (F3,"p8st10","Regularization"),  (F2,"f2L8S10","Regularization"))]

print("Absolute degradation from dropping the 700 MHz field, paired by seed.")
print("ratio = 2-field RMSE / 3-field RMSE for that same selector; >1 = worse.\n")
print(f"{'selector':16}{'sf2':>9}{'ss2':>9}{'tau_f':>9}{'tau_s':>9}{'geo':>9}   found 3f->2f")
for lab,three,two in PAIRS:
    a=score(*three); b=score(*two)
    rs=[]; cells=[]
    for p in SCORED:
        r=b['per'][p]/a['per'][p]; rs.append(np.log(r.mean()))
        cells.append(f"{r.mean():>9.3f}")
    print(f"{lab:16}{''.join(cells)}{np.exp(np.mean(rs)):>9.3f}   "
          f"{a['found']:4d} -> {b['found']:4d}  ({b['found']-a['found']:+d})")
    ts=[f"{p} t{t_of(b['per'][p]/a['per'][p]):+.1f}" for p in SCORED]
    print(f"{'':16}{'   '.join(ts)}")
