"""Two-field regularization vs THREE-field AICc, paired by seed.

Same residues, same seeds, same underlying noise draws -- the 2-field inputs are
a row filter of the 3-field ones -- so the pairing is exact even though the two
arms see different amounts of data. That is the point of the test: does
shrinkage on two fields match or beat discrete selection given three?
"""
import sys, csv
sys.path.insert(0,"/Users/brucejohnson/Development/nanalysis/sandbox/mffit"); sys.argv=[sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M
exec(open("/Users/brucejohnson/Development/nanalysis/ringnmr-lambdaopt/validation/analysis/twofield_analyze.py").read()
     .split("print(f\"80 residues")[0].split('"""',2)[2])

A=score(F3,"pars115r1","Conventional")        # 3-field AICc
B=score(F2,"f2L8S10","Regularization")        # 2-field regularization
C=score(F2,"f2ref","Conventional")            # 2-field AICc

print("2-field regularization vs 3-field AICc, paired by seed, 10 seeds\n")
print(f"{'parameter':10}{'3f AICc':>12}{'2f reg':>12}{'ratio':>9}{'t':>9}  unit")
logs=[]
for p in SCORED:
    r=B['per'][p]/A['per'][p]; logs.append(np.log(r.mean()))
    print(f"{p:10}{A['per'][p].mean():>12.4g}{B['per'][p].mean():>12.4g}"
          f"{r.mean():>9.3f}{t_of(r):>+9.1f}  {UNIT[p]}")
print(f"{'geo mean':10}{'':>12}{'':>12}{np.exp(np.mean(logs)):>9.3f}")

print("\ndetection, paired per seed:")
for nm,i in (("found",0),("spurious",2)):
    u=np.array([x[i] for x in A['perseed']]); v=np.array([x[i] for x in B['perseed']])
    d=v-u; sd=d.std(ddof=1)
    tt="" if sd==0 else f"   t {d.mean()/(sd/np.sqrt(len(d))):+.1f}"
    print(f"  {nm:9} 3f AICc {u.sum():4d}   2f reg {v.sum():4d}   delta {d.mean():+.1f}/seed{tt}")

print("\nrelative advantage over the AICc arm at the SAME field count:")
for lab,arm,ref in (("3 fields",score(F3,"p8st10","Regularization"),A),("2 fields",B,C)):
    g=float(np.exp(np.mean([np.log(arm['per'][p].mean()/ref['per'][p].mean()) for p in SCORED])))
    print(f"  {lab}: geoRMSE {g:.3f}   found {arm['found']} vs {ref['found']}"
          f"   F1 {arm['f1']:.3f} vs {ref['f1']:.3f}")
