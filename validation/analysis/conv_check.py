"""Which averaging convention? ratio-of-means vs mean-of-per-seed-ratios."""
import sys, csv
sys.path.insert(0,"/Users/brucejohnson/Development/nanalysis/sandbox/mffit"); sys.argv=[sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M
src=open("/Users/brucejohnson/Development/nanalysis/ringnmr-lambdaopt/validation/analysis/fieldpair_analyze.py").read()
exec(src.split('S={}')[0].split('"""',2)[2])

F3=BASE/"sim_500_700_900_n2f"; F29=BASE/"sim_500_900_2field"
arms={("3f","AICc"):(F3,"pars115r1","Conventional"),
      ("3f","bag"):(F3,"pars115r1","Bagging"),
      ("3f","reg"):(F3,"p8st10","Regularization"),
      ("2f","AICc"):(F29,"f2ref","Conventional"),
      ("2f","bag"):(F29,"f2ref","Bagging"),
      ("2f","reg"):(F29,"f2L8S10","Regularization")}
S={k:score(*v) for k,v in arms.items()}

def rom(b,a,p):  # ratio of means  (cons_analyze.py / the doc's geoRMSE column)
    return b['per'][p].mean()/a['per'][p].mean()
def mor(b,a,p):  # mean of per-seed ratios (degrade.py)
    return (b['per'][p]/a['per'][p]).mean()
def g(f,b,a):
    return float(np.exp(np.mean([np.log(f(b,a,p)) for p in SCORED])))

print("Degradation 3f -> 2f(500+900), the two conventions\n")
print(f"{'selector':10}{'ratio-of-means':>16}{'mean-of-ratios':>16}   per-parameter t (unchanged)")
for sel in ("AICc","bag","reg"):
    a,b=S[("3f",sel)],S[("2f",sel)]
    ts="  ".join(f"{p} t{t_of(b['per'][p]/a['per'][p]):+.1f}" for p in SCORED)
    print(f"{sel:10}{g(rom,b,a):>16.3f}{g(mor,b,a):>16.3f}   {ts}")

print("\nSanity: the doc's headline geoRMSE/AICc column, both conventions")
print(f"{'arm':22}{'ratio-of-means':>16}{'mean-of-ratios':>16}")
for lab,k,ref in (("3f regularization",("3f","reg"),("3f","AICc")),
                  ("3f bagging",       ("3f","bag"),("3f","AICc")),
                  ("2f regularization",("2f","reg"),("2f","AICc")),
                  ("2f bagging",       ("2f","bag"),("2f","AICc"))):
    print(f"{lab:22}{g(rom,S[k],S[ref]):>16.3f}{g(mor,S[k],S[ref]):>16.3f}")
print("\nPublished values: 3f reg 0.727, 3f bagging 0.988 -> identifies the convention in force.")
