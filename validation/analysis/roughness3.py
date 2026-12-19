"""Paired-by-seed test on spurious residue-to-residue scatter."""
import sys; sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np, csv
from pathlib import Path
import mf_figures as M
R = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_500_700_900_n2f")
SEEDS = list(range(10)); METH = ["Regularization", "Bagging", "Conventional"]
SCALE = {"tau_f":1000.0,"tau_s":1.0,"sf2":1.0,"ss2":1.0}
COL = {"tau_f":"Tau_f","tau_s":"Tau_s","sf2":"Sf2","ss2":"Ss2"}
tr = list(csv.DictReader(open(R/"trial_truth.csv")))

def load(par, d):
    per = {}
    for m in METH:
        a=[]
        for s in SEEDS:
            rows=list(csv.DictReader((R/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt").open()))
            a.append([float(r[m]) for r in rows])
        per[m]=np.array(a).T
    resn=np.array([int(r["Residue"]) for r in rows])
    tmap={int(r["Residue"]):float(r[COL[par]])*SCALE[par] for r in tr}
    return per, np.array([tmap[r] for r in resn]), resn

live=M.live_masks(); PM={"tau_f":"f","sf2":"f","tau_s":"s","ss2":"s"}

def rough_seed(e, rn, keep, j):
    ok=(np.diff(rn)==1)&keep[:-1]&keep[1:]; i=np.flatnonzero(ok)
    return float(np.nanmean(np.abs(e[i+1,j]-e[i,j])))

# S2 combo
a,_,rn = load("sf2","pars115r1"); b,_,_ = load("ss2","pars115r1")
tmap={int(r["Residue"]):float(r["S2"]) for r in tr}
s2t=np.array([tmap[r] for r in rn])
sets=[("S2 (all 80)", {m:a[m]*b[m] for m in METH}, s2t, rn, np.ones(len(rn),bool))]
for par in ("sf2","tau_f","ss2","tau_s"):
    per,t,r2 = load(par,"pars115r1"); sets.append((f"{par} (live)", per, t, r2, live[PM[par]]))

print("Ratio of spurious scatter to AICc, per seed: mean +- sd, paired t over 10 seeds")
print(f"{'parameter':18}{'Bag/AICc':>18}{'t':>7}   {'Reg/AICc':>16}{'t':>7}")
for name, per, t, rn, keep in sets:
    rr={}
    for m in METH:
        e=per[m]-t[:,None]
        rr[m]=np.array([rough_seed(e,rn,keep,j) for j in range(len(SEEDS))])
    out=[]
    for m in ("Bagging","Reg"):
        k="Bagging" if m=="Bagging" else "Regularization"
        ratio=rr[k]/rr["Conventional"]
        d=rr[k]-rr["Conventional"]
        tt=d.mean()/(d.std(ddof=1)/np.sqrt(len(d)))
        out.append((ratio.mean(), ratio.std(ddof=1), tt))
    print(f"{name:18}{out[0][0]:>10.3f} ±{out[0][1]:5.3f}{out[0][2]:>7.1f}   "
          f"{out[1][0]:>9.3f} ±{out[1][1]:5.3f}{out[1][2]:>7.1f}")
