import sys, csv
sys.path.insert(0,"/Users/brucejohnson/Development/nanalysis/sandbox/mffit"); sys.argv=[sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M
ROOT=Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_500_700_900_n2f")
PARS=["sf2","ss2","tau_f","tau_s","tau_m"]
T={}
for r in csv.DictReader((ROOT/"trial_truth.csv").open()):
    T[int(r["Residue"])]=dict(sf2=float(r["Sf2"]),ss2=float(r["Ss2"]),
        tau_f=float(r["Tau_f"])*1000.0,tau_s=float(r["Tau_s"]),tau_m=float(r["TauM"]))
res=sorted(T); idx={k:i for i,k in enumerate(res)}; n=len(res)
truth=[M.internal_motions(T[k]["sf2"],T[k]["ss2"],T[k]["tau_f"],T[k]["tau_s"],T[k]["tau_m"]) for k in res]
TR={p:np.array([T[k][p] for k in res]) for p in PARS}
lf=np.array([any(m[3]=="f" for m in s) for s in truth]); ls=np.array([any(m[3]=="s" for m in s) for s in truth])
LIVE={"sf2":lf,"tau_f":lf,"ss2":ls,"tau_s":ls}
def load(d,c,par,seeds):
    out=np.full((len(seeds),n),np.nan)
    for si,s in enumerate(seeds):
        p=ROOT/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt"
        if not p.exists(): return None
        for r in csv.DictReader(p.open()):
            k=int(r["Residue"])
            if k in idx: out[si,idx[k]]=float(r[c])
    return out
def geo(d,c,seeds,mode):
    ref_d,ref_c=("pars115r1","Conventional")
    vals=[]
    for p in ("sf2","ss2","tau_f","tau_s"):
        A=load(d,c,p,seeds); B=load(ref_d,ref_c,p,seeds)
        if A is None or B is None: return None
        mk=LIVE[p]
        if mode=="pooled":
            a=np.sqrt(np.nanmean((A[:,mk]-TR[p][None,mk])**2)); b=np.sqrt(np.nanmean((B[:,mk]-TR[p][None,mk])**2))
        else:
            a=np.mean([np.sqrt(np.nanmean((A[si,mk]-TR[p][mk])**2)) for si in range(len(seeds))])
            b=np.mean([np.sqrt(np.nanmean((B[si,mk]-TR[p][mk])**2)) for si in range(len(seeds))])
        vals.append(np.log(a/b))
    return float(np.exp(np.mean(vals)))
print(f"{'arm':18}{'pooled,5':>11}{'pooled,10':>11}{'perseed,5':>11}{'perseed,10':>12}")
for lab,d in (("lam 8 str 0.25","p8st025"),("lam 4 str 0.25","pL4S025"),("lam 8 str 0.1","p8st01")):
    row=f"{lab:18}"
    for mode in ("pooled","perseed"):
        for seeds in (list(range(5)),list(range(10))):
            g=geo(d,"Regularization",seeds,mode)
            row+=f"{(f'{g:.3f}' if g else '--'):>11}"
    print(row)
