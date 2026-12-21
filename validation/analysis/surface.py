import sys, csv
sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv=[sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

ROOT=Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_500_700_900_n2f")
SEEDS=list(range(5))          # grid is 5 seeds; lambda=8 row restricted to match
PARS=["sf2","ss2","tau_f","tau_s","tau_m"]
LAMS=["2","4","8","16"]; STRS=[("0.25","025"),("0.5","05"),("1.0","10"),("2.0","20")]
def arm_dir(lam,st):
    return f"p8st{st}" if lam=="8" else f"pL{lam}S{st}"

T={}
for r in csv.DictReader((ROOT/"trial_truth.csv").open()):
    T[int(r["Residue"])]=dict(sf2=float(r["Sf2"]),ss2=float(r["Ss2"]),
        tau_f=float(r["Tau_f"])*1000.0,tau_s=float(r["Tau_s"]),tau_m=float(r["TauM"]))
res=sorted(T); idx={k:i for i,k in enumerate(res)}; n=len(res)
truth_sets=[M.internal_motions(T[k]["sf2"],T[k]["ss2"],T[k]["tau_f"],T[k]["tau_s"],T[k]["tau_m"]) for k in res]
tm_true=np.array([T[k]["tau_m"] for k in res])
TRUTH={p:np.array([T[k][p] for k in res]) for p in PARS}

def load(d,c,par):
    out=np.full((len(SEEDS),n),np.nan)
    for si,s in enumerate(SEEDS):
        p=ROOT/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt"
        if not p.exists(): return None
        for r in csv.DictReader(p.open()):
            k=int(r["Residue"])
            if k in idx: out[si,idx[k]]=float(r[c])
    return out

def live_masks():
    lf=np.array([any(m[3]=="f" for m in s) for s in truth_sets])
    ls=np.array([any(m[3]=="s" for m in s) for s in truth_sets])
    return {"sf2":lf,"tau_f":lf,"ss2":ls,"tau_s":ls}
LIVE=live_masks()

def score(d,col):
    G={p:load(d,col,p) for p in PARS}
    if any(v is None for v in G.values()): return None
    tm=np.where(np.isfinite(G["tau_m"])&(G["tau_m"]>0),G["tau_m"],tm_true)
    rmse={}
    for p in ("sf2","ss2","tau_f","tau_s"):
        mask=LIVE[p]; e=G[p][:,mask]-TRUTH[p][None,mask]
        rmse[p]=float(np.sqrt(np.nanmean(e**2)))
    f=m_=x=0
    for si in range(len(SEEDS)):
        for i in range(n):
            fm=M.internal_motions(G["sf2"][si,i],G["ss2"][si,i],G["tau_f"][si,i],G["tau_s"][si,i],tm[si,i])
            pr,nm,nx=M.match_motions(truth_sets[i],fm); f+=len(pr); m_+=nm; x+=nx
    prec=f/max(f+x,1); rec=f/max(f+m_,1)
    return dict(rmse=rmse,found=f,missed=m_,spur=x,prec=prec,
                f1=2*prec*rec/max(prec+rec,1e-9))

ref=score("pars115r1","Conventional")
print(f"AICc reference ({len(SEEDS)} seeds): found {ref['found']}  missed {ref['missed']}"
      f"  spurious {ref['spur']}  precision {ref['prec']:.3f}  F1 {ref['f1']:.3f}")

grids={}
for lam in LAMS:
    for sl,st in STRS:
        s=score(arm_dir(lam,st),"Regularization")
        if s is None: continue
        geo=float(np.exp(np.mean([np.log(s["rmse"][p]/ref["rmse"][p]) for p in ("sf2","ss2","tau_f","tau_s")])))
        grids[(lam,sl)]=dict(geo=geo,**s)

def table(key,fmt,title):
    print(f"\n### {title}   (rows = lambda, cols = stringency)")
    print(f"{'':>6}"+"".join(f"{sl:>10}" for sl,_ in STRS))
    for lam in LAMS:
        row=f"{lam:>6}"
        for sl,_ in STRS:
            g=grids.get((lam,sl))
            row+=f"{format(g[key],fmt):>10}" if g else f"{'--':>10}"
        print(row)

table("geo",".3f","accuracy, geometric mean RMSE ratio to AICc (lower better)")
table("f1",".3f","detection F1 (higher better)")
table("found","d","true motions found")
table("spur","d","spurious motions")
table("prec",".3f","precision")

have=[(k,v) for k,v in grids.items()]
if have:
    bg=min(have,key=lambda kv:kv[1]["geo"]); bf=max(have,key=lambda kv:kv[1]["f1"])
    print(f"\nbest accuracy : lambda {bg[0][0]}, stringency {bg[0][1]}  -> {bg[1]['geo']:.3f} of AICc")
    print(f"best F1       : lambda {bf[0][0]}, stringency {bf[0][1]}  -> {bf[1]['f1']:.3f}")
    print(f"  cells complete: {len(grids)} of {len(LAMS)*len(STRS)}")
