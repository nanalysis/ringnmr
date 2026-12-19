import sys, csv
sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv=[sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M
ROOT=Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_500_700_900_n2f")
SEEDS=list(range(10)); PARS=["sf2","ss2","tau_f","tau_s","tau_m"]
ARMS=[("AICc","pars115r1","Conventional"),
      ("lam 8  str 0.1","p8st01","Regularization"),
      ("lam 8  str 0.25","p8st025","Regularization"),
      ("lam 4  str 0.25","pL4S025","Regularization")]
T={}
for r in csv.DictReader((ROOT/"trial_truth.csv").open()):
    T[int(r["Residue"])]=dict(sf2=float(r["Sf2"]),ss2=float(r["Ss2"]),
        tau_f=float(r["Tau_f"])*1000.0,tau_s=float(r["Tau_s"]),tau_m=float(r["TauM"]))
res=sorted(T); idx={k:i for i,k in enumerate(res)}; n=len(res)
truth=[M.internal_motions(T[k]["sf2"],T[k]["ss2"],T[k]["tau_f"],T[k]["tau_s"],T[k]["tau_m"]) for k in res]
tm_true=np.array([T[k]["tau_m"] for k in res])
TR={p:np.array([T[k][p] for k in res]) for p in PARS}
lf=np.array([any(m[3]=="f" for m in s) for s in truth]); ls=np.array([any(m[3]=="s" for m in s) for s in truth])
LIVE={"sf2":lf,"tau_f":lf,"ss2":ls,"tau_s":ls}
def load(d,c,par):
    out=np.full((len(SEEDS),n),np.nan)
    for si,s in enumerate(SEEDS):
        p=ROOT/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt"
        if not p.exists(): return None
        for r in csv.DictReader(p.open()):
            k=int(r["Residue"])
            if k in idx: out[si,idx[k]]=float(r[c])
    return out
R={}
for lab,d,c in ARMS:
    G={p:load(d,c,p) for p in PARS}
    if any(v is None for v in G.values()): print(f"{lab}: INCOMPLETE"); continue
    tm=np.where(np.isfinite(G["tau_m"])&(G["tau_m"]>0),G["tau_m"],tm_true)
    per={p:np.array([np.sqrt(np.nanmean((G[p][si,LIVE[p]]-TR[p][LIVE[p]])**2)) for si in range(len(SEEDS))])
         for p in ("sf2","ss2","tau_f","tau_s")}
    f=m_=x=0
    for si in range(len(SEEDS)):
        for i in range(n):
            fm=M.internal_motions(G["sf2"][si,i],G["ss2"][si,i],G["tau_f"][si,i],G["tau_s"][si,i],tm[si,i])
            pr,nm,nx=M.match_motions(truth[i],fm); f+=len(pr); m_+=nm; x+=nx
    prec=f/max(f+x,1); rec=f/max(f+m_,1)
    R[lab]=dict(per=per,found=f,missed=m_,spur=x,prec=prec,f1=2*prec*rec/max(prec+rec,1e-9))
ref=R["AICc"]
print(f"{'arm':18}{'found':>7}{'missed':>8}{'spur':>6}{'prec':>8}{'F1':>8}{'geoRMSE/AICc':>14}")
for lab in R:
    s=R[lab]
    geo=float(np.exp(np.mean([np.log(s['per'][p].mean()/ref['per'][p].mean()) for p in ('sf2','ss2','tau_f','tau_s')])))
    print(f"{lab:18}{s['found']:>7}{s['missed']:>8}{s['spur']:>6}{s['prec']:>8.3f}{s['f1']:>8.3f}{geo:>14.3f}")
print("\npaired by seed, ratio of RMSE to AICc (10 seeds):")
for lab in ("lam 8  str 0.1","lam 8  str 0.25","lam 4  str 0.25"):
    if lab not in R: continue
    out=[]
    for p in ("sf2","ss2","tau_f","tau_s"):
        r=R[lab]['per'][p]/ref['per'][p]
        t=(r.mean()-1)/(r.std(ddof=1)/np.sqrt(len(r)))
        out.append(f"{p} {r.mean():.3f} (t {t:+.1f})")
    print(f"  {lab:18} " + "  ".join(out))
if "lam 8  str 0.25" in R and "lam 4  str 0.25" in R:
    print("\nlambda 8 vs lambda 4 at stringency 0.25, paired by seed:")
    for p in ("sf2","ss2","tau_f","tau_s"):
        a=R["lam 8  str 0.25"]['per'][p]; b=R["lam 4  str 0.25"]['per'][p]
        d=a/b; t=(d.mean()-1)/(d.std(ddof=1)/np.sqrt(len(d)))
        print(f"  {p:6} ratio 8/4 = {d.mean():.3f}  t {t:+.1f}  "
              f"{'lambda 8 better' if d.mean()<1 else 'lambda 4 better'}"
              f"{'' if abs(t)>2.0 else '  (not significant)'}")
