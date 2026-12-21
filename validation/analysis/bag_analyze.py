import sys, csv
sys.path.insert(0,"/Users/brucejohnson/Development/nanalysis/sandbox/mffit"); sys.argv=[sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M
BASE=Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
SEEDS=list(range(10)); PARS=["sf2","ss2","tau_f","tau_s","tau_m"]
DESIGNS={
 "80-residue": dict(root=BASE/"sim_500_700_900_n2f", aicc=("pars115r1","Conventional"),
    arms=[("lam 16 str 1.0","pL16S10")]),
 "GCN4": dict(root=BASE/"gcn4sim", aicc=("g16","Conventional"),
    arms=[("lam 16 str 1.0","gL16S10")]),
}
for name,cfg in DESIGNS.items():
    root=cfg["root"]
    T={}
    for r in csv.DictReader((root/"trial_truth.csv").open()):
        T[int(r["Residue"])]=dict(sf2=float(r["Sf2"]),ss2=float(r["Ss2"]),
            tau_f=float(r["Tau_f"])*1000.0,tau_s=float(r["Tau_s"]),tau_m=float(r["TauM"]))
    res=sorted(T); idx={k:i for i,k in enumerate(res)}; n=len(res)
    truth=[M.internal_motions(T[k]["sf2"],T[k]["ss2"],T[k]["tau_f"],T[k]["tau_s"],T[k]["tau_m"]) for k in res]
    tm_true=np.array([T[k]["tau_m"] for k in res]); TR={p:np.array([T[k][p] for k in res]) for p in PARS}
    lf=np.array([any(m[3]=="f" for m in s) for s in truth]); ls=np.array([any(m[3]=="s" for m in s) for s in truth])
    LIVE={"sf2":lf,"tau_f":lf,"ss2":ls,"tau_s":ls}
    ntrue=sum(len(s) for s in truth)*len(SEEDS)
    def load(d,c,par):
        out=np.full((len(SEEDS),n),np.nan)
        for si,s in enumerate(SEEDS):
            p=root/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt"
            if not p.exists(): return None
            for r in csv.DictReader(p.open()):
                k=int(r["Residue"])
                if k in idx: out[si,idx[k]]=float(r[c])
        return out
    def score(d,c):
        G={p:load(d,c,p) for p in PARS}
        if any(v is None for v in G.values()): return None
        tm=np.where(np.isfinite(G["tau_m"])&(G["tau_m"]>0),G["tau_m"],tm_true)
        per={p:np.array([np.sqrt(np.nanmean((G[p][si,LIVE[p]]-TR[p][LIVE[p]])**2)) for si in range(len(SEEDS))])
             for p in ("sf2","ss2","tau_f","tau_s")}
        f=m_=x=0
        for si in range(len(SEEDS)):
            for i in range(n):
                fm=M.internal_motions(G["sf2"][si,i],G["ss2"][si,i],G["tau_f"][si,i],G["tau_s"][si,i],tm[si,i])
                pr,nm,nx=M.match_motions(truth[i],fm); f+=len(pr); m_+=nm; x+=nx
        prec=f/max(f+x,1); rec=f/max(f+m_,1)
        return dict(per=per,found=f,missed=m_,spur=x,prec=prec,f1=2*prec*rec/max(prec+rec,1e-9))
    ref=score(*cfg["aicc"])
    print(f"\n########## {name}  ({n} residues, {ntrue} true motions over {len(SEEDS)} seeds)")
    if ref is None: print("  AICc reference INCOMPLETE"); continue
    print(f"{'arm':18}{'found':>7}{'missed':>8}{'spur':>6}{'prec':>8}{'F1':>8}{'geoRMSE/AICc':>14}")
    print(f"{'AICc':18}{ref['found']:>7}{ref['missed']:>8}{ref['spur']:>6}{ref['prec']:>8.3f}{ref['f1']:>8.3f}{1.0:>14.3f}")
    for lab,d in cfg["arms"]:
        b=score(cfg["aicc"][0],"Bagging")
        if b is not None:
            geo=float(np.exp(np.mean([np.log(b['per'][p].mean()/ref['per'][p].mean()) for p in ('sf2','ss2','tau_f','tau_s')])))
            print(f"{'Bagging':18}{b['found']:>7}{b['missed']:>8}{b['spur']:>6}{b['prec']:>8.3f}{b['f1']:>8.3f}{geo:>14.3f}")
            det=[]
            for p in ("sf2","ss2","tau_f","tau_s"):
                r=b['per'][p]/ref['per'][p]; t=(r.mean()-1)/(r.std(ddof=1)/np.sqrt(len(r)))
                det.append(f"{p} {r.mean():.3f}(t{t:+.1f})")
            print(f"{'':18}  " + "  ".join(det))
        s=score(d,"Regularization")
        if s is None: print(f"{lab:18}{'incomplete':>7}"); continue
        geo=float(np.exp(np.mean([np.log(s['per'][p].mean()/ref['per'][p].mean()) for p in ('sf2','ss2','tau_f','tau_s')])))
        print(f"{lab:18}{s['found']:>7}{s['missed']:>8}{s['spur']:>6}{s['prec']:>8.3f}{s['f1']:>8.3f}{geo:>14.3f}")
        det=[]
        for p in ("sf2","ss2","tau_f","tau_s"):
            r=s['per'][p]/ref['per'][p]; t=(r.mean()-1)/(r.std(ddof=1)/np.sqrt(len(r)))
            det.append(f"{p} {r.mean():.3f}(t{t:+.1f})")
        print(f"{'':18}  " + "  ".join(det))
