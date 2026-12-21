"""Does the regularization result survive with only two fields?

Three comparisons, all on the same 80 residues and the same noise draws:

  1. WITHIN 2 fields  -- AICc vs bagging vs regularization (the headline claim,
     re-tested where the data carries less information).
  2. WITHIN 3 fields  -- the same three arms, from the existing runs.
  3. ACROSS           -- regularization at 2 fields vs 3, paired by seed.

The 2-field inputs are a row filter of the 3-field ones, so seed s is the same
experiment minus the 700 MHz rows; every pairing below is exact.

Methodology is cons_analyze.py's, unchanged: per-seed RMSE in live-mode strata,
geometric mean of per-parameter ratios, paired t on the per-seed ratio vector.
"""
import sys, csv
sys.path.insert(0,"/Users/brucejohnson/Development/nanalysis/sandbox/mffit"); sys.argv=[sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

BASE=Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
F3=BASE/"sim_500_700_900_n2f"; F2=BASE/"sim_500_900_2field"
SEEDS=list(range(10)); PARS=["sf2","ss2","tau_f","tau_s","tau_m"]
SCORED=("sf2","ss2","tau_f","tau_s")
UNIT={'sf2':'','ss2':'','tau_f':'ps','tau_s':'ns'}

T={}
for r in csv.DictReader((F3/"trial_truth.csv").open()):
    T[int(r["Residue"])]=dict(sf2=float(r["Sf2"]),ss2=float(r["Ss2"]),
        tau_f=float(r["Tau_f"])*1000.0,tau_s=float(r["Tau_s"]),tau_m=float(r["TauM"]))
res=sorted(T); idx={k:i for i,k in enumerate(res)}; n=len(res)
truth=[M.internal_motions(T[k]["sf2"],T[k]["ss2"],T[k]["tau_f"],T[k]["tau_s"],T[k]["tau_m"]) for k in res]
tm_true=np.array([T[k]["tau_m"] for k in res]); TR={p:np.array([T[k][p] for k in res]) for p in PARS}
lf=np.array([any(m[3]=="f" for m in s) for s in truth]); ls=np.array([any(m[3]=="s" for m in s) for s in truth])
LIVE={"sf2":lf,"tau_f":lf,"ss2":ls,"tau_s":ls}
ntrue=sum(len(s) for s in truth)*len(SEEDS)

def load(root,d,c,par):
    out=np.full((len(SEEDS),n),np.nan)
    for si,s in enumerate(SEEDS):
        p=root/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt"
        if not p.exists(): return None
        for r in csv.DictReader(p.open()):
            k=int(r["Residue"])
            if k in idx: out[si,idx[k]]=float(r[c])
    return out

def score(root,d,c):
    G={p:load(root,d,c,p) for p in PARS}
    if any(v is None for v in G.values()): return None
    tm=np.where(np.isfinite(G["tau_m"])&(G["tau_m"]>0),G["tau_m"],tm_true)
    per={p:np.array([np.sqrt(np.nanmean((G[p][si,LIVE[p]]-TR[p][LIVE[p]])**2)) for si in range(len(SEEDS))])
         for p in SCORED}
    f=m_=x=0; ps=[]
    for si in range(len(SEEDS)):
        a=b=cc=0
        for i in range(n):
            fm=M.internal_motions(G["sf2"][si,i],G["ss2"][si,i],G["tau_f"][si,i],G["tau_s"][si,i],tm[si,i])
            pr,nm,nx=M.match_motions(truth[i],fm); a+=len(pr); b+=nm; cc+=nx
        ps.append((a,b,cc)); f+=a; m_+=b; x+=cc
    prec=f/max(f+x,1); rec=f/max(f+m_,1)
    return dict(per=per,found=f,missed=m_,spur=x,prec=prec,
                f1=2*prec*rec/max(prec+rec,1e-9),perseed=ps)

def t_of(r):
    sd=r.std(ddof=1)
    return float('nan') if sd==0 else (r.mean()-1)/(sd/np.sqrt(len(r)))

def block(title, root, ref_dir, ref_col, arms):
    print(f"\n########## {title}")
    ref=score(root,ref_dir,ref_col)
    if ref is None:
        print("  reference INCOMPLETE -- runs not finished"); return None
    print(f"{'arm':22}{'found':>7}{'missed':>8}{'spur':>6}{'prec':>8}{'F1':>8}{'geoRMSE/AICc':>14}")
    print(f"{'AICc':22}{ref['found']:>7}{ref['missed']:>8}{ref['spur']:>6}"
          f"{ref['prec']:>8.3f}{ref['f1']:>8.3f}{1.0:>14.3f}")
    out={'AICc':ref}
    for lab,d,c in arms:
        s=score(root,d,c); out[lab]=s
        if s is None: print(f"{lab:22}{'INCOMPLETE':>7}"); continue
        geo=float(np.exp(np.mean([np.log(s['per'][p].mean()/ref['per'][p].mean()) for p in SCORED])))
        print(f"{lab:22}{s['found']:>7}{s['missed']:>8}{s['spur']:>6}"
              f"{s['prec']:>8.3f}{s['f1']:>8.3f}{geo:>14.3f}")
        det=[f"{p} {s['per'][p].mean()/ref['per'][p].mean():.3f}(t{t_of(s['per'][p]/ref['per'][p]):+.1f})"
             for p in SCORED]
        print(f"{'':22}{'  '.join(det)}")
    return out

print(f"80 residues, {ntrue} true motions over {len(SEEDS)} seeds")
print("regularization arms are lambda 8 / stringency 1.0; AICc and bagging use the")
print("same common flags, so each block isolates the selector at a fixed field count.")

two = block("2 fields (500/900)", F2, "f2ref", "Conventional",
            [("bagging","f2ref","Bagging"),("regularization","f2L8S10","Regularization")])
three = block("3 fields (500/700/900)", F3, "pars115r1", "Conventional",
              [("bagging","pars115r1","Bagging"),("regularization","p8st10","Regularization")])

if two and three and two.get('regularization') and three.get('regularization'):
    a,b=three['regularization'],two['regularization']
    print("\n########## regularization: 2 fields / 3 fields, paired by seed")
    print("(>1 = two fields worse)")
    print(f"{'parameter':12}{'3f RMSE':>12}{'2f RMSE':>12}{'ratio':>9}{'t':>9}  unit")
    logs=[]
    for p in SCORED:
        r=b['per'][p]/a['per'][p]; logs.append(np.log(r.mean()))
        print(f"{p:12}{a['per'][p].mean():>12.4g}{b['per'][p].mean():>12.4g}"
              f"{r.mean():>9.3f}{t_of(r):>+9.1f}  {UNIT[p]}")
    print(f"{'geo mean':12}{'':>12}{'':>12}{np.exp(np.mean(logs)):>9.3f}")
    fa=np.array([x[0] for x in a['perseed']]); fb=np.array([x[0] for x in b['perseed']])
    xa=np.array([x[2] for x in a['perseed']]); xb=np.array([x[2] for x in b['perseed']])
    for nm,u,v in (("found",fa,fb),("spurious",xa,xb)):
        d=v-u; sd=d.std(ddof=1)
        tt="" if sd==0 else f"   t {d.mean()/(sd/np.sqrt(len(d))):+.1f}"
        print(f"{nm:10} 3f {u.sum():4d}   2f {v.sum():4d}   mean delta {d.mean():+.1f}/seed{tt}")
