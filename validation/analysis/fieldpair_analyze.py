"""Field-count study: 500/700/900 vs all three of its two-field subsets.

All four designs are the same 80 residues and the same noise draws -- the
two-field inputs are row filters of the three-field data -- so every pairing
below is exact. The three pairs differ only in which field is dropped, which
separates the field spread from the presence of the top field:

    500+900   1.80x   contains 900
    500+700   1.40x   does not
    700+900   1.29x   contains 900

Supersedes twofield_analyze.py, which covered 500+900 alone and is kept as the
record of that run. Methodology is cons_analyze.py's, unchanged. Every ratio
printed here is a ratio of per-seed means (the convention the geoRMSE column has
always used); the t beside it is computed from the per-seed ratio vector -- see
conv_check.py, and degrade.py for the retracted alternative.

All cells are lambda 8 / stringency 1.0. For the lambda axis at two fields see
lambda2f_analyze.py, which finds the geoRMSE curves nearly flat over 2-16.
"""
import sys, csv
sys.path.insert(0,"/Users/brucejohnson/Development/nanalysis/sandbox/mffit"); sys.argv=[sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

BASE=Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
SEEDS=list(range(10)); PARS=["sf2","ss2","tau_f","tau_s","tau_m"]
SCORED=("sf2","ss2","tau_f","tau_s")
UNIT={'sf2':'','ss2':'','tau_f':'ps','tau_s':'ns'}

# name -> (root, aicc_dir, bagging_dir, reg_dir)
DESIGNS=[
 ("500/700/900", BASE/"sim_500_700_900_n2f", "pars115r1", "pars115r1", "p8st10"),
 ("500+900",     BASE/"sim_500_900_2field",  "f2ref",     "f2ref",     "f2L8S10"),
 ("500+700",     BASE/"sim_500_700_2field",  "f57ref",    "f57ref",    "f57L8S10"),
 ("700+900",     BASE/"sim_700_900_2field",  "f79ref",    "f79ref",    "f79L8S10"),
]
# field ratio of each pair -- the lever arm the fit has to separate modes
LEVER={"500+900":"1.80x","500+700":"1.40x","700+900":"1.29x"}

T={}
for r in csv.DictReader((BASE/"sim_500_700_900_n2f"/"trial_truth.csv").open()):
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
    sd=r.std(ddof=1); return float('nan') if sd==0 else (r.mean()-1)/(sd/np.sqrt(len(r)))
def geo(a,b):
    return float(np.exp(np.mean([np.log(a['per'][p].mean()/b['per'][p].mean()) for p in SCORED])))

S={}
print(f"80 residues, {ntrue} true motions over {len(SEEDS)} seeds")
print("regularization is lambda 8 / stringency 1.0 throughout; AICc and bagging")
print("share one set of common flags, so each block isolates the selector.\n")
print(f"{'design':14}{'arm':16}{'found':>7}{'missed':>8}{'spur':>6}{'prec':>8}{'F1':>8}{'geo/AICc':>10}")
for name,root,ad,bd,rd in DESIGNS:
    a=score(root,ad,"Conventional"); S[(name,'AICc')]=a
    if a is None:
        print(f"{name:14}{'INCOMPLETE':16}"); continue
    print(f"{name:14}{'AICc':16}{a['found']:>7}{a['missed']:>8}{a['spur']:>6}"
          f"{a['prec']:>8.3f}{a['f1']:>8.3f}{1.0:>10.3f}")
    for lab,d,c in (("bagging",bd,"Bagging"),("regularization",rd,"Regularization")):
        s=score(root,d,c); S[(name,lab)]=s
        if s is None: print(f"{name:14}{lab:16}{'INCOMPLETE':>7}"); continue
        print(f"{'':14}{lab:16}{s['found']:>7}{s['missed']:>8}{s['spur']:>6}"
              f"{s['prec']:>8.3f}{s['f1']:>8.3f}{geo(s,a):>10.3f}")

three=DESIGNS[0][0]
print(f"\n### Degradation from the three-field design, paired by seed (>1 = worse)")
print(f"{'design':10}{'selector':16}" + "".join(f"{p:>9}" for p in SCORED) + f"{'geo':>9}   found")
for name,_,_,_,_ in DESIGNS[1:]:
    for sel in ("AICc","bagging","regularization"):
        a=S.get((three,sel)); b=S.get((name,sel))
        if not a or not b: continue
        cells="".join(f"{b['per'][p].mean()/a['per'][p].mean():>9.3f}" for p in SCORED)
        print(f"{name:10}{sel:16}{cells}{geo(b,a):>9.3f}   {a['found']:4d} -> {b['found']:4d} ({b['found']-a['found']:+d})")
        ts="  ".join(f"{p} t{t_of(b['per'][p]/a['per'][p]):+.1f}" for p in SCORED)
        print(f"{'':26}{ts}")

print(f"\n### Two-field regularization vs THREE-field AICc, paired by seed")
ref=S.get((three,'AICc'))
for name,_,_,_,_ in DESIGNS[1:]:
    b=S.get((name,'regularization'))
    if not b or not ref: continue
    cells="  ".join(f"{p} {b['per'][p].mean()/ref['per'][p].mean():.3f}(t{t_of(b['per'][p]/ref['per'][p]):+.1f})" for p in SCORED)
    u=np.array([x[0] for x in ref['perseed']]); v=np.array([x[0] for x in b['perseed']]); d=v-u
    sd=d.std(ddof=1); tt="" if sd==0 else f" t{d.mean()/(sd/np.sqrt(len(d))):+.1f}"
    print(f"  {name:10} geo {geo(b,ref):.3f}   found {ref['found']} -> {b['found']} ({d.mean():+.1f}/seed{tt})"
          f"   F1 {b['f1']:.3f} vs {ref['f1']:.3f}")
    print(f"{'':13}{cells}")

print(f"\n### Lever arm: each two-field pair against 500+900, regularization, paired by seed")
base=S.get(("500+900",'regularization'))
if base:
    print(f"  {'pair':10}{'lever':8}" + "".join(f"{p:>9}" for p in SCORED) + f"{'geo':>9}   found  spur")
    for name,_,_,_,_ in DESIGNS[1:]:
        b=S.get((name,'regularization'))
        if not b: continue
        cells="".join(f"{b['per'][p].mean()/base['per'][p].mean():>9.3f}" for p in SCORED)
        print(f"  {name:10}{LEVER[name]:8}{cells}{geo(b,base):>9.3f}   {b['found']:4d}  {b['spur']:4d}")
        if name!="500+900":
            ts="  ".join(f"{p} t{t_of(b['per'][p]/base['per'][p]):+.1f}" for p in SCORED)
            print(f"  {'':18}{ts}")
