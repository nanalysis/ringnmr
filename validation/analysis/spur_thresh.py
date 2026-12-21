import sys, csv, importlib
sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv=[sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

ROOT=Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_500_700_900_n2f")
SEEDS=list(range(10)); PARS=["sf2","ss2","tau_f","tau_s","tau_m"]
ARMS=[("stringency 0.25","p8st025","Regularization"),
      ("stringency 0.5","p8st05","Regularization"),
      ("stringency 1.0","p8st10","Regularization"),
      ("stringency 2.0","p8st20","Regularization"),
      ("AICc","pars115r1","Conventional")]
T={}
for r in csv.DictReader((ROOT/"trial_truth.csv").open()):
    T[int(r["Residue"])]=dict(sf2=float(r["Sf2"]),ss2=float(r["Ss2"]),
        tau_f=float(r["Tau_f"])*1000.0,tau_s=float(r["Tau_s"]),tau_m=float(r["TauM"]))
res=sorted(T); idx={k:i for i,k in enumerate(res)}; n=len(res)
tm_true=np.array([T[k]["tau_m"] for k in res])
def load(d,c,par):
    out=np.full((len(SEEDS),n),np.nan)
    for si,s in enumerate(SEEDS):
        p=ROOT/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt"
        for r in csv.DictReader(p.open()):
            k=int(r["Residue"])
            if k in idx: out[si,idx[k]]=float(r[c])
    return out
CACHE={lab:{par:load(d,c,par) for par in PARS} for lab,d,c in ARMS}

for wmin in (0.02, 0.05, 0.10):
    M.WEIGHT_MIN = wmin            # applies symmetrically to truth and fits
    truth_sets=[M.internal_motions(T[k]["sf2"],T[k]["ss2"],T[k]["tau_f"],T[k]["tau_s"],T[k]["tau_m"]) for k in res]
    ntrue=sum(len(s) for s in truth_sets)*len(SEEDS)
    print(f"\n=== counting only motions above {wmin:.0%} of J  ({ntrue} true motions)")
    print(f"{'arm':17}{'found':>7}{'missed':>8}{'spur':>6}{'precision':>11}{'F1':>8}")
    for lab,d,c in ARMS:
        G=CACHE[lab]
        tm=np.where(np.isfinite(G["tau_m"])&(G["tau_m"]>0),G["tau_m"],tm_true)
        f=m_=x=0
        for si in range(len(SEEDS)):
            for i in range(n):
                fm=M.internal_motions(G["sf2"][si,i],G["ss2"][si,i],
                                      G["tau_f"][si,i],G["tau_s"][si,i],tm[si,i])
                p,nm,nx=M.match_motions(truth_sets[i],fm)
                f+=len(p); m_+=nm; x+=nx
        prec=f/max(f+x,1); rec=f/max(f+m_,1)
        print(f"{lab:17}{f:>7}{m_:>8}{x:>6}{prec:>11.3f}{2*prec*rec/max(prec+rec,1e-9):>8.3f}")
