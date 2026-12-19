import sys, csv
sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

ROOT = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_500_700_900_n2f")
SEEDS = list(range(10)); PARS = ["sf2","ss2","tau_f","tau_s","tau_m"]
ARMS = [("stringency 0.25","p8st025","Regularization"),
        ("stringency 1.0","p8st10","Regularization"),
        ("stringency 2.0","p8st20","Regularization"),
        ("AICc","pars115r1","Conventional")]

T={}
for r in csv.DictReader((ROOT/"trial_truth.csv").open()):
    T[int(r["Residue"])]=dict(sf2=float(r["Sf2"]),ss2=float(r["Ss2"]),
        tau_f=float(r["Tau_f"])*1000.0,tau_s=float(r["Tau_s"]),tau_m=float(r["TauM"]))
res=sorted(T); idx={k:i for i,k in enumerate(res)}; n=len(res)
truth_sets=[M.internal_motions(T[k]["sf2"],T[k]["ss2"],T[k]["tau_f"],T[k]["tau_s"],T[k]["tau_m"]) for k in res]
tm_true=np.array([T[k]["tau_m"] for k in res])

def load(d,c,par):
    out=np.full((len(SEEDS),n),np.nan)
    for si,s in enumerate(SEEDS):
        p=ROOT/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt"
        for r in csv.DictReader(p.open()):
            k=int(r["Residue"])
            if k in idx: out[si,idx[k]]=float(r[c])
    return out

# weight distribution of true motions, for reference
tw=np.array([m[2] for s in truth_sets for m in s])
print(f"TRUE motions (n={len(tw)} per seed): weight as fraction of J")
print(f"  median {np.median(tw):.3f}  quartiles {np.percentile(tw,25):.3f}/{np.percentile(tw,75):.3f}"
      f"  min {tw.min():.3f}  max {tw.max():.3f}")
print(f"  share below 0.05: {np.mean(tw<0.05):.1%}   below 0.10: {np.mean(tw<0.10):.1%}\n")

for label,d,col in ARMS:
    G={par:load(d,col,par) for par in PARS}
    tm=np.where(np.isfinite(G["tau_m"])&(G["tau_m"]>0),G["tau_m"],tm_true)
    spur=[]; matched=[]
    for si in range(len(SEEDS)):
        for i in range(n):
            fm=M.internal_motions(G["sf2"][si,i],G["ss2"][si,i],
                                  G["tau_f"][si,i],G["tau_s"][si,i],tm[si,i])
            nt=len(truth_sets[i]); nf=len(fm)
            ff=sorted(fm,key=lambda z:-z[2])
            npair=min(nt,nf)
            matched += [m for m in ff[:npair]]
            spur += [m for m in ff[npair:]]
    if not spur:
        print(f"{label:16} no spurious motions"); continue
    w=np.array([m[2] for m in spur]); a=np.array([1.0-0 for m in spur])
    amp=np.array([m[1] for m in spur]); tau=np.array([m[0] for m in spur])
    ch=[m[3] for m in spur]
    mw=np.array([m[2] for m in matched])
    print(f"{label:16} {len(spur)} spurious")
    print(f"   weight   median {np.median(w):.3f}  Q1/Q3 {np.percentile(w,25):.3f}/{np.percentile(w,75):.3f}"
          f"  max {w.max():.3f}")
    print(f"   share of spurious above 5% of J: {np.mean(w>0.05):.0%}"
          f"   above 10%: {np.mean(w>0.10):.0%}   above 20%: {np.mean(w>0.20):.0%}")
    print(f"   amplitude median {np.median(amp):.4f}   tau median {np.median(tau):.1f} ps"
          f"   channel f/s = {ch.count('f')}/{ch.count('s')}")
    print(f"   (matched motions in same arm: median weight {np.median(mw):.3f})")

print("\n=== where do spurious motions land? (stringency 0.25, lambda=8)")
G={par:load("p8st025","Regularization",par) for par in PARS}
tm=np.where(np.isfinite(G["tau_m"])&(G["tau_m"]>0),G["tau_m"],tm_true)
from collections import Counter
byres=Counter(); bynt=Counter(); strong=Counter()
for si in range(len(SEEDS)):
    for i in range(n):
        fm=M.internal_motions(G["sf2"][si,i],G["ss2"][si,i],G["tau_f"][si,i],G["tau_s"][si,i],tm[si,i])
        nt=len(truth_sets[i]); ff=sorted(fm,key=lambda z:-z[2]); extra=ff[min(nt,len(ff)):]
        for m in extra:
            byres[res[i]]+=1; bynt[nt]+=1
            if m[2]>0.10: strong[res[i]]+=1
print(f"  by number of TRUE motions on that residue: " +
      ", ".join(f"{k} true -> {v} spurious" for k,v in sorted(bynt.items())))
print(f"  distinct residues affected: {len(byres)} of {n}")
top=byres.most_common(6)
print(f"  most affected residues (spurious count out of 10 seeds): {top}")
print(f"  residues carrying a >10%-of-J spurious motion: {len(strong)}"
      f"  (total such motions: {sum(strong.values())})")
