"""Lambda sweep at two fields, stringency 1.0.

Every two-field number published before this ran used lambda = 8, inherited
from the three-field optimum. With a field removed there is less data to
regularize against, so the optimum plausibly moves down; this sweep tests that
rather than assuming it.

Axis: lambda in {1, 2, 4, 8, 16} on each of the three two-field pairs, ten
seeds each. lambda 8 is the already-published point and is not refit. lambda 1
is below anything run at three fields (run_grid.sh bottomed out at 2) and is
here precisely because the hypothesis predicts downward movement. lambda 0 is
excluded for the reason run_grid.sh gives: this build routes it to the
'2sf Control' column and leaves Regularization degenerate.

The three-field curve is shown alongside, restricted to seeds 0-4 because
run_grid.sh mapped the surface at five seeds; its lambda 8 point is refit from
the same five so that curve is internally comparable. The two-field curves are
all ten seeds. Do not compare a 5-seed cell to a 10-seed cell.

Ratios are ratios of per-seed means; the t beside one is from the per-seed
ratio vector. Same convention as fieldpair_analyze.py and the geoRMSE column
throughout the write-up -- see conv_check.py.
"""
import sys, csv
sys.path.insert(0,"/Users/brucejohnson/Development/nanalysis/sandbox/mffit"); sys.argv=[sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

BASE=Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
PARS=["sf2","ss2","tau_f","tau_s","tau_m"]; SCORED=("sf2","ss2","tau_f","tau_s")
LAMBDAS=[1,2,4,8,16]

# pair -> (root, reference dir holding Conventional, regularization tag prefix, lever)
PAIRS=[
 ("500+900", BASE/"sim_500_900_2field", "f2ref",  "f2",  "1.80x"),
 ("500+700", BASE/"sim_500_700_2field", "f57ref", "f57", "1.40x"),
 ("700+900", BASE/"sim_700_900_2field", "f79ref", "f79", "1.29x"),
]
THREE=BASE/"sim_500_700_900_n2f"

T={}
for r in csv.DictReader((THREE/"trial_truth.csv").open()):
    T[int(r["Residue"])]=dict(sf2=float(r["Sf2"]),ss2=float(r["Ss2"]),
        tau_f=float(r["Tau_f"])*1000.0,tau_s=float(r["Tau_s"]),tau_m=float(r["TauM"]))
res=sorted(T); idx={k:i for i,k in enumerate(res)}; n=len(res)
truth=[M.internal_motions(T[k]["sf2"],T[k]["ss2"],T[k]["tau_f"],T[k]["tau_s"],T[k]["tau_m"]) for k in res]
tm_true=np.array([T[k]["tau_m"] for k in res]); TR={p:np.array([T[k][p] for k in res]) for p in PARS}
lf=np.array([any(m[3]=="f" for m in s) for s in truth]); ls=np.array([any(m[3]=="s" for m in s) for s in truth])
LIVE={"sf2":lf,"tau_f":lf,"ss2":ls,"tau_s":ls}

def load(root,d,c,par,seeds):
    out=np.full((len(seeds),n),np.nan)
    for si,s in enumerate(seeds):
        p=root/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt"
        if not p.exists(): return None
        for r in csv.DictReader(p.open()):
            k=int(r["Residue"])
            if k in idx: out[si,idx[k]]=float(r[c])
    return out

def score(root,d,c,seeds):
    G={p:load(root,d,c,p,seeds) for p in PARS}
    if any(v is None for v in G.values()): return None
    tm=np.where(np.isfinite(G["tau_m"])&(G["tau_m"]>0),G["tau_m"],tm_true)
    per={p:np.array([np.sqrt(np.nanmean((G[p][si,LIVE[p]]-TR[p][LIVE[p]])**2)) for si in range(len(seeds))])
         for p in SCORED}
    f=m_=x=0
    for si in range(len(seeds)):
        for i in range(n):
            fm=M.internal_motions(G["sf2"][si,i],G["ss2"][si,i],G["tau_f"][si,i],G["tau_s"][si,i],tm[si,i])
            pr,nm,nx=M.match_motions(truth[i],fm); f+=len(pr); m_+=nm; x+=nx
    prec=f/max(f+x,1); rec=f/max(f+m_,1)
    return dict(per=per,found=f,missed=m_,spur=x,prec=prec,f1=2*prec*rec/max(prec+rec,1e-9))

def t_of(r):
    sd=r.std(ddof=1); return float('nan') if sd==0 else (r.mean()-1)/(sd/np.sqrt(len(r)))
def geo(a,b):
    return float(np.exp(np.mean([np.log(a['per'][p].mean()/b['per'][p].mean()) for p in SCORED])))

S10=list(range(10)); S5=list(range(5))
print("lambda sweep at stringency 1.0.  Two-field rows: ten seeds.")
print("geo/AICc is against the conventional arm fit on the SAME data.\n")

BEST={}
for name,root,ref,pfx,lever in PAIRS:
    a=score(root,ref,"Conventional",S10)
    print(f"=== {name}  (lever {lever}) ===")
    if a is None:
        print("  reference arm INCOMPLETE\n"); continue
    print(f"  {'lambda':>7}{'found':>7}{'miss':>6}{'spur':>6}{'prec':>7}{'F1':>7}"
          + "".join(f"{p:>9}" for p in SCORED) + f"{'geo/AICc':>10}")
    print(f"  {'AICc':>7}{a['found']:>7}{a['missed']:>6}{a['spur']:>6}{a['prec']:>7.3f}{a['f1']:>7.3f}"
          + "".join(f"{a['per'][p].mean():>9.4f}" for p in SCORED) + f"{1.0:>10.3f}")
    rows=[]
    for lam in LAMBDAS:
        s=score(root,f"{pfx}L{lam}S10","Regularization",S10)
        if s is None:
            print(f"  {lam:>7}{'INCOMPLETE':>12}"); continue
        g=geo(s,a); rows.append((lam,s,g))
        mark=" *" if lam==8 else ""
        print(f"  {lam:>7}{s['found']:>7}{s['missed']:>6}{s['spur']:>6}{s['prec']:>7.3f}{s['f1']:>7.3f}"
              + "".join(f"{s['per'][p].mean():>9.4f}" for p in SCORED) + f"{g:>10.3f}{mark}")
    if rows:
        best=min(rows,key=lambda r:r[2]); BEST[name]=best
        pub=[r for r in rows if r[0]==8]
        print(f"  best geo at lambda {best[0]} ({best[2]:.3f})", end="")
        if pub and pub[0][0]!=best[0]:
            b,p8=best[1],pub[0][1]
            rr={p:b['per'][p]/p8['per'][p] for p in SCORED}
            print(f"; vs published lambda 8 ({pub[0][2]:.3f}): "
                  + "  ".join(f"{p} {b['per'][p].mean()/p8['per'][p].mean():.3f}(t{t_of(rr[p]):+.1f})" for p in SCORED)
                  + f"   found {p8['found']} -> {b['found']}")
        else:
            print("  -- the published point is already the best on this grid")
    print()

print("=== three fields, same stringency, seeds 0-4 only (run_grid.sh mapped at five) ===")
a3=score(THREE,"pars115r1","Conventional",S5)
if a3:
    print(f"  {'lambda':>7}{'found':>7}{'spur':>6}{'F1':>7}{'geo/AICc':>10}")
    for lam in LAMBDAS:
        d="p8st10" if lam==8 else f"pL{lam}S10"
        s=score(THREE,d,"Regularization",S5)
        if s is None: print(f"  {lam:>7}{'(not run)':>12}"); continue
        print(f"  {lam:>7}{s['found']:>7}{s['spur']:>6}{s['f1']:>7.3f}{geo(s,a3):>10.3f}")

if BEST:
    print("\n=== where the optimum sits ===")
    for name,_,_,_,lever in PAIRS:
        if name in BEST:
            lam,s,g=BEST[name]
            print(f"  {name:10} lever {lever:7} best lambda {lam:>3}   geo {g:.3f}   found {s['found']}   spur {s['spur']}")

# Does a better lambda change the two-fields-beat-three claim?  That comparison
# is against the THREE-field AICc arm at ten seeds, not the within-pair one.
print("\n=== vs three-field AICc (ten seeds), at lambda 8 and at each pair's best grid lambda ===")
ref3=score(THREE,"pars115r1","Conventional",S10)
if ref3:
    print(f"  {'pair':10}{'lam':>5}{'geo':>8}{'found':>8}   per-parameter vs three-field AICc")
    for name,root,_,pfx,_ in PAIRS:
        lams=[8] + ([BEST[name][0]] if name in BEST and BEST[name][0]!=8 else [])
        for lam in lams:
            s=score(root,f"{pfx}L{lam}S10","Regularization",S10)
            if s is None: continue
            cells="  ".join(f"{p} {s['per'][p].mean()/ref3['per'][p].mean():.3f}(t{t_of(s['per'][p]/ref3['per'][p]):+.1f})" for p in SCORED)
            print(f"  {name:10}{lam:>5}{geo(s,ref3):>8.3f}{s['found']:>5} vs {ref3['found']}   {cells}")
