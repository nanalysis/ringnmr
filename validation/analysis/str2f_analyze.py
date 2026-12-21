"""Stringency sweep at two fields, lambda 8.

The companion to lambda2f_analyze.py. That one swept lambda at stringency 1.0
and found the accuracy curves nearly flat; this sweeps the other axis, which is
the one the SNR gate actually lives on, at the published lambda.

Axis: stringency in {0.1, 0.25, 0.5, 1.0, 2.0} on each of the three two-field
pairs, ten seeds. 1.0 is the published point and is not refit. The grid matches
the three-field axis exactly -- run_str_all.sh laid down 0.25/0.5/1.0/2.0 and
run_conf.sh added 0.1, all at lambda 8 and ten seeds -- so unlike the lambda
curve, where the three-field surface was mapped at five seeds, every cell here
is comparable to a three-field cell at the same seed count.

Stringency is an SNR threshold in CRLB units: a mode is cut when tau/crlb falls
below it. For a half-normal null the implied false-positive rate of the gate
alone is 2*(1-Phi(stringency)), printed as fp_gate. It is an expectation for the
gate in isolation, NOT a prediction for the spurious column: the AIC-credited
acceptance stage runs after the gate and can readmit a cut mode, and a spurious
motion can also arise from a mode that is real but misplaced. Treat a spurious
count far below fp_gate as the acceptance stage doing work, not as the gate
beating its own null.

Ratios are ratios of per-seed means; the t beside one is from the per-seed ratio
vector. Same convention as fieldpair_analyze.py -- see conv_check.py. Two OTHER
aggregations also exist in this repo and differ from this one by ~0.025 and ~0.035;
pooled_check.py prints all three. Do not compare a figure from here against one
from str_analyze.py, surface.py or lambda_tables.py without checking there first.

The geoRMSE column here is against each design's OWN AICc arm and CANNOT be read
across designs -- the two-field AICc arm is itself worse than the three-field one.
For the across-design comparison use absolute.py.
"""
import sys, csv, math
sys.path.insert(0,"/Users/brucejohnson/Development/nanalysis/sandbox/mffit"); sys.argv=[sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

BASE=Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
PARS=["sf2","ss2","tau_f","tau_s","tau_m"]; SCORED=("sf2","ss2","tau_f","tau_s")
# (stringency, two-field tag suffix, three-field tag)
STRS=[(0.1,"01","p8st01"),(0.25,"025","p8st025"),(0.5,"05","p8st05"),
      (1.0,"10","p8st10"),(2.0,"20","p8st20")]
PAIRS=[
 ("500+900", BASE/"sim_500_900_2field", "f2ref",  "f2",  "1.80x"),
 ("500+700", BASE/"sim_500_700_2field", "f57ref", "f57", "1.40x"),
 ("700+900", BASE/"sim_700_900_2field", "f79ref", "f79", "1.29x"),
]
THREE=BASE/"sim_500_700_900_n2f"
def fp_gate(x): return 2.0*(1.0-0.5*(1.0+math.erf(x/math.sqrt(2.0))))

T={}
for r in csv.DictReader((THREE/"trial_truth.csv").open()):
    T[int(r["Residue"])]=dict(sf2=float(r["Sf2"]),ss2=float(r["Ss2"]),
        tau_f=float(r["Tau_f"])*1000.0,tau_s=float(r["Tau_s"]),tau_m=float(r["TauM"]))
res=sorted(T); idx={k:i for i,k in enumerate(res)}; n=len(res)
truth=[M.internal_motions(T[k]["sf2"],T[k]["ss2"],T[k]["tau_f"],T[k]["tau_s"],T[k]["tau_m"]) for k in res]
tm_true=np.array([T[k]["tau_m"] for k in res]); TR={p:np.array([T[k][p] for k in res]) for p in PARS}
lf=np.array([any(m[3]=="f" for m in s) for s in truth]); ls=np.array([any(m[3]=="s" for m in s) for s in truth])
LIVE={"sf2":lf,"tau_f":lf,"ss2":ls,"tau_s":ls}
SEEDS=list(range(10)); NTRUE=sum(len(s) for s in truth)*len(SEEDS)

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
    f=m_=x=0
    for si in range(len(SEEDS)):
        for i in range(n):
            fm=M.internal_motions(G["sf2"][si,i],G["ss2"][si,i],G["tau_f"][si,i],G["tau_s"][si,i],tm[si,i])
            pr,nm,nx=M.match_motions(truth[i],fm); f+=len(pr); m_+=nm; x+=nx
    prec=f/max(f+x,1); rec=f/max(f+m_,1)
    return dict(per=per,found=f,missed=m_,spur=x,prec=prec,rec=rec,
                f1=2*prec*rec/max(prec+rec,1e-9))

def t_of(r):
    sd=r.std(ddof=1); return float('nan') if sd==0 else (r.mean()-1)/(sd/np.sqrt(len(r)))
def geo(a,b):
    return float(np.exp(np.mean([np.log(a['per'][p].mean()/b['per'][p].mean()) for p in SCORED])))

print(f"stringency sweep at lambda 8.  80 residues, {NTRUE} true motions over {len(SEEDS)} seeds.")
print("geo/AICc is against the conventional arm fit on the SAME data.")
print("fp_gate = 2*(1-Phi(str)), the gate's own half-normal false-positive rate --")
print("an expectation for the gate alone, not a prediction for the spurious column.\n")

ROWS={}
for name,root,ref,pfx,lever in PAIRS:
    a=score(root,ref,"Conventional")
    print(f"=== {name}  (lever {lever}) ===")
    if a is None:
        print("  reference arm INCOMPLETE\n"); continue
    print(f"  {'str':>5}{'fp_gate':>8}{'found':>7}{'miss':>6}{'spur':>6}{'prec':>7}{'rec':>7}{'F1':>7}"
          + "".join(f"{p:>9}" for p in SCORED) + f"{'geo/AICc':>10}")
    print(f"  {'AICc':>5}{'-':>8}{a['found']:>7}{a['missed']:>6}{a['spur']:>6}{a['prec']:>7.3f}"
          f"{a['rec']:>7.3f}{a['f1']:>7.3f}"
          + "".join(f"{a['per'][p].mean():>9.4f}" for p in SCORED) + f"{1.0:>10.3f}")
    rows=[]
    for sv,suf,_ in STRS:
        s=score(root,f"{pfx}L8S{suf}","Regularization")
        if s is None:
            print(f"  {sv:>5}{fp_gate(sv):>8.3f}{'INCOMPLETE':>13}"); continue
        g=geo(s,a); rows.append((sv,s,g))
        mark=" *" if sv==1.0 else ""
        print(f"  {sv:>5}{fp_gate(sv):>8.3f}{s['found']:>7}{s['missed']:>6}{s['spur']:>6}{s['prec']:>7.3f}"
              f"{s['rec']:>7.3f}{s['f1']:>7.3f}"
              + "".join(f"{s['per'][p].mean():>9.4f}" for p in SCORED) + f"{g:>10.3f}{mark}")
    if rows:
        ROWS[name]=rows
        bg=min(rows,key=lambda r:r[2]); bf=max(rows,key=lambda r:r[1]['f1'])
        print(f"  best geo at stringency {bg[0]} ({bg[2]:.3f});  best F1 at {bf[0]} ({bf[1]['f1']:.3f})")
        pub=[r for r in rows if r[0]==1.0]
        if pub and bg[0]!=1.0:
            b,p1=bg[1],pub[0][1]
            print("   vs published 1.0: " + "  ".join(
                f"{p} {b['per'][p].mean()/p1['per'][p].mean():.3f}(t{t_of(b['per'][p]/p1['per'][p]):+.1f})" for p in SCORED)
                + f"   found {p1['found']} -> {b['found']}   spur {p1['spur']} -> {b['spur']}")
    print()

print("=== three fields, lambda 8, same axis, ten seeds (directly comparable) ===")
a3=score(THREE,"pars115r1","Conventional")
if a3:
    print(f"  {'str':>5}{'found':>7}{'miss':>6}{'spur':>6}{'prec':>7}{'F1':>7}{'geo/AICc':>10}")
    for sv,_,tag in STRS:
        s=score(THREE,tag,"Regularization")
        if s is None: print(f"  {sv:>5}{'(not run)':>7}"); continue
        print(f"  {sv:>5}{s['found']:>7}{s['missed']:>6}{s['spur']:>6}{s['prec']:>7.3f}"
              f"{s['f1']:>7.3f}{geo(s,a3):>10.3f}")

if ROWS:
    print("\n=== does the best stringency shift with field count? ===")
    for name,_,_,_,lever in PAIRS:
        if name in ROWS:
            bg=min(ROWS[name],key=lambda r:r[2]); bf=max(ROWS[name],key=lambda r:r[1]['f1'])
            print(f"  {name:10} lever {lever:7} best geo at {bg[0]:<5} ({bg[2]:.3f})   best F1 at {bf[0]:<5} ({bf[1]['f1']:.3f})")
