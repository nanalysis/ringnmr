import sys, csv, math
sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

ROOT = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/gcn4sim")
SEEDS = list(range(10))
PARS = ["sf2", "ss2", "tau_f", "tau_s"]
# (label, fit dir, column)
ARMS = [("AICc",        "g16", "Conventional"),
        ("Bagging",     "g16", "Bagging"),
        ("Reg l=16",    "g16", "Regularization"),
        ("Unpen l=0",   "g0",  "2sf Control")]

T = {}
for r in csv.DictReader((ROOT / "trial_truth.csv").open()):
    T[int(r["Residue"])] = dict(sf2=float(r["Sf2"]), ss2=float(r["Ss2"]),
        tau_f=float(r["Tau_f"])*1000.0, tau_s=float(r["Tau_s"]), tau_m=float(r["TauM"]))
res = sorted(T); idx = {k:i for i,k in enumerate(res)}; n=len(res)
live = {"f": np.zeros(n,bool), "s": np.zeros(n,bool)}
for k in res:
    t=T[k]
    for _,_,_,c in M.internal_motions(t["sf2"],t["ss2"],t["tau_f"],t["tau_s"],t["tau_m"]):
        live[c][idx[k]]=True
STRAT={"sf2":live["f"],"tau_f":live["f"],"ss2":live["s"],"tau_s":live["s"]}

def load(d, c, par):
    out=np.full((len(SEEDS), n), np.nan)
    for si,s in enumerate(SEEDS):
        p=ROOT/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt"
        for r in csv.DictReader(p.open()):
            k=int(r["Residue"])
            if k in idx: out[si, idx[k]]=float(r[c])
    return out
D={(lab,par): load(d,c,par) for lab,d,c in ARMS for par in PARS}

rnum=np.array(res)
REGION={"all 49":np.ones(n,bool),
        "basic 3-25":(rnum>=3)&(rnum<=25),
        "folded 26-55":(rnum>=26)&(rnum<=55)}

for rlabel, rmask in REGION.items():
    print(f"\n=== {rlabel}: RMSE, and ratio to AICc")
    print(f"{'par':7}{'n':>4}" + "".join(f"{lab:>13}" for lab,_,_ in ARMS)
          + "   |" + "".join(f"{lab+'/AICc':>15}" for lab,_,_ in ARMS[1:]))
    for par in PARS:
        mask = STRAT[par] & rmask
        if mask.sum() < 3: continue
        tv=np.array([T[k][par] for k in res])[mask]
        rms={}
        for lab,_,_ in ARMS:
            d=D[(lab,par)][:,mask]-tv
            rms[lab]=float(np.sqrt(np.nanmean(d**2)))
        line=f"{par:7}{int(mask.sum()):>4}"+"".join(f"{rms[lab]:>13.4g}" for lab,_,_ in ARMS)
        line+="   |"+"".join(f"{rms[lab]/rms['AICc']:>15.3f}" for lab,_,_ in ARMS[1:])
        print(line)

# penalty's own contribution: Reg(l=16) vs Unpen(l=0), paired by seed
print("\n=== the penalty's own contribution: Reg(l=16) / Unpen(l=0), paired over seeds")
print(f"{'region':14}{'par':7}{'ratio':>22}")
for rlabel, rmask in REGION.items():
    for par in PARS:
        mask=STRAT[par]&rmask
        if mask.sum()<3: continue
        tv=np.array([T[k][par] for k in res])[mask]
        rat=[]
        for si in range(len(SEEDS)):
            a=np.sqrt(np.nanmean((D[("Reg l=16",par)][si,mask]-tv)**2))
            b=np.sqrt(np.nanmean((D[("Unpen l=0",par)][si,mask]-tv)**2))
            rat.append(a/b)
        a=np.array(rat); t=(a.mean()-1.0)/(a.std(ddof=1)/math.sqrt(len(a)))
        print(f"{rlabel:14}{par:7}{f'{a.mean():.3f} ± {a.std(ddof=1):.3f} (t {t:+.1f})':>22}")

# ---- error-profile roughness including the unpenalized arm
print("\n=== error-profile roughness, ratio to AICc, paired over seeds")
adj=[(i,i+1) for i in range(n-1) if res[i+1]-res[i]==1]
def rough(e,pairs):
    v=[abs(e[j]-e[i]) for i,j in pairs if np.isfinite(e[i]) and np.isfinite(e[j])]
    return float(np.mean(v)) if v else np.nan
for rlabel, rmask in REGION.items():
    print(f"-- {rlabel}")
    print(f"{'par':7}{'pairs':>6}" + "".join(f"{lab+'/AICc':>26}" for lab,_,_ in ARMS[1:]))
    for par in PARS:
        smask=STRAT[par]&rmask
        pairs=[(i,j) for i,j in adj if smask[i] and smask[j]]
        if len(pairs)<3: continue
        tv=np.array([T[k][par] for k in res])
        cells=[]
        for lab,_,_ in ARMS[1:]:
            a=np.array([rough(D[(lab,par)][si]-tv,pairs)/rough(D[("AICc",par)][si]-tv,pairs)
                        for si in range(len(SEEDS))])
            t=(a.mean()-1.0)/(a.std(ddof=1)/math.sqrt(len(a)))
            cells.append(f"{a.mean():.3f} ± {a.std(ddof=1):.3f} (t {t:+.1f})")
        print(f"{par:7}{len(pairs):>6}" + "".join(f"{c:>26}" for c in cells))
