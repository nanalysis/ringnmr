"""GCN4 region breakdown: RMSE ratio to AICc per region, plus error-profile roughness.

NOTE: the ratios here are the 'pooled' aggregation -- sqrt(nanmean(...)) over
seeds AND residues. The write-up's GCN4 tables are ratio-of-means and no longer
match this output. Use gcn4_rom.py for the tables as published; it keeps a pooled
column that reproduces this script. See pooled_check.py for all three.
"""
import sys, csv, math
sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

ROOT = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/gcn4sim")
SEEDS = list(range(10)); DIR = "g16"
METH = ["Regularization", "Bagging", "Conventional"]
PARS = ["sf2", "ss2", "tau_f", "tau_s"]
T = {}
for r in csv.DictReader((ROOT / "trial_truth.csv").open()):
    T[int(r["Residue"])] = dict(sf2=float(r["Sf2"]), ss2=float(r["Ss2"]),
        tau_f=float(r["Tau_f"])*1000.0, tau_s=float(r["Tau_s"]), tau_m=float(r["TauM"]))
res = sorted(T); idx = {k:i for i,k in enumerate(res)}; n = len(res)
live = {"f": np.zeros(n,bool), "s": np.zeros(n,bool)}
for k in res:
    t=T[k]
    for _,_,_,c in M.internal_motions(t["sf2"],t["ss2"],t["tau_f"],t["tau_s"],t["tau_m"]):
        live[c][idx[k]] = True
def read(par, seed):
    p = ROOT/f"trial_relax_n1_s{seed}"/DIR/"fitpars"/f"{par}.txt"
    out={m: np.full(n, np.nan) for m in METH}
    for r in csv.DictReader(p.open()):
        k=int(r["Residue"])
        if k in idx:
            for m in METH: out[m][idx[k]]=float(r[m])
    return out
F={par:{m:np.array([read(par,s)[m] for s in SEEDS]) for m in METH} for par in PARS}
S2={m:F["sf2"][m]*F["ss2"][m] for m in METH}
s2_true=np.array([T[k]["sf2"]*T[k]["ss2"] for k in res])
rnum=np.array(res)

REGION = {"basic 3-25 (disordered)": (rnum>=3)&(rnum<=25),
          "folded 26-55":            (rnum>=26)&(rnum<=55),
          "C-term 56-58":            rnum>=56}
STRAT={"sf2":live["f"],"tau_f":live["f"],"ss2":live["s"],"tau_s":live["s"]}

for rlabel, rmask in REGION.items():
    print(f"\n=== {rlabel}: {int(rmask.sum())} residues, "
          f"both-live {int((live['f']&live['s']&rmask).sum())}")
    print(f"{'par':6}{'n':>4}{'AICc':>11}{'Reg/AICc':>11}{'Bag/AICc':>11}")
    for par in PARS:
        mask = STRAT[par] & rmask
        if mask.sum() < 3: continue
        tv=np.array([T[k][par] for k in res])[mask]
        rms={m: float(np.sqrt(np.nanmean((F[par][m][:,mask]-tv)**2))) for m in METH}
        print(f"{par:6}{int(mask.sum()):>4}{rms['Conventional']:>11.4g}"
              f"{rms['Regularization']/rms['Conventional']:>11.3f}"
              f"{rms['Bagging']/rms['Conventional']:>11.3f}")

# roughness within the basic region, where C&P report the reduction
print("\n=== error-profile roughness in the basic region (3-25), ratio to AICc")
adj=[(i,i+1) for i in range(n-1) if res[i+1]-res[i]==1]
def rough(e,pairs):
    v=[abs(e[j]-e[i]) for i,j in pairs if np.isfinite(e[i]) and np.isfinite(e[j])]
    return float(np.mean(v)) if v else np.nan
bmask=REGION["basic 3-25 (disordered)"]
rows=[("S2",s2_true,S2,np.ones(n,bool))]+[(p,np.array([T[k][p] for k in res]),F[p],STRAT[p]) for p in PARS]
print(f"{'par':6}{'pairs':>7}{'Bag/AICc':>26}{'Reg/AICc':>26}")
for name,tv,data,smask in rows:
    pairs=[(i,j) for i,j in adj if smask[i] and smask[j] and bmask[i] and bmask[j]]
    if len(pairs)<3:
        print(f"{name:6}{len(pairs):>7}   too few pairs"); continue
    cells=[]
    for m in ("Bagging","Regularization"):
        a=np.array([rough(data[m][si]-tv,pairs)/rough(data["Conventional"][si]-tv,pairs)
                    for si in range(len(SEEDS))])
        t=(a.mean()-1.0)/(a.std(ddof=1)/math.sqrt(len(a)))
        cells.append(f"{a.mean():.3f} ± {a.std(ddof=1):.3f} (t {t:+.1f})")
    print(f"{name:6}{len(pairs):>7}{cells[0]:>26}{cells[1]:>26}")

# S2 profile roughness in the basic region vs truth
print("\n=== S2 profile roughness, basic region only")
bp=[(i,j) for i,j in adj if bmask[i] and bmask[j]]
rt=rough(s2_true,bp); print(f"truth {rt:.4f}  ({len(bp)} pairs)")
for m in METH:
    per=np.array([rough(S2[m][si],bp) for si in range(len(SEEDS))])
    exc=per-rt; t=exc.mean()/(exc.std(ddof=1)/math.sqrt(len(exc)))
    print(f"{m:16} {per.mean():.4f}  excess {exc.mean():+.4f} ± {exc.std(ddof=1):.4f} (t {t:+.1f})")
