import sys, csv, math
sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

BASE = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
SEEDS = list(range(10))
PARS = ["sf2", "ss2", "tau_f", "tau_s"]

DESIGNS = {
 "80-residue": dict(root=BASE/"sim_500_700_900_n2f",
    aicc=("pars115r1", "Conventional"),
    arms=[("0.25","p8st025"),("0.5","p8st05"),("1.0","p8st10"),("2.0","p8st20")]),
 "GCN4":       dict(root=BASE/"gcn4sim",
    aicc=("g16", "Conventional"),
    arms=[("0.25","g8st025"),("0.5","g8st05"),("1.0","g8st10"),("2.0","g8")]),
}

def truth_of(root):
    T = {}
    for r in csv.DictReader((root/"trial_truth.csv").open()):
        T[int(r["Residue"])] = dict(sf2=float(r["Sf2"]), ss2=float(r["Ss2"]),
            tau_f=float(r["Tau_f"])*1000.0, tau_s=float(r["Tau_s"]), tau_m=float(r["TauM"]))
    return T

for dname, cfg in DESIGNS.items():
    root = cfg["root"]
    arms = [(s, d) for s, d in cfg["arms"]
            if len(list(root.glob(f"trial_relax_n1_s*/{d}/fitpars/tau_f.txt"))) == len(SEEDS)]
    if not arms:
        print(f"\n########## {dname}: no complete arms yet"); continue
    T = truth_of(root); res = sorted(T); idx = {k:i for i,k in enumerate(res)}; n = len(res)
    live = {"f": np.zeros(n,bool), "s": np.zeros(n,bool)}
    for k in res:
        t = T[k]
        for _,_,_,c in M.internal_motions(t["sf2"],t["ss2"],t["tau_f"],t["tau_s"],t["tau_m"]):
            live[c][idx[k]] = True
    STRAT = {"sf2":live["f"],"tau_f":live["f"],"ss2":live["s"],"tau_s":live["s"]}
    truth_sets = [M.internal_motions(T[k]["sf2"],T[k]["ss2"],T[k]["tau_f"],
                                     T[k]["tau_s"],T[k]["tau_m"]) for k in res]
    ntrue = sum(len(s) for s in truth_sets)*len(SEEDS)
    tm_true = np.array([T[k]["tau_m"] for k in res])

    def load(d, c, par):
        out = np.full((len(SEEDS), n), np.nan)
        for si, s in enumerate(SEEDS):
            p = root/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt"
            if not p.exists(): continue
            for r in csv.DictReader(p.open()):
                k = int(r["Residue"])
                if k in idx: out[si, idx[k]] = float(r[c])
        return out

    ad, ac = cfg["aicc"]
    AIC = {par: load(ad, ac, par) for par in PARS}

    def detect(g, tm):
        found = missed = extra = 0
        for si in range(len(SEEDS)):
            for i in range(n):
                fm = M.internal_motions(g["sf2"][si,i], g["ss2"][si,i],
                                        g["tau_f"][si,i], g["tau_s"][si,i], tm[si,i])
                p, nm, nx = M.match_motions(truth_sets[i], fm)
                found += len(p); missed += nm; extra += nx
        prec = found/max(found+extra,1); rec = found/max(found+missed,1)
        return found, missed, extra, prec, 2*prec*rec/max(prec+rec,1e-9)

    print(f"\n########## {dname}  ({n} residues, {ntrue} true motions over {len(SEEDS)} seeds), lambda = 8")
    print(f"{'stringency':>11}{'found':>8}{'missed':>8}{'spur':>7}{'precision':>11}{'F1':>8}"
          f"{'geoRMSE/AICc':>14}")
    rows = []
    for slab, d in arms + [("AICc", None)]:
        if d is None:
            g, tm = AIC, load(ad, ac, "tau_m")
        else:
            g = {par: load(d, "Regularization", par) for par in PARS}
            tm = load(d, "Regularization", "tau_m")
        tm = np.where(np.isfinite(tm) & (tm > 0), tm, tm_true)
        f, m_, x, p, f1 = detect(g, tm)
        rr = []
        for par in PARS:
            mask = STRAT[par]
            if mask.sum() < 3: continue
            tv = np.array([T[k][par] for k in res])[mask]
            a = float(np.sqrt(np.nanmean((g[par][:,mask]-tv)**2)))
            b = float(np.sqrt(np.nanmean((AIC[par][:,mask]-tv)**2)))
            rr.append(a/b)
        gm = math.exp(sum(math.log(v) for v in rr)/len(rr))
        print(f"{slab:>11}{f:>8}{m_:>8}{x:>7}{p:>11.3f}{f1:>8.3f}{gm:>14.3f}")
