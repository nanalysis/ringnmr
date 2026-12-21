"""Three RMSE aggregations live in this repo.  This prints all of them side by side.

conv_check.py already compares ratio-of-means against mean-of-per-seed-ratios.
It does not cover the third, which is the one that put two different numbers for
the same cell into the write-up:

  pooled      sqrt(nanmean over seeds AND residues), then ratio.
              str_analyze.py, surface.py.
  rom         mean over seeds of per-seed RMSE, then ratio.  THE PUBLISHED ONE
              (fieldpair_analyze.py, lambda2f_analyze.py, str2f_analyze.py).
  decomp      bias^2 + mean within-residue variance across seeds, then ratio.
              lambda_tables.py, via mf_figures.mse_decomp()[2].

pooled runs a uniform ~0.025 ABOVE rom on the 80-residue stringency axis and
~0.018 above on GCN4 at stringency 0.25, shrinking to ~0.000 where the arms are
near parity.  Orderings are identical under all three, so no conclusion in the
write-up turned on the choice -- but the figures are not interchangeable and a
sentence must not mix them.  The stringency section of the write-up did mix
them: it quoted 0.754 -> 0.691 (pooled) beside a headline of 0.727 (rom) and a
lambda comparison of 0.752 at lambda 0 (decomp).  Corrected to rom throughout.

Run this before quoting any geoRMSE figure whose provenance is not obvious.
"""
import sys, csv, math
sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

BASE = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
PARS = ["sf2", "ss2", "tau_f", "tau_s"]
SEEDS = list(range(10))

DESIGNS = {
 "80-residue, lambda 8": dict(
    root=BASE/"sim_500_700_900_n2f", aicc=("pars115r1", "Conventional"),
    arms=[("str 0.1","p8st01"),("str 0.25","p8st025"),("str 0.5","p8st05"),
          ("str 1.0","p8st10"),("str 2.0","p8st20")]),
 "GCN4, lambda 8": dict(
    root=BASE/"gcn4sim", aicc=("g16", "Conventional"),
    arms=[("str 0.25","g8st025"),("str 0.5","g8st05"),
          ("str 1.0","g8st10"),("str 2.0","g8")]),
 "80-residue, lambda axis at stringency 2.0": dict(
    root=BASE/"sim_500_700_900_n2f", aicc=("pars115r1", "Conventional"),
    arms=[("lambda 0","pars110"),("lambda 1","pars111"),("lambda 2","pars112"),
          ("lambda 4","pars113"),("lambda 8","pars114"),("lambda 16","pars115"),
          ("lambda 32","pars116"),("lambda 64","pars117")]),
}

def truth_of(root):
    T = {}
    for r in csv.DictReader((root/"trial_truth.csv").open()):
        T[int(r["Residue"])] = dict(sf2=float(r["Sf2"]), ss2=float(r["Ss2"]),
            tau_f=float(r["Tau_f"])*1000.0, tau_s=float(r["Tau_s"]), tau_m=float(r["TauM"]))
    return T

for dname, cfg in DESIGNS.items():
    root = cfg["root"]
    T = truth_of(root); res = sorted(T); idx = {k: i for i, k in enumerate(res)}; n = len(res)
    live = {"f": np.zeros(n, bool), "s": np.zeros(n, bool)}
    for k in res:
        t = T[k]
        for _, _, _, c in M.internal_motions(t["sf2"], t["ss2"], t["tau_f"], t["tau_s"], t["tau_m"]):
            live[c][idx[k]] = True
    STRAT = {"sf2": live["f"], "tau_f": live["f"], "ss2": live["s"], "tau_s": live["s"]}

    def load(d, col, par):
        out = np.full((len(SEEDS), n), np.nan)
        for si, s in enumerate(SEEDS):
            p = root/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt"
            if not p.exists(): return None
            for r in csv.DictReader(p.open()):
                k = int(r["Residue"])
                if k in idx: out[si, idx[k]] = float(r[col])
        return out

    ad, ac = cfg["aicc"]
    print(f"\n### {dname}   ({n} residues, {len(SEEDS)} seeds)")
    print(f"{'arm':>12}{'pooled':>9}{'rom':>8}{'decomp':>9}{'pooled-rom':>12}")
    for lab, d in cfg["arms"]:
        g = {par: load(d, "Regularization", par) for par in PARS}
        if any(v is None for v in g.values()):
            print(f"{lab:>12}{'INCOMPLETE':>38}"); continue
        rp = []; rm = []; rd = []
        for par in PARS:
            mask = STRAT[par]
            if mask.sum() < 3: continue
            tv = np.array([T[k][par] for k in res])[mask]
            a = g[par][:, mask] - tv
            b = load(ad, ac, par)[:, mask] - tv
            rp.append(float(np.sqrt(np.nanmean(a**2))) / float(np.sqrt(np.nanmean(b**2))))
            rm.append(float(np.mean(np.sqrt(np.nanmean(a**2, axis=1))))
                     / float(np.mean(np.sqrt(np.nanmean(b**2, axis=1)))))
            # decomp: mf_figures orients grids (residues, seeds); transpose to match
            fa = (g[par][:, mask]).T; fb = (load(ad, ac, par)[:, mask]).T
            da = M.mse_decomp(fa, tv, np.ones(fa.shape[0], bool))[2]
            db = M.mse_decomp(fb, tv, np.ones(fb.shape[0], bool))[2]
            rd.append(math.sqrt(da) / math.sqrt(db))
        geo = lambda v: math.exp(sum(math.log(x) for x in v)/len(v))
        gp, gm, gd = geo(rp), geo(rm), geo(rd)
        print(f"{lab:>12}{gp:>9.4f}{gm:>8.4f}{gd:>9.4f}{gp-gm:>12.4f}")
