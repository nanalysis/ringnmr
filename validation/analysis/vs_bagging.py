"""Regularization vs bootstrap aggregation vs AICc, same runs, corrected truth."""
import sys; sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np, csv
from pathlib import Path
import mf_figures as M

R = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_500_700_900_n2f")
SEEDS = list(range(10))
METH = ["Regularization", "Bagging", "Conventional"]
SCALE = {"tau_f": 1000.0, "tau_s": 1.0, "sf2": 1.0, "ss2": 1.0}
COL = {"tau_f": "Tau_f", "tau_s": "Tau_s", "sf2": "Sf2", "ss2": "Ss2"}

truth_rows = list(csv.DictReader(open(R / "trial_truth.csv")))
res_order = None

def grab(par, d):
    """residues, {method: [nres, nseed]}, truth[nres] from trial_truth.csv"""
    global res_order
    per = {m: [] for m in METH}
    for s in SEEDS:
        rows = list(csv.DictReader((R / f"trial_relax_n1_s{s}" / d / "fitpars" / f"{par}.txt").open()))
        if res_order is None:
            res_order = [int(r["Residue"]) for r in rows]
        for m in METH:
            per[m].append([float(r[m]) for r in rows])
    arr = {m: np.array(per[m]).T for m in METH}          # [nres, nseed]
    tmap = {int(r["Residue"]): float(r[COL[par]]) * SCALE[par] for r in truth_rows}
    truth = np.array([tmap[r] for r in res_order])
    return arr, truth

live = M.live_masks()
PAR_MODE = {"tau_f": "f", "sf2": "f", "tau_s": "s", "ss2": "s"}

print("=== Accuracy on the live-mode stratum, lambda = 16  (RMSE, ratio to AICc)")
print(f"{'par':7}{'n':>4}{'Reg':>11}{'Bagging':>11}{'AICc':>11}   {'Reg/AICc':>9}{'Bag/AICc':>9}")
for par in ["tau_f", "sf2", "tau_s", "ss2"]:
    arr, truth = grab(par, "pars115r1")
    m = live[PAR_MODE[par]]
    e = {k: float(np.sqrt(np.nanmean((arr[k][m] - truth[m][:, None]) ** 2))) for k in METH}
    print(f"{par:7}{int(m.sum()):>4}{e['Regularization']:>11.4g}{e['Bagging']:>11.4g}"
          f"{e['Conventional']:>11.4g}   {e['Regularization']/e['Conventional']:>9.3f}"
          f"{e['Bagging']/e['Conventional']:>9.3f}")
