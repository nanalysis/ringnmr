"""Arm B both-live ladder: does the lambda optimum move with marginality?

Five rungs generated at tau_M 8, 200 residues, 7 replicates, differing only in
--model-mix, fitted at lambda 8 and lambda 16 (stringency 1.0) against AICc and
bagging on the same data. The question the ladder exists to answer is whether
the lambda 8 / lambda 16 ordering flips as the both-live fraction rises from
the 80-residue design's 11% toward GCN4's 61%.

Ratios are ratio-of-means (rom), the published convention. Per-seed ratios are
also reported so the lambda 8 against lambda 16 difference carries a paired
standard error -- the contrast is ~0.024 against a per-rung SE near 0.015, so
read the trend across rungs, not any single rung in isolation.

Run with the npmatplot interpreter:
  /opt/homebrew/Caskroom/miniforge/base/envs/npmatplot/bin/python3 ladder_rom.py
"""
import sys, csv, math
sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

BASE  = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_ladder")
RUNGS = ["bl15", "bl25", "bl50", "bl75", "bl90"]
SEEDS = list(range(7))
PARS  = ["tau_f", "tau_s", "sf2", "ss2"]
# every arm is its own fit directory; the column inside is always 'Regularization'
# for a -method regularization run, 'Conventional' for conventional, 'Bagging'
# for bagging. See the provenance note: placeholder columns in a reg run are not
# comparable, so each arm is read only from its own directory.
ARMS  = {"lam 8": ("l8", "Regularization"), "lam 16": ("l16", "Regularization"),
         "Bagging": ("bag", "Bagging")}
REF   = ("ref", "Conventional")

def rung_truth(rung):
    T = {}
    for r in csv.DictReader((BASE/rung/"trial_truth.csv").open()):
        T[int(r["Residue"])] = dict(sf2=float(r["Sf2"]), ss2=float(r["Ss2"]),
            tau_f=float(r["Tau_f"])*1000.0, tau_s=float(r["Tau_s"]), tau_m=float(r["TauM"]))
    return T

def load(rung, d, col, par, idx, n):
    out = np.full((len(SEEDS), n), np.nan)
    for si, s in enumerate(SEEDS):
        p = BASE/rung/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt"
        if not p.exists():
            return None
        for r in csv.DictReader(p.open()):
            k = int(r["Residue"])
            if k in idx: out[si, idx[k]] = float(r[col])
    return out

print("Arm B both-live ladder -- tau_M 8, 200 residues, 7 seeds, stringency 1.0\n")
hdr = f"{'rung':6}{'both-live':>11}" + "".join(f"{a:>10}" for a in ARMS) + f"{'l8 - l16':>11}{'paired SE':>11}"
print(hdr); print("-" * len(hdr))

for rung in RUNGS:
    T = rung_truth(rung)
    res = sorted(T); idx = {k: i for i, k in enumerate(res)}; n = len(res)
    truth = [M.internal_motions(T[k]["sf2"], T[k]["ss2"], T[k]["tau_f"],
                                T[k]["tau_s"], T[k]["tau_m"]) for k in res]
    live = {"f": np.zeros(n, bool), "s": np.zeros(n, bool)}
    for k in res:
        for _, _, _, c in truth[idx[k]]:
            live[c][idx[k]] = True
    STRAT = {"sf2": live["f"], "tau_f": live["f"], "ss2": live["s"], "tau_s": live["s"]}
    bl = float((live["f"] & live["s"]).mean())

    ref = {p: load(rung, *REF, p, idx, n) for p in PARS}
    if any(v is None for v in ref.values()):
        print(f"{rung:6}{100*bl:>10.1f}%   reference arm not finished")
        continue

    geo, perseed = {}, {}
    for lab, (d, col) in ARMS.items():
        got = {p: load(rung, d, col, p, idx, n) for p in PARS}
        if any(v is None for v in got.values()):
            geo[lab] = None; continue
        lg = 0.0; ps = np.zeros(len(SEEDS))
        for par in PARS:
            m = STRAT[par]; tv = np.array([T[k][par] for k in res])[m]
            ra = np.sqrt(np.nanmean((got[par][:, m] - tv) ** 2, axis=1))
            rb = np.sqrt(np.nanmean((ref[par][:, m] - tv) ** 2, axis=1))
            lg += math.log(float(ra.mean()) / float(rb.mean()))   # rom
            ps += np.log(ra / rb)
        geo[lab] = math.exp(lg / len(PARS))
        perseed[lab] = np.exp(ps / len(PARS))

    cells = "".join(f"{geo[a]:>10.3f}" if geo.get(a) is not None else f"{'--':>10}" for a in ARMS)
    if geo.get("lam 8") is not None and geo.get("lam 16") is not None:
        d = perseed["lam 8"] - perseed["lam 16"]
        diff = f"{d.mean():>11.4f}"; se = f"{d.std(ddof=1)/math.sqrt(len(SEEDS)):>11.4f}"
    else:
        diff = f"{'--':>11}"; se = f"{'--':>11}"
    print(f"{rung:6}{100*bl:>10.1f}%{cells}{diff}{se}")

print("\nRatios are Reg/AICc and Bagging/AICc, ratio-of-means, geometric mean over")
print("the four parameters on their live strata. A negative 'l8 - l16' means")
print("lambda 8 is the better arm on that rung; the 80-residue design gave -0.0245")
print("at 11% both-live, so a sign change up the ladder is the result to look for.")
