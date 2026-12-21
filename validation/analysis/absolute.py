"""Absolute RMSE across field counts: is the gate setting worth more than a field?

str2f_analyze.py reports geoRMSE against each design's OWN AICc arm.  That ratio
cannot be read across designs: the two-field AICc arm is itself worse than the
three-field one, so a lower ratio at two fields does not mean better recovery.
This script compares ABSOLUTE RMSE on the live strata, which is the comparison
that answers the question, plus a geometric mean referred to a single fixed
denominator (the three-field AICc arm) so the columns are commensurable.

All four designs are filtered from the same parent and share one trial_truth.csv,
so the live strata are identical by construction -- asserted below rather than
assumed, because the whole comparison is void if it ever stops being true.

Result as of the stringency sweep: 500+900 at stringency 0.1 reaches 0.669 of the
three-field AICc arm against three fields' own 0.658 at the same gate, and beats
three fields at the published stringency 1.0 (0.727).  Confined to that pair --
500+700 reaches 0.773 and 700+900 only 0.907.
"""
import sys, csv, math, hashlib
sys.path.insert(0, "/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
sys.argv = [sys.argv[0]]
import numpy as np
from pathlib import Path
import mf_figures as M

BASE = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit")
PARS = ["sf2", "ss2", "tau_f", "tau_s"]
SEEDS = list(range(10))
P80 = BASE / "sim_500_700_900_n2f"

ARMS = [
    ("3-field AICc",     P80, "pars115r1", "Conventional"),
    ("3-field str 1.0",  P80, "p8st10",    "Regularization"),
    ("3-field str 0.1",  P80, "p8st01",    "Regularization"),
    ("500+900 AICc",     BASE/"sim_500_900_2field",  "f2ref",    "Conventional"),
    ("500+900 str 1.0",  BASE/"sim_500_900_2field",  "f2L8S10",  "Regularization"),
    ("500+900 str 0.1",  BASE/"sim_500_900_2field",  "f2L8S01",  "Regularization"),
    ("500+700 str 0.1",  BASE/"sim_500_700_2field",  "f57L8S01", "Regularization"),
    ("700+900 str 0.25", BASE/"sim_700_900_2field",  "f79L8S025","Regularization"),
]

roots = {a[1] for a in ARMS}
digests = {hashlib.md5((r/"trial_truth.csv").read_bytes()).hexdigest() for r in roots}
assert len(digests) == 1, f"truth files differ across designs: {digests} -- comparison void"
print(f"truth file identical across all {len(roots)} designs (md5 {digests.pop()[:8]})")

T = {}
for r in csv.DictReader((P80/"trial_truth.csv").open()):
    T[int(r["Residue"])] = dict(sf2=float(r["Sf2"]), ss2=float(r["Ss2"]),
        tau_f=float(r["Tau_f"])*1000.0, tau_s=float(r["Tau_s"]), tau_m=float(r["TauM"]))
res = sorted(T); idx = {k: i for i, k in enumerate(res)}; n = len(res)

live = {"f": np.zeros(n, bool), "s": np.zeros(n, bool)}
for k in res:
    t = T[k]
    for _, _, _, c in M.internal_motions(t["sf2"], t["ss2"], t["tau_f"], t["tau_s"], t["tau_m"]):
        live[c][idx[k]] = True
STRAT = {"sf2": live["f"], "tau_f": live["f"], "ss2": live["s"], "tau_s": live["s"]}
print(f"live strata: {int(live['f'].sum())} live-fast, {int(live['s'].sum())} live-slow, of {n}")

def load(root, d, col, par):
    out = np.full((len(SEEDS), n), np.nan)
    for si, s in enumerate(SEEDS):
        p = root/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt"
        if not p.exists():
            raise SystemExit(f"missing cell: {p}")
        for r in csv.DictReader(p.open()):
            k = int(r["Residue"])
            if k in idx:
                out[si, idx[k]] = float(r[col])
    return out

print(f"\n{'arm':>18}{'S2f':>9}{'S2s':>9}{'tau_f/ps':>10}{'tau_s/ns':>10}{'geo vs 3f AICc':>16}")
base = {}
for lab, root, arm, col in ARMS:
    vals = {}
    for par in PARS:
        mask = STRAT[par]
        tv = np.array([T[k][par] for k in res])[mask]
        a = load(root, arm, col, par)[:, mask] - tv
        vals[par] = float(np.mean(np.sqrt(np.nanmean(a**2, axis=1))))
    if not base:
        base = dict(vals)
    geo = math.exp(sum(math.log(vals[p]/base[p]) for p in PARS)/len(PARS))
    print(f"{lab:>18}{vals['sf2']:>9.4f}{vals['ss2']:>9.4f}"
          f"{vals['tau_f']:>10.2f}{vals['tau_s']:>10.4f}{geo:>16.3f}")
