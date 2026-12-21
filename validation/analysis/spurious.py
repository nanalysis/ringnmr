"""When a method invents a channel the truth doesn't have, how much amplitude does it carry?"""
import numpy as np, csv
from pathlib import Path
R = Path("/Users/brucejohnson/Development/nanalysis/sandbox/mffit/sim_500_700_900_n2f")
SEEDS = list(range(10))

def grab(par, d, m):
    v, t = [], None
    for s in SEEDS:
        rows = list(csv.DictReader((R/f"trial_relax_n1_s{s}"/d/"fitpars"/f"{par}.txt").open()))
        v.append([float(r[m]) for r in rows])
        if t is None: t = np.array([float(r["Simulated"]) for r in rows])
    return np.array(v), t

d = "pars115"
for m in ["Regularization", "Conventional"]:
    tf, tft = grab("tau_f", d, m)
    ts, tst = grab("tau_s", d, m)
    sf, sft = grab("sf2", d, m)
    ss, sst = grab("ss2", d, m)
    T = lambda a: np.repeat(a[None,:], len(SEEDS), 0)
    tfast, tslow = T(tft > 0), T(tst > 0)
    print(f"=== {m} ===")
    # spurious fast: fit says fast live, truth has no fast mode
    sp = (tf > 1e-9) & ~tfast
    print(f"  spurious FAST channels: {sp.sum():4d}  (truth no-fast cases: {(~tfast).sum()})")
    if sp.sum():
        print(f"     their sf2:   median {np.median(sf[sp]):.4f}  p90 {np.percentile(sf[sp],90):.4f}  max {sf[sp].max():.4f}")
        print(f"     their tau_f: median {np.median(tf[sp])*1000:.1f} ps  p90 {np.percentile(tf[sp],90)*1000:.1f} ps")
    sps = (ts > 1e-9) & ~tslow
    print(f"  spurious SLOW channels: {sps.sum():4d}  (truth no-slow cases: {(~tslow).sum()})")
    if sps.sum():
        print(f"     their ss2:   median {np.median(ss[sps]):.4f}  p90 {np.percentile(ss[sps],90):.4f}  max {ss[sps].max():.4f}")
    # for scale: real fast amplitudes in truth
    print(f"  for scale, TRUE sf2 where fast is live: median {np.median(sft[sft>0]):.4f}  min {sft[sft>0].min():.4f}")
    print(f"  for scale, TRUE ss2 where slow is live: median {np.median(sst[sst>0]):.4f}  min {sst[sst>0].min():.4f}")
    print()
