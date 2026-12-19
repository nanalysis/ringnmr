"""Exact transcription of calc()'s term arithmetic, before and after the hoist.
Verifies the reorder is behaviour-preserving, including the collapsing branch."""
import itertools, math

def terms(tauM, tauF, tauS, ss2, sf2, omega, sN, hoisted):
    tauM *= 1e-9; tauF *= 1e-9; tauS *= 1e-9
    def collapse(tauS, ss2):
        if (sf2 / sN) * (1.0 - ss2) < 1.0e-4:
            return 0.0, 1.0
        return tauS, ss2
    if hoisted:
        tauS, ss2 = collapse(tauS, ss2)
    tauM2 = tauM*tauM; tauF2 = tauF*tauF; tauS2 = tauS*tauS
    tauMPlusTauF = tauM + tauF; tauMPlusTauF2 = tauMPlusTauF**2
    tauMPlusTauS = tauM + tauS; tauMPlusTauS2 = tauMPlusTauS**2
    tauFTimesTauS = tauF*tauS
    tauPrime = tauF*(tauM + tauS) + tauM*tauS; tauPrime2 = tauPrime**2
    tauM2TimesTauF2 = tauM2*tauF2
    tauM2TimesTauS2 = tauM2*tauS2
    tauM2TimesTauF2TimesTauS2 = tauM2*tauF2*tauS2
    if not hoisted:
        tauS, ss2 = collapse(tauS, ss2)
    w2 = omega*omega
    t1 = ((sf2/sN)*ss2) / (1.0 + w2*tauM2)
    den2 = w2*tauM2TimesTauS2 + tauMPlusTauS2
    t2 = (sf2/sN)*(1.0-ss2)*((tauS*tauMPlusTauS)/den2) if den2 != 0 else 0.0
    den3 = w2*tauM2TimesTauF2 + tauMPlusTauF2
    t3 = (1.0-(sf2/sN))*ss2*((tauF*tauMPlusTauF)/den3) if den3 != 0 else 0.0
    t4 = 0.0
    if not (tauF < 1.0e-15 and tauS < 1.0e-15):
        den4 = w2*tauM2TimesTauF2TimesTauS2 + tauPrime2
        t4 = (1.0-(sf2/sN))*(1.0-ss2)*((tauFTimesTauS*tauPrime)/den4) if den4 != 0 else float('nan')
    return 0.4*tauM*(t1+t2+t3+t4)

taus_m = [8.0, 10.0, 17.5]
taus_f = [0.0, 1e-9, 0.02, 0.05, 0.2]      # ns
taus_s = [0.0, 1e-9, 0.001, 0.5, 1.5, 3.0] # ns
ss2s   = [0.2, 0.9, 0.99, 0.9999, 1.0]
sf2s   = [0.3, 0.7, 1.0]
omegas = [0.0, 2*math.pi*50.68e6, 2*math.pi*500e6, 2*math.pi*900e6]

n = coll = bad = 0
worst = 0.0
for tm, tf, ts, ss2, sf2, w in itertools.product(taus_m, taus_f, taus_s, ss2s, sf2s, omegas):
    a = terms(tm, tf, ts, ss2, sf2, w, 1.0, hoisted=False)
    b = terms(tm, tf, ts, ss2, sf2, w, 1.0, hoisted=True)
    n += 1
    if (sf2) * (1.0 - ss2) < 1.0e-4:
        coll += 1
    if math.isnan(a) != math.isnan(b):
        bad += 1; print("NaN mismatch", tm, tf, ts, ss2, sf2, w, a, b); continue
    if math.isnan(a):
        continue
    if a != b:
        bad += 1
        worst = max(worst, abs(a-b)/max(abs(a), 1e-300))
        if bad <= 5: print("differs", tm, tf, ts, ss2, sf2, w, a, b)
print(f"{n} parameter combinations, {coll} hit the collapse branch")
print(f"bit-for-bit identical: {bad == 0}" + ("" if bad == 0 else f"  ({bad} differ, worst rel {worst:.3e})"))
