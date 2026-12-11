"""Weighted activity per tetrahedron with step weight exp(-kappa*|dRC|/s), s = |dRC| of a flat flip; 1<->4 steps also times r.
Compares flat, hub and bump presents. Usage: python3 activity.py Lmax samples"""
import sys, random, math
from drc_moves import *
Lmax = int(sys.argv[1]); S = int(sys.argv[2]); rng = random.Random(2)
flat = Present(*kuhn(6)); hub = Present(set(flat.tets), flat.nv)
for _ in range(80):
    c = [m for m in hub.flips23() if 0 in (m[1], m[2])]
    if not c: break
    hub.do23(*rng.choice(c))
bump = Present(set(flat.tets), flat.nv)
for _ in range(300): bump.do14(rng.choice(sorted(bump.tets)))
def samples(P):
    nt = len(P.tets); out = []
    for lab, items, fn, isr in (("23", list(P.flips23()), lambda m: d23(P, *m, Lmax), 0), ("32", list(P.edges32()), lambda e: d32(P, e, Lmax), 0),
                                ("14", sorted(P.tets), lambda t: d14(P, t, Lmax), 1), ("41", P.deg4(), lambda v: d41(P, v, Lmax), 1)):
        if not items: continue
        pick = rng.sample(items, min(S, len(items)))
        out.append((len(items) / nt, [abs(fn(x)) for x in pick], isr))
    return out
data = {n: samples(P) for n, P in (("flat", flat), ("hub", hub), ("bumps", bump))}
s = data["flat"][0][1][0]
def act(d, k, r): return sum(frac * (r if isr else 1) * sum(math.exp(-k * v / s) for v in vals) / len(vals) for frac, vals, isr in d)
print(f"Lmax {Lmax}; unit s = |dRC| of a flat flip = {s:.1f}; activity per tet relative to flat")
for k in (0, 0.1, 0.3, 1, 3):
    print(f" kappa {k}: " + "  ".join(f"r={r}: hub {act(data['hub'],k,r)/act(data['flat'],k,r):.3f} bumps {act(data['bumps'],k,r)/act(data['flat'],k,r):.3f}" for r in (1, 6, 30, 300)))
