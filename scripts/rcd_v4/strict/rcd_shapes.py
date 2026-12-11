"""Branch (a): the path-count RCD as the action itself. Total RC and RCD = RC/(points+relations) on flat, hub and bump presents.
Usage: python3 rcd_shapes.py Lmax"""
import sys, random
from drc_moves import Present, kuhn
def rc_total(adj, Lmax):
    tot = 0.0
    def go(x, y, used, L):
        nonlocal tot
        if L >= 2 and y > x and y not in adj[x]: tot += 1.0 / L ** 2
        if L == Lmax: return
        for z in adj[y]:
            if z not in used: used.add(z); go(x, z, used, L + 1); used.discard(z)
    for x in list(adj): go(x, x, {x}, 0)
    return tot
Lmax = int(sys.argv[1]); rng = random.Random(1)
flat = Present(*kuhn(6)); cfg = [("flat", flat)]
for n in (40, 80):
    hub = Present(set(flat.tets), flat.nv)
    for _ in range(n):
        c = [m for m in hub.flips23() if 0 in (m[1], m[2])]
        hub.do23(*rng.choice(c))
    cfg.append((f"hub after {n} flips", hub))
for n in (150, 300):
    b = Present(set(flat.tets), flat.nv)
    for _ in range(n): b.do14(rng.choice(sorted(b.tets)))
    cfg.append((f"{n} bumps", b))
for name, P in cfg:
    n0 = len(P.adj); n1 = sum(len(s) for s in P.adj.values()) // 2; rc = rc_total(P.adj, Lmax)
    print(f"Lmax {Lmax} {name:18s} tets {len(P.tets):5d} points {n0} relations {n1} RC {rc:10.1f}  RC/tet {rc/len(P.tets):8.2f}  RCD {rc/(n0+n1):8.3f}")
