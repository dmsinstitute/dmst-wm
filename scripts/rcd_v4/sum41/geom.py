# Geometry of presents (dual graph of 4-cliques): mean distance, ball volumes, spectral dimension.
# usage: geom.py file.presents [more ...]   |  geom.py --ref   (flat 3-torus references, Kuhn subdivision)
import sys, itertools, numpy as np
from collections import deque

def load(path):
    out = []; f = open(path); line = f.readline()
    while line:
        _, n3, n0 = line.split(); n3 = int(n3)
        adj = [list(map(int, f.readline().split())) for _ in range(n3)]
        out.append((n3, int(n0), adj)); line = f.readline()
    return out

def stats(adj, rmax=30):
    n = len(adj); tot = 0.0; vol = np.zeros(rmax + 1); diam = 0
    for s in range(n):
        d = [-1] * n; d[s] = 0; q = deque([s]); sh = np.zeros(rmax + 1)
        while q:
            x = q.popleft()
            if d[x] <= rmax: sh[d[x]] += 1
            for y in adj[x]:
                if d[y] < 0: d[y] = d[x] + 1; q.append(y)
        tot += sum(d) / (n - 1); diam = max(diam, max(d)); vol += np.cumsum(sh)
    return tot / n, diam, vol / n

def specdim(adj, steps=(8, 16, 32, 64)):
    n = len(adj); T = np.zeros((n, n))
    for i, a in enumerate(adj):
        for j in a: T[i, j] += 1.0 / len(a)
    out = {}; P = np.eye(n); ret = {}
    for s in range(1, max(steps) + 2):
        P = P @ T
        ret[s] = np.trace(P) / n
    for a, b in zip(steps[:-1], steps[1:]):
        pa = ret[a] + ret[a + 1]; pb = ret[b] + ret[b + 1]
        out[(a, b)] = -2 * np.log(pb / pa) / np.log(b / a)
    return out

def torus(L):
    tets = []
    for i, j, k in itertools.product(range(L), repeat=3):
        for perm in itertools.permutations(range(3)):
            p = [i, j, k]; vs = [tuple(p)]
            for ax in perm:
                p = list(p); p[ax] = (p[ax] + 1) % L; vs.append(tuple(p))
            tets.append(frozenset(vs))
    faces = {}
    for t, T in enumerate(tets):
        for f in itertools.combinations(sorted(T), 3): faces.setdefault(f, []).append(t)
    adj = [[] for _ in tets]
    for f, ts in faces.items():
        assert len(ts) == 2
        adj[ts[0]].append(ts[1]); adj[ts[1]].append(ts[0])
    return adj

def report(name, adjs, n0=None):
    r = [stats(a) for a in adjs]; n = np.mean([len(a) for a in adjs])
    md = np.mean([x[0] for x in r]); sd = np.std([x[0] for x in r]) / max(1, np.sqrt(len(r))); dm = np.mean([x[1] for x in r])
    vol = np.mean([x[2] for x in r], 0)
    sdim = {}
    for a in adjs[:4]:
        for k, v in specdim(a).items(): sdim.setdefault(k, []).append(v)
    print(f"{name}: size {n:.0f}" + (f" points/size {n0:.3f}" if n0 else "") + f" mean distance {md:.2f} +- {sd:.2f} diameter {dm:.1f}")
    print("   ball volume r=1..10:", np.round(vol[1:11], 1).tolist())
    print("   spectral dimension by step range:", {k: round(float(np.mean(v)), 2) for k, v in sdim.items()})
    return md

if __name__ == "__main__":
    if sys.argv[1] == "--ref":
        for L in (3, 4, 5): report(f"flat 3-torus L={L}", [torus(L)])
    else:
        for p in sys.argv[1:]:
            ps = load(p)
            if ps: report(p.split("/")[-1], [x[2] for x in ps], np.mean([x[1] / x[0] for x in ps]))
