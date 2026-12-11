# Exact check of sum41 at tiny size: enumerate all presents with 6 <= size <= HARDMAX,
import os
# build the matrix c^{-1} W on isomorphism classes, compare its Perron vector with the walkers.
import sys, itertools, math, numpy as np, networkx as nx
from networkx.algorithms import bipartite
ra, rb, NB, EPS, LAM, HARD = float(os.environ.get("XRA", 1.0)), float(os.environ.get("XRB", 0.7)), 11, 0.3, 0.3, 14

RHO = float(os.environ.get('RHO', 0)); BETA = float(os.environ.get('BETA', 0))
BETE = float(os.environ.get('BETE', 0)); Q0E = float(os.environ.get('Q0E', 5))   # + BETE*sum_relations (q-Q0E)^2 (sum43)
if 'XEPS' in os.environ: EPS = float(os.environ['XEPS'])
if 'XLAM' in os.environ: LAM = float(os.environ['XLAM'])   # c = size - RHO*points + BETA*S2 (sum42)
def moves(C):
    C = set(C); out = []
    verts = set().union(*C)
    tri = {}
    for t in C:
        for f in itertools.combinations(sorted(t), 3): tri.setdefault(frozenset(f), []).append(t)
    edges = {}
    for t in C:
        for e in itertools.combinations(sorted(t), 2): edges.setdefault(frozenset(e), []).append(t)
    n3 = len(C); new = max(verts) + 1
    if n3 + 3 <= HARD:
        for t in C:
            D = (C - {t}) | {frozenset((t - {v}) | {new}) for v in t}; out.append((ra, D))
    if n3 - 3 >= 6:
        for p in verts:
            st = [t for t in C if p in t]
            if len(st) == 4:
                nt = frozenset(set().union(*st) - {p})
                if nt not in C: out.append((ra, (C - set(st)) | {nt}))
    if n3 + 1 <= HARD:
        for f, ts in tri.items():
            d = next(iter(ts[0] - f)); e = next(iter(ts[1] - f))
            if d != e and frozenset((d, e)) not in edges:
                a, b, c = sorted(f)
                out.append((rb, (C - set(ts)) | {frozenset((d, e, a, b)), frozenset((d, e, b, c)), frozenset((d, e, a, c))}))
    if n3 - 1 >= 6:
        for e, ts in edges.items():
            if len(ts) == 3:
                link = frozenset(set().union(*ts) - e)
                if link not in tri:
                    u, w = sorted(e)
                    out.append((rb, (C - set(ts)) | {link | {u}, link | {w}}))
    return out
def fp(C):
    deg = {}
    for t in C:
        for v in t: deg[v] = deg.get(v, 0) + 1
    return str(len(C)) + ":" + "".join(f"{d}," for d in sorted(deg.values()))
def graph(C):
    G = nx.Graph()
    for i, t in enumerate(C):
        for v in t: G.add_edge(("t", i), ("v", v))
    return G
classes = []  # (fp, graph, complex)
byfp = {}
def cid(C):
    k = fp(C); G = graph(C)
    for i in byfp.get(k, []):
        if nx.is_isomorphic(classes[i][1], G): return i, False
    classes.append((k, G, C)); byfp.setdefault(k, []).append(len(classes) - 1)
    return len(classes) - 1, True
base = [frozenset(set(range(5)) - {i}) for i in range(5)]
start = (set(base) - {base[0]}) | {frozenset((base[0] - {v}) | {5}) for v in base[0]}
cid(frozenset(start)); todo = [0]; K = {}
while todo:
    i = todo.pop()
    for w, D in moves(classes[i][2]):
        j, isnew = cid(frozenset(D))
        if isnew: todo.append(j)
        K[(j, i)] = K.get((j, i), 0) + w
n = len(classes); M = np.zeros((n, n))
for (j, i), w in K.items():
    s = len(classes[j][2]); d = s - NB
    dg = {}
    for t in classes[j][2]:
        for v in t: dg[v] = dg.get(v, 0) + 1
    cc = s - RHO * len(dg) + BETA * sum(x * x for x in dg.values())
    eg = {}
    for t in classes[j][2]:
        for e in itertools.combinations(sorted(t), 2): eg[e] = eg.get(e, 0) + 1
    cc += BETE * sum((q - Q0E) ** 2 for q in eg.values())
    M[j, i] = w / cc * math.exp(-LAM * d - 0.5 * EPS * d * d)
ev, vec = np.linalg.eig(M); k = np.argmax(ev.real); p = np.abs(vec[:, k].real); p /= p.sum()
ex = {}
for i in range(n): ex[classes[i][0]] = ex.get(classes[i][0], 0) + p[i]
sim = {}
for line in open(sys.argv[1]):
    a, b = line.split(); sim[a] = int(b)
tot = sum(sim.values())
print("classes", n, "fingerprints", len(ex), "top eigenvalue", ev.real[k])
worst = 0
for key in sorted(ex, key=lambda x: -ex[x]):
    s = sim.get(key, 0) / tot; worst = max(worst, abs(s - ex[key]))
    if ex[key] > 0.02: print(f"{key:40s} exact {ex[key]:.4f} sim {s:.4f}")
print("missing in exact:", [k for k in sim if k not in ex][:5], "max abs diff", round(worst, 4))
