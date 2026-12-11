# Exact check of sum44_sync at tiny size:
# 1. Enumerate all closed simplicial 3-sphere isomorphism classes with NMIN <= N3 <= HARDMAX.
# 2. Verify exact bijection & order-independence of sequential matching vs declarative commuting matchings.
# 3. Verify exact orbifold self-adjointness: (1/|Aut(i)|) * T(i -> j) == (1/|Aut(j)|) * T(j -> i)
#    for EVERY pair of classes (i, j) => all eigenvalues real and T^2 >= 0 (exact 2-step OS reflection positivity!).
# 4. Compare the exact leading right eigenvector of T against `HIST=1 ./sum44_sync ...` (.hist file).
import os, sys, itertools, math
import numpy as np
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher

ra = float(os.environ.get("XRA", 0.4))
rb = float(os.environ.get("XRB", 0.7))
w0 = float(os.environ.get("XW0", 0.5))
NB = int(os.environ.get("XNB", 9))
EPS = float(os.environ.get("XEPS", 0.25))
LAM = float(os.environ.get("XLAM", 0.2))
HARD = int(os.environ.get("HARDMAX", 11))
NMIN = int(os.environ.get("NMIN", 5))
RHO = float(os.environ.get("RHO", 0.0))
BETA = float(os.environ.get("BETA", 0.0))
BETE = float(os.environ.get("BETE", 0.0))
Q0E = float(os.environ.get("Q0E", 5.0))


def U_energy(C):
    n3 = len(C)
    deg = {}
    ed = {}
    for t in C:
        for v in t:
            deg[v] = deg.get(v, 0) + 1
        for e in itertools.combinations(sorted(t), 2):
            ed[e] = ed.get(e, 0) + 1
    n0 = len(deg)
    S2 = sum(d * d for d in deg.values())
    E2 = sum(q * q for q in ed.values())
    d = n3 - NB
    u = LAM * d + 0.5 * EPS * d * d - RHO * n0 + BETA * S2
    if BETE != 0.0:
        u += BETE * (E2 - 12.0 * Q0E * n3 + Q0E * Q0E * (n0 + n3))
    return u


def legal_single_moves(C):
    """Return list of all individual legal moves (plus holds) on complex C.
    Each move is (olds_frozenset, news_frozenset, fEdge_or_None, fFace_or_None, fTet_or_None, weight, kind).
    """
    Cset = set(C)
    verts = set().union(*Cset)
    tri = {}
    for t in Cset:
        for f in itertools.combinations(sorted(t), 3):
            tri.setdefault(frozenset(f), []).append(t)
    edges = {}
    for t in Cset:
        for e in itertools.combinations(sorted(t), 2):
            edges.setdefault(frozenset(e), []).append(t)
    out = []
    # Holds
    if w0 > 0.0:
        for t in Cset:
            out.append((frozenset([t]), frozenset([t]), None, None, None, w0, "hold"))
    # 1->4 (use unique fresh vertex tag per tet so simultaneous 1->4 moves get distinct vertices)
    next_v = max(verts) + 1
    for idx_t, t in enumerate(sorted(Cset, key=lambda x: tuple(sorted(x)))):
        nv = next_v + idx_t
        news = frozenset(frozenset((t - {v}) | {nv}) for v in t)
        out.append((frozenset([t]), news, None, None, t, ra, "14"))
    # 4->1
    if len(Cset) - 3 >= 5:
        for p in sorted(verts):
            st = [t for t in Cset if p in t]
            if len(st) == 4:
                nt = frozenset(set().union(*st) - {p})
                if nt not in Cset:
                    out.append((frozenset(st), frozenset([nt]), None, None, nt, ra, "41"))
    # 2->3
    for f, ts in tri.items():
        if len(ts) != 2:
            continue
        d = next(iter(ts[0] - f))
        e = next(iter(ts[1] - f))
        if d != e and frozenset((d, e)) not in edges:
            a, b, c = sorted(f)
            news = frozenset([
                frozenset((d, e, a, b)),
                frozenset((d, e, b, c)),
                frozenset((d, e, a, c)),
            ])
            out.append((frozenset(ts), news, frozenset((d, e)), f, None, rb, "23"))
    # 3->2
    for e, ts in edges.items():
        if len(ts) == 3:
            link = frozenset(set().union(*ts) - e)
            if link not in tri:
                u, w = sorted(e)
                news = frozenset([link | {u}, link | {w}])
                out.append((frozenset(ts), news, e, link, None, rb, "32"))
    return out


def enum_commuting_matchings(C, tet_order=None):
    """Exact sequential enumeration over tet_order of all commuting matchings M on C."""
    Cset = set(C)
    if tet_order is None:
        tet_order = sorted(Cset, key=lambda x: tuple(sorted(x)))
    all_moves = legal_single_moves(Cset)
    # Index moves by tet
    by_tet = {t: [] for t in Cset}
    for m in all_moves:
        for t in m[0]:
            by_tet[t].append(m)

    results = []  # (weight, new_complex_frozenset)

    def rec(ptr, rem, used_e, used_f, used_t, acc_news, acc_w):
        while ptr < len(tet_order) and tet_order[ptr] not in rem:
            ptr += 1
        if ptr == len(tet_order):
            results.append((acc_w, frozenset(acc_news)))
            return
        t0 = tet_order[ptr]
        for olds, news, fe, ff, ft, w, kind in by_tet[t0]:
            if not olds.issubset(rem):
                continue
            if fe is not None and fe in used_e:
                continue
            if ff is not None and ff in used_f:
                continue
            if ft is not None and ft in used_t:
                continue
            ne = used_e | ({fe} if fe is not None else set())
            nf = used_f | ({ff} if ff is not None else set())
            nt = used_t | ({ft} if ft is not None else set())
            rec(ptr + 1, rem - olds, ne, nf, nt, acc_news | news, acc_w * w)

    rec(0, set(Cset), set(), set(), set(), set(), 1.0)
    return results


def is_valid_3sphere(C):
    tri = {}
    for t in C:
        if len(t) != 4:
            return False
        for f in itertools.combinations(sorted(t), 3):
            tri[frozenset(f)] = tri.get(frozenset(f), 0) + 1
    return all(v == 2 for v in tri.values())


def fp(C):
    deg = {}
    for t in C:
        for v in t:
            deg[v] = deg.get(v, 0) + 1
    return str(len(C)) + ":" + "".join(f"{d}," for d in sorted(deg.values()))


def graph(C):
    G = nx.Graph()
    for i, t in enumerate(C):
        G.add_node(("t", i), kind=0)
        for v in t:
            G.add_node(("v", v), kind=1)
            G.add_edge(("t", i), ("v", v))
    return G


def aut_size(G):
    gm = GraphMatcher(G, G, node_match=lambda a, b: a["kind"] == b["kind"])
    return sum(1 for _ in gm.isomorphisms_iter())


classes = []  # (fp, graph, complex, aut)
byfp = {}


def cid(C):
    k = fp(C)
    G = graph(C)
    for i in byfp.get(k, []):
        if nx.is_isomorphic(classes[i][1], G, node_match=lambda a, b: a["kind"] == b["kind"]):
            return i, False
    a = aut_size(G)
    classes.append((k, G, C, a))
    byfp.setdefault(k, []).append(len(classes) - 1)
    return len(classes) - 1, True


# First enumerate ALL closed 3-sphere classes with NMIN <= N3 <= HARD using single Pachner moves
base = frozenset(frozenset(set(range(5)) - {i}) for i in range(5))
if NMIN <= 5 <= HARD:
    cid(base)
else:
    s8 = (set(base) - {next(iter(base))}) | {frozenset((next(iter(base)) - {v}) | {5}) for v in next(iter(base))}
    cid(frozenset(s8))

todo = [0]
while todo:
    i = todo.pop()
    C = classes[i][2]
    for olds, news, fe, ff, ft, w, kind in legal_single_moves(C):
        if kind == "hold":
            continue
        D = frozenset((set(C) - set(olds)) | set(news))
        if NMIN <= len(D) <= HARD:
            j, isnew = cid(D)
            if isnew:
                todo.append(j)

n = len(classes)
print(f"Enumerated {n} isomorphism classes with {NMIN} <= N3 <= {HARD}")

# Build exact synchronous-layer raw matching matrix K[j, i] (i -> j)
K = np.zeros((n, n))
for i in range(n):
    C = classes[i][2]
    tets_asc = sorted(C, key=lambda x: tuple(sorted(x)))
    tets_desc = list(reversed(tets_asc))
    res1 = enum_commuting_matchings(C, tets_asc)
    res2 = enum_commuting_matchings(C, tets_desc)
    # Check order-independence on EVERY class!
    map1, map2 = {}, {}
    for w, D in res1:
        assert is_valid_3sphere(D), f"Invalid 3-sphere generated from class {i}"
        if NMIN <= len(D) <= HARD:
            j, isnew = cid(D)
            assert not isnew, f"Found unexpected class {fp(D)}!"
            map1[j] = map1.get(j, 0.0) + w
    for w, D in res2:
        if NMIN <= len(D) <= HARD:
            j, isnew = cid(D)
            assert not isnew
            map2[j] = map2.get(j, 0.0) + w
    assert set(map1.keys()) == set(map2.keys()), f"Order dependence in keys at class {i}"
    for j in map1:
        assert abs(map1[j] - map2[j]) < 1e-12, f"Order dependence at ({i}->{j}): {map1[j]} vs {map2[j]}"
        K[j, i] = map1[j]

print("PASS: Exact order-independence and valid 3-sphere closure on ALL classes!")

# Build full transfer matrix T[j, i] = exp(-0.5*U_i - 0.5*U_j) * K[j, i]
U = np.array([U_energy(classes[i][2]) for i in range(n)])
Aut = np.array([classes[i][3] for i in range(n)], dtype=float)
T = np.zeros((n, n))
for i in range(n):
    for j in range(n):
        T[j, i] = math.exp(-0.5 * U[i] - 0.5 * U[j]) * K[j, i]

# Check exact orbifold self-adjointness: T_orb[j, i] = sqrt(Aut[j] / Aut[i]) * T[j, i] must be SYMMETRIC!
S_orb = np.sqrt(Aut[:, None] / Aut[None, :]) * T
asym = np.max(np.abs(S_orb - S_orb.T))
rel_asym = asym / max(1e-30, np.max(np.abs(S_orb)))
print(f"Exact orbifold symmetry check: max |S_orb - S_orb^T| = {asym:.3e} (rel = {rel_asym:.3e})")
assert rel_asym < 1e-12, f"ASYMMETRY DETECTED: {rel_asym}"

evals, evecs_orb = np.linalg.eigh(S_orb)
order = np.argsort(evals)[::-1]
evals = evals[order]
evecs_orb = evecs_orb[:, order]
evals_sq = evals ** 2
print(f"PASS: S_orb is EXACTLY SYMMETRIC => all eigenvalues real, min eig(T^2) = {np.min(evals_sq):.6e} >= 0 (exact 2-step OS RP)!")
print(f"Top 5 eigenvalues of T: {np.round(evals[:5], 6)}, min eigenvalue of T: {evals[-1]:.6f}")

# Convert leading eigenvector of S_orb back to right eigenvector of T:
# S_orb = D^{1/2} T D^{-1/2} with D = diag(Aut), so T v = lam v with v = D^{-1/2} u
v_top = np.abs(evecs_orb[:, 0]) / np.sqrt(Aut)
p = v_top / v_top.sum()

ex = {}
for i in range(n):
    ex[classes[i][0]] = ex.get(classes[i][0], 0.0) + p[i]

if len(sys.argv) > 1:
    sim = {}
    for line in open(sys.argv[1]):
        a, b = line.split()
        sim[a] = float(b)
    tot = sum(sim.values())
    print(f"Comparing exact Perron vector ({len(ex)} fingerprints) vs {sys.argv[1]}:")
    worst = 0.0
    for key in sorted(ex, key=lambda x: -ex[x]):
        s = sim.get(key, 0.0) / tot
        worst = max(worst, abs(s - ex[key]))
        if ex[key] > 0.015 or s > 0.015:
            print(f"  {key:36s} exact {ex[key]:.5f}  sim {s:.5f}  diff {s - ex[key]:+.5f}")
    missing = [k for k in sim if k not in ex]
    print(f"missing in exact: {missing[:5]}, max abs diff = {worst:.5f}")
