"""Checks behind RCD_SPEC.md section 11 (2026-11-12). Run: python3 axiom_checks.py
1. Which weights on clique counts are forced (two independent routes).
2. Overlap additivity: chi has it, a path count does not. Local formula for adding a relation.
3. chi on unrestricted networks: extremes over all small graphs, and the rule run on 24 points.
4. Closed 4D networks: every clique count is fixed by points, 5-cliques and chi.
5. chi of a 4D history given as an order (chains instead of cliques).
"""
import itertools, math, random
from fractions import Fraction
import numpy as np
import networkx as nx


# ---------- clique machinery on bitmask graphs ----------
def masks(G):
    idx = {v: i for i, v in enumerate(G)}
    adj = [0] * len(idx)
    for u, v in G.edges():
        adj[idx[u]] |= 1 << idx[v]
        adj[idx[v]] |= 1 << idx[u]
    return adj


def fvec(adj, verts=None, kmax=40):
    """f[k] = number of fully linked sets of k+1 points inside the vertex mask `verts`."""
    n = len(adj)
    if verts is None:
        verts = (1 << n) - 1
    f = [0] * kmax

    def rec(cand, size):
        while cand:
            v = cand.bit_length() - 1
            cand &= ~(1 << v)
            f[size] += 1
            rec(cand & adj[v], size + 1)

    rec(verts, 0)
    while f and f[-1] == 0:
        f.pop()
    return f


def chi_of(adj, verts=None):
    return sum((-1) ** k * c for k, c in enumerate(fvec(adj, verts)))


# ---------- 1. forced weights ----------
def stirling2(n, k):
    if n == k:
        return 1
    if k == 0 or k > n:
        return 0
    return k * stirling2(n - 1, k) + stirling2(n - 1, k - 1)


def check_weights(D=8):
    print("1. Forced weights on clique counts f_k (k+1 fully linked points)")
    # route A: every fully linked set scores the same as one point
    A = [[Fraction(math.comb(n, k + 1)) for k in range(D)] for n in range(1, D + 1)]
    c = [Fraction(0)] * D
    for n in range(D):  # triangular solve
        c[n] = (1 - sum(A[n][k] * c[k] for k in range(n))) / A[n][n]
    print(f"   route A (complete graph on n points scores 1 for n=1..{D}): weights = {[int(x) for x in c]}")
    # route B: treat every fully linked set as a point (barycentric subdivision) and score again
    M = np.array([[math.factorial(j + 1) * stirling2(i + 1, j + 1) for i in range(D)] for j in range(D)], float)
    vals, vecs = np.linalg.eig(M.T)  # left eigenvectors
    ones = [i for i, v in enumerate(vals) if abs(v - 1) < 1e-9]
    w = np.real(vecs[:, ones[0]])
    w = w / w[0]
    print(f"   route B (score unchanged when relations become the points): eigenvalues of the map = "
          f"{sorted(int(round(v.real)) for v in vals)}")
    print(f"            eigenvalue 1 occurs {len(ones)} time(s); its weights = {[int(round(x)) for x in w]}")
    # sanity: the map M really is 'relations become points' on a random network
    G = nx.gnp_random_graph(9, 0.6, seed=3)
    adj = masks(G)
    f = fvec(adj)
    cl = [frozenset(q) for q in nx.enumerate_all_cliques(G)]
    S = nx.Graph()
    S.add_nodes_from(range(len(cl)))
    for i, a in enumerate(cl):
        for j in range(i):
            if a < cl[j] or cl[j] < a:
                S.add_edge(i, j)
    fs = fvec(masks(S))
    pred = (M[: len(f), : len(f)] @ np.array(f)).astype(int).tolist()
    print(f"   map checked on a random 9-point network: predicted {pred} == counted {fs}: {pred == fs}")


# ---------- 2. overlap additivity and the local formula ----------
def check_overlap(trials=300):
    rng = random.Random(0)
    bad_chi = bad_path = used = 0
    for _ in range(trials):
        n = rng.randint(6, 11)
        G = nx.gnp_random_graph(n, rng.uniform(0.2, 0.8), seed=rng.randint(0, 10**9))
        adj = masks(G)
        a = rng.randint(1, n - 2)
        b = rng.randint(a + 1, n - 1)
        A = (1 << b) - 1                     # points 0..b-1
        B = ((1 << n) - 1) & ~((1 << a) - 1)  # points a..n-1
        for i in range(a):  # premise: no relation runs between A-only and B-only points
            for j in range(b, n):
                adj[i] &= ~(1 << j)
                adj[j] &= ~(1 << i)
        used += 1
        if chi_of(adj) != chi_of(adj, A) + chi_of(adj, B) - chi_of(adj, A & B):
            bad_chi += 1

        def wedges(m):  # 2-step paths between unlinked points
            vs = [i for i in range(n) if m >> i & 1]
            return sum(1 for x in vs for y, z in itertools.combinations([u for u in vs if adj[x] >> u & 1], 2)
                       if not adj[y] >> z & 1)

        if wedges((1 << n) - 1) != wedges(A) + wedges(B) - wedges(A & B):
            bad_path += 1
    print("\n2. Overlap additivity: whole = part A + part B - shared part, when no relation joins A-only to B-only")
    print(f"   chi: {bad_chi} failures in {used} random cases.   2-step-path count: {bad_path} failures in {used}.")
    bad = 0
    for _ in range(300):
        n = rng.randint(4, 12)
        G = nx.gnp_random_graph(n, rng.uniform(0.2, 0.8), seed=rng.randint(0, 10**9))
        non = list(nx.non_edges(G))
        if not non:
            continue
        u, v = rng.choice(non)
        adj = masks(G)
        before = chi_of(adj)
        shared = adj[u] & adj[v]
        adj[u] |= 1 << v
        adj[v] |= 1 << u
        if chi_of(adj) - before != chi_of(adj, shared) - 1:
            bad += 1
    print(f"   change in chi when a relation u-v is drawn = chi(what u and v already share) - 1: {bad} failures in 300.")


# ---------- 3. unrestricted networks ----------
def describe(adj):
    n = len(adj)
    G = nx.Graph([(i, j) for i in range(n) for j in range(i) if adj[i] >> j & 1])
    G.add_nodes_from(range(n))
    comp = nx.complement(G)
    parts = sorted((len(c) for c in nx.connected_components(comp)), reverse=True)
    multipartite = all(comp.subgraph(c).number_of_edges() == len(c) * (len(c) - 1) // 2
                       for c in nx.connected_components(comp))
    return G.number_of_edges(), parts, multipartite, nx.is_bipartite(G)


def run_rule(score_delta, n=24, steps=60000, seed=0):
    """Rate form of the rule on all networks of n points: toggle one relation, accept with min(1, e^(2 dRCD))."""
    rng = random.Random(seed)
    adj = [0] * n
    total = 0
    for _ in range(steps):
        u, v = rng.sample(range(n), 2)
        on = adj[u] >> v & 1
        d = score_delta(adj, u, v, on)
        if d >= 0 or rng.random() < math.exp(2 * d):
            adj[u] ^= 1 << v
            adj[v] ^= 1 << u
            total += d
    return adj, total


def d_chi(sign):
    def f(adj, u, v, on):
        d = chi_of(adj, adj[u] & adj[v]) - 1  # effect of adding u-v
        return sign * (-d if on else d)
    return f


def check_unrestricted():
    print("\n3. chi on unrestricted networks")
    from networkx.generators.atlas import graph_atlas_g
    best = {}
    for G in graph_atlas_g():
        n = len(G)
        if n < 2:
            continue
        x = chi_of(masks(G))
        lo, hi = best.get(n, ((10**9, None), (-10**9, None)))
        if x < lo[0]:
            lo = (x, G)
        if x > hi[0]:
            hi = (x, G)
        best[n] = (lo, hi)
    for n in (5, 6, 7):
        (lo, Glo), (hi, Ghi) = best[n]
        print(f"   all networks on {n} points: chi from {lo} (complete 2-part, sizes {describe(masks(Glo))[1]}) "
              f"to {hi} (no relations)")
    print("   complete k-part networks with 5 points per part (chi = 1 - (-4)^k), against the log of the number of networks:")
    for k in (2, 3, 4, 6, 8, 12):
        n = 5 * k
        print(f"      {n:3d} points: chi = {1 - (-4) ** k:>12d}    ln(#networks) = {n * (n - 1) / 2 * math.log(2):8.0f}")
    for name, sign in (("RCD = +chi", 1), ("RCD = -chi", -1)):
        adj, tot = run_rule(d_chi(sign))
        m, parts, mp, bip = describe(adj)
        shape = f"complete {len(parts)}-part network, part sizes {parts}" if mp else ("dense 2-layer (bipartite) network" if bip else "other")
        print(f"   rule run on 24 points from no relations, {name}: RCD change {tot:+d}, relations {m}/276, ends as: {shape}")


# ---------- 4. closed 4D networks ----------
def faces(facets):
    out = [set() for _ in range(5)]
    for s in facets:
        for k in range(1, 6):
            for q in itertools.combinations(sorted(s), k):
                out[k - 1].add(q)
    return [len(x) for x in out]


def check_4d():
    print("\n4. Closed 4D networks (every 4-clique in exactly two 5-cliques): counts fixed by points, 5-cliques, chi")
    rng = random.Random(1)
    rows = []
    S = [frozenset(c) for c in itertools.combinations(range(6), 5)]  # boundary of a 5-simplex
    rows.append(("5-simplex boundary", faces(S)))
    for target in (30, 120):  # grow by splitting a 5-clique with a new point
        T, nxt = list(S), 6
        while len(T) < target:
            s = T.pop(rng.randrange(len(T)))
            T += [frozenset(q) | {nxt} for q in itertools.combinations(s, 4)]
            nxt += 1
        rows.append((f"grown to {len(T)} 5-cliques", faces(T)))
    cross = [frozenset(2 * i + b for i, b in enumerate(bits)) for bits in itertools.product((0, 1), repeat=5)]
    rows.append(("cross-polytope boundary", faces(cross)))
    rows.append(("CP2, 9 points (published counts)", [9, 36, 84, 90, 36]))
    rows.append(("K3, 16 points (published counts)", [16, 120, 560, 720, 288]))
    ok = True
    for name, f in rows:
        chi = f[0] - f[1] + f[2] - f[3] + f[4]
        n0, n4 = f[0], f[4]
        n2 = 2 * (n0 + n4 - chi)
        n3 = 5 * n4 // 2
        n1 = (3 * n2 - 5 * n4) // 2
        good = [n0, n1, n2, n3, n4] == f
        ok &= good
        print(f"   {name:34s} counts {f}, chi {chi}: predicted from (points, 5-cliques, chi): {good}")
    print(f"   all match: {ok}. So any weighted clique count = a*points + b*(5-cliques) + c*chi on such networks.")


# ---------- 5. histories given as orders ----------
def chi_order(R):
    """chi of the chain complex of an order: sum of the inverse of (I + R), exact integers."""
    n = len(R)
    below = [[j for j in range(i) if R[j][i]] for i in range(n)]
    tot = 0
    x = [0] * n
    for i in range(n):  # x_i = 1 - sum_{j<i} x_j : number of chains ending at i, signed
        x[i] = 1 - sum(x[j] for j in below[i])
        tot += x[i]
    return tot


def check_orders(n=240, reps=5):
    rng = np.random.default_rng(2)

    def close(A):
        R = A.copy()
        for k in range(len(R)):
            R |= np.outer(R[:, k], R[k, :])
        return R

    def sprinkle(d):
        pts = []
        while len(pts) < n:
            t = rng.random() - 0.5
            x = rng.random(d - 1) - 0.5
            if np.linalg.norm(x) < 0.5 - abs(t):
                pts.append((t, *x))
        p = np.array(sorted(pts))
        dt = p[None, :, 0] - p[:, None, 0]
        dx = np.linalg.norm(p[None, :, 1:] - p[:, None, 1:], axis=2)
        return dt > dx

    def layers(sizes, p):
        A = np.zeros((n, n), bool)
        e = np.cumsum([0] + sizes)
        for i in range(len(sizes) - 1):
            A[e[i]:e[i + 1], e[i + 1]:e[i + 2]] = rng.random((sizes[i], sizes[i + 1])) < p
        return close(A)

    cases = [("chain", lambda: np.triu(np.ones((n, n), bool), 1), 1),
             ("flat 2D spacetime, sprinkled", lambda: sprinkle(2), reps),
             ("flat 4D spacetime, sprinkled", lambda: sprinkle(4), reps),
             ("2 random layers", lambda: layers([n // 2, n // 2], 0.5), reps),
             ("3 random layers (Kleitman-Rothschild)", lambda: layers([n // 4, n // 2, n // 4], 0.5), reps),
             ("4 random layers", lambda: layers([n // 4] * 4, 0.5), reps)]
    print(f"\n5. chi of a history given as an order ({n} points; chains play the role of cliques)")
    for name, make, r in cases:
        vals = [chi_order(make()) for _ in range(r)]
        print(f"   {name:40s} chi = {np.mean(vals):>14.1f}   (min {min(vals)}, max {max(vals)})")
    print(f"   ln(number of orders on {n} points) is about {n * n / 4 * math.log(2):.0f}")


if __name__ == "__main__":
    check_weights()
    check_overlap()
    check_unrestricted()
    check_4d()
    check_orders()
