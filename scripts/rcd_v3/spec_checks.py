"""Checks behind RCD_SPEC.md (2026-11-12). Run: python3 spec_checks.py
1. The rule e^(dRCD)/Z with reversible rewrites: stationary distribution and equivalent Hamiltonian.
2. Physics-derived count forms (Regge-type clique counts, Euler) on the rcd_v2 suite.
3. Causal-set (Benincasa-Dowker) interval-count form on ordered structures.
"""
import itertools, math, os, sys
import numpy as np
import networkx as nx

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "rcd_v2"))
from suite import suite

TH3, TH4 = math.acos(1 / 3), math.acos(1 / 4)


def check_markov():
    pairs = list(itertools.combinations(range(4), 2))
    states = list(itertools.product([0, 1], repeat=6))
    idx = {s: i for i, s in enumerate(states)}

    def score(s):  # any function of the network will do
        G = nx.Graph([p for p, b in zip(pairs, s) if b])
        G.add_nodes_from(range(4))
        tri = sum(nx.triangles(G).values()) / 3
        wedges = sum(d * (d - 1) / 2 for _, d in G.degree())
        return 0.7 * G.number_of_edges() - 1.1 * tri + 0.3 * wedges

    r = np.array([score(s) for s in states])
    n = len(states)
    A = np.zeros((n, n))
    for s in states:  # rewrites: add or remove one relation (each is the other's reverse)
        for k in range(6):
            t = list(s)
            t[k] ^= 1
            A[idx[s], idx[tuple(t)]] = 1
    W = A * np.exp(r)[None, :]
    P = W / W.sum(1, keepdims=True)  # the rule: P(C -> C') = e^(dRCD) / Z(C)
    vals, vecs = np.linalg.eig(P.T)
    pi = np.real(vecs[:, np.argmax(np.real(vals))])
    pi /= pi.sum()
    pred = np.exp(r) * W.sum(1)
    pred /= pred.sum()
    Q = A * np.exp(r[None, :] - r[:, None])  # same rule as rates
    Q -= np.diag(Q.sum(1))
    pi2 = np.exp(2 * r)
    pi2 /= pi2.sum()
    H = -np.sqrt(pi2)[:, None] * Q / np.sqrt(pi2)[None, :]
    off = H[A == 1]
    ev, evec = np.linalg.eigh((H + H.T) / 2)
    g = np.abs(evec[:, 0])
    g /= g.sum()
    e = np.exp(r) / np.exp(r).sum()
    print("1. Markov check, all 64 networks on 4 points")
    print(f"   per-step rule: max |stationary - e^RCD * sum_nbrs e^RCD| = {np.abs(pi - pred).max():.2e}")
    print(f"   rate rule:     max |e^(2RCD) Q|                         = {np.abs(pi2 @ Q).max():.2e}")
    print(f"   H symmetric: {np.allclose(H, H.T)}, off-diagonal entries all -1: {np.allclose(off, -1)}, "
          f"lowest eigenvalue {ev[0]:.2e}, ground state = e^RCD: {np.allclose(g, e)}")


def clique_counts(G):
    n, m = G.number_of_nodes(), G.number_of_edges()
    if n > 1 and m == n * (n - 1) // 2:
        return [math.comb(n, k) for k in range(1, 6)]
    order = {v: i for i, v in enumerate(G)}
    nb = {v: {u for u in G[v] if order[u] > order[v]} for v in G}
    c = [n, m, 0, 0, 0]
    for v in G:
        for u in nb[v]:
            c3 = nb[v] & nb[u]
            c[2] += len(c3)
            for w in c3:
                c4 = c3 & nb[w]
                c[3] += len(c4)
                for x in c4:
                    c[4] += len(c4 & nb[x])
    return c


def regge4(c):
    return 2 * math.pi * c[2] - 10 * TH4 * c[4]


def regge3(c):
    return 2 * math.pi * c[1] - 6 * TH3 * c[3]


def euler(c):
    return c[0] - c[1] + c[2] - c[3] + c[4]


def check_suite():
    print("\n2. Count forms on the rcd_v2 suite (per point; integ = share of Regge-4 lost when cut in half)")
    print(f"   {'graph':34s} {'n':>4s} {'tri':>7s} {'K5':>8s} {'Regge4':>9s} {'integ':>6s} {'Regge3':>8s} {'Euler':>7s}")
    extra = [("complete 3-part 20+20+20", nx.complete_multipartite_graph(20, 20, 20)),
             ("complete 3-part 40+40+40", nx.complete_multipartite_graph(40, 40, 40))]
    for label, G in suite(big=False) + extra:
        c = clique_counts(G)
        nodes = sorted(G)
        h = len(nodes) // 2
        whole = regge4(c)
        parts = regge4(clique_counts(G.subgraph(nodes[:h]))) + regge4(clique_counts(G.subgraph(nodes[h:])))
        frac = (whole - parts) / whole if abs(whole) > 1e-9 else 0.0
        n = len(G)
        print(f"   {label[:34]:34s} {n:4d} {c[2]:7d} {c[4]:8d} {whole/n:9.2f} {frac:6.2f} {regge3(c)/n:8.2f} {euler(c)/n:7.2f}")


def closure(A):
    R = A.copy()
    for k in range(len(R)):
        R |= np.outer(R[:, k], R[k, :])
    return R


def bd(R):
    Ri = R.astype(np.int64)
    M = Ri @ Ri  # points strictly between each related pair
    n, rel = len(R), int(R.sum())
    k = [int(((M == i) & R).sum()) for i in range(4)]
    bd4 = n - k[0] + 9 * k[1] - 16 * k[2] + 8 * k[3]
    bd2 = n - 2 * k[0] + 4 * k[1] - 2 * k[2]
    return n, k[0], rel - k[0], rel / (n * (n - 1) / 2), bd4 / n, bd2 / n


def check_bd(n=256, reps=10):
    rng = np.random.default_rng(1)
    up = np.triu(np.ones((n, n), bool), 1)

    def kr():
        a, b = n // 4, n // 2
        A = np.zeros((n, n), bool)
        A[:a, a:a + b] = rng.random((a, b)) < 0.5
        A[a:a + b, a + b:] = rng.random((b, n - a - b)) < 0.5
        return closure(A)

    def perc(p):
        return closure(up & (rng.random((n, n)) < p))

    def sprinkle2():
        u, v = rng.random(n), rng.random(n)
        return (u[:, None] < u[None, :]) & (v[:, None] < v[None, :])

    def sprinkle4():
        pts = []
        while len(pts) < n:
            t = rng.random() - 0.5
            x = rng.random(3) - 0.5
            if np.linalg.norm(x) < 0.5 - abs(t):
                pts.append((t, *x))
        p = np.array(pts)
        dt = p[None, :, 0] - p[:, None, 0]
        dx = np.linalg.norm(p[None, :, 1:] - p[:, None, 1:], axis=2)
        return dt > dx

    def grid(side, dim):
        c = np.array(list(itertools.product(range(side), repeat=dim)))
        le = (c[:, None, :] <= c[None, :, :]).all(2)
        return le & ~np.eye(len(c), dtype=bool)

    def bowtie():
        A = np.zeros((n, n), bool)
        h = n // 2
        A[:h, h] = True
        A[h, h + 1:] = True
        return closure(A)

    def tree():
        A = np.zeros((n, n), bool)
        for i in range(1, n):
            A[(i - 1) // 2, i] = True
        return closure(A)

    cases = [("chain (pure order)", lambda: up, 1), ("no relations", lambda: np.zeros((n, n), bool), 1),
             ("3-layer random (KR)", kr, reps), ("random order p=0.02", lambda: perc(0.02), reps),
             ("random order p=0.5", lambda: perc(0.5), reps), ("sprinkled 2D flat", sprinkle2, reps),
             ("sprinkled 4D flat", sprinkle4, reps), ("lattice 16x16", lambda: grid(16, 2), 1),
             ("lattice 4^4", lambda: grid(4, 4), 1), ("binary tree", tree, 1), ("one hub (bow tie)", bowtie, 1)]
    print(f"\n3. Interval-count (Benincasa-Dowker) forms on ordered structures, {n} points")
    print(f"   {'structure':22s} {'direct':>8s} {'indirect':>9s} {'related':>8s} {'BD4/pt':>9s} {'+-':>7s} {'BD2/pt':>8s}")
    for label, make, r in cases:
        rows = np.array([bd(make()) for _ in range(r)])
        m, s = rows.mean(0), rows.std(0)
        print(f"   {label:22s} {m[1]:8.0f} {m[2]:9.0f} {m[3]:8.2f} {m[4]:9.2f} {s[4]:7.2f} {m[5]:8.2f}")


if __name__ == "__main__":
    check_markov()
    check_suite()
    check_bd()
