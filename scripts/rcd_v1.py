"""RCD v1 candidate: scoreboard on standard graphs, and a greedy growth run.

Per point p: take the neighborhood N = entities within R relations of p (induced subgraph).
RC(N) = sum over pairs in N that are not directly related of 1/d^2, d = shortest path inside N.
RCD(p) = RC(N) / (entities in N + relations in N).
RCD(system) = sum of RCD(p) over its points, neighborhoods taken inside the system.
Integration over a partition = RCD(whole) - sum of RCD(parts).
Relations are treated as symmetric here.
"""
import itertools
import random
import sys

import networkx as nx
import numpy as np
from scipy.sparse.csgraph import shortest_path

R = 3  # neighborhood radius; the longest indirect relation inside a neighborhood is 2R = 6


def rc_size(G, nodes):
    H = G.subgraph(nodes)
    n, m = H.number_of_nodes(), H.number_of_edges()
    if m == 0:
        return 0.0, n
    D = shortest_path(nx.to_scipy_sparse_array(H, format="csr"), method="D", unweighted=True)
    mask = np.isfinite(D) & (D >= 2)
    return float((1.0 / D[mask] ** 2).sum() / 2), n + m


def point_rcds(G):
    cache, out = {}, {}
    for p in G:
        ball = frozenset(nx.single_source_shortest_path_length(G, p, cutoff=R))
        if ball not in cache:
            rc, size = rc_size(G, ball)
            cache[ball] = rc / size
        out[p] = cache[ball]
    return out


def rcd(G):
    return sum(point_rcds(G).values())


def integration_fraction(G, part_a):
    whole = rcd(G)
    if whole == 0:
        return 0.0
    a = G.subgraph(part_a)
    b = G.subgraph(set(G) - set(part_a))
    return (whole - rcd(a) - rcd(b)) / whole


def first_half(G):
    nodes = sorted(G)
    return nodes[: len(nodes) // 2]


def scoreboard():
    rows = []

    def add(name, G, half=None):
        vals = point_rcds(G)
        mean = sum(vals.values()) / len(vals)
        phi = integration_fraction(G, half if half is not None else first_half(G))
        deg = 2 * G.number_of_edges() / G.number_of_nodes()
        rows.append((name, G.number_of_nodes(), deg, mean, phi))

    add("no relations (400)", nx.empty_graph(400))
    add("complete (60)", nx.complete_graph(60))
    add("dense random q=0.5 (100)", nx.gnp_random_graph(100, 0.5, seed=1))
    add("ring (400)", nx.cycle_graph(400))
    add("2D lattice 20x20", nx.convert_node_labels_to_integers(nx.grid_2d_graph(20, 20), ordering="sorted"))
    for side in (8, 12, 16):
        G = nx.convert_node_labels_to_integers(nx.grid_graph(dim=[side] * 3), ordering="sorted")
        add(f"3D lattice {side}^3", G)
    tree = nx.balanced_tree(2, 8)
    cut = tree.copy()
    cut.remove_node(0)
    add("binary tree (511)", tree, [0] + sorted(nx.node_connected_component(cut, 1)))
    add("small world WS k=6 p=0.1 (400)", nx.watts_strogatz_graph(400, 6, 0.1, seed=1))
    sizes = [50] * 8
    probs = [[0.14 if i == j else 0.004 for j in range(8)] for i in range(8)]
    mod = nx.stochastic_block_model(sizes, probs, seed=1)
    add("modular 8x50 (400)", nx.Graph(mod))
    add("random, same size and relations as modular", nx.gnm_random_graph(400, mod.number_of_edges(), seed=1))
    add("random regular deg 6 (400)", nx.random_regular_graph(6, 400, seed=1))
    for n in (100, 400):
        add(f"star ({n})", nx.star_graph(n - 1))

    print(f"{'graph':44s} {'n':>5s} {'deg':>6s} {'RCD/point':>10s} {'integ. frac (halves)':>21s}")
    for name, n, deg, mean, phi in rows:
        print(f"{name:44s} {n:5d} {deg:6.2f} {mean:10.3f} {phi:21.3f}")


def path_length_shares():
    """Share of the simple-path-count RC (1/L^2 weights, L <= 6) contributed by each L, in one neighborhood."""
    for name, G, p in (("2D lattice", nx.grid_2d_graph(9, 9), (4, 4)),
                       ("random regular deg 4", nx.random_regular_graph(4, 200, seed=1), 0)):
        H = G.subgraph(nx.single_source_shortest_path_length(G, p, cutoff=R))
        by_len = [0.0] * 7
        for a, b in itertools.combinations(H, 2):
            if H.has_edge(a, b):
                continue
            for path in nx.all_simple_paths(H, a, b, cutoff=6):
                by_len[len(path) - 1] += 1.0 / (len(path) - 1) ** 2
        total = sum(by_len)
        print(name, "share of path-count RC by L=2..6:", [round(x / total, 3) for x in by_len[2:]])


def small_rcd(A):
    """System RCD for a small graph given as a boolean adjacency matrix."""
    n = len(A)

    def dist(M):
        D = np.full(M.shape, np.inf)
        np.fill_diagonal(D, 0)
        reach, step = np.eye(len(M), dtype=bool), np.eye(len(M), dtype=bool)
        for k in range(1, 2 * R + 1):
            step = (step.astype(np.uint8) @ M.astype(np.uint8)) > 0
            new = step & ~reach
            if not new.any():
                break
            D[new] = k
            reach |= new
        return D

    D = dist(A)
    total, cache = 0.0, {}
    for p in range(n):
        idx = np.flatnonzero(D[p] <= R)
        key = idx.tobytes()
        if key not in cache:
            sub = A[np.ix_(idx, idx)]
            Ds = dist(sub)
            mask = np.isfinite(Ds) & (Ds >= 2)
            cache[key] = ((1.0 / Ds[mask] ** 2).sum() / 2) / (len(idx) + sub.sum() / 2)
        total += cache[key]
    return total


def grow(steps, sample, seed=0):
    rng = random.Random(seed)
    A = np.zeros((2, 2), dtype=bool)
    A[0, 1] = A[1, 0] = True
    for _ in range(steps):
        n = len(A)
        base = small_rcd(A)
        cands = []
        for u in range(n):  # new entity related to u
            B = np.zeros((n + 1, n + 1), dtype=bool)
            B[:n, :n] = A
            B[u, n] = B[n, u] = True
            cands.append((small_rcd(B) - base, B))
        for u, v in itertools.combinations(range(n), 2):  # new relation between existing entities
            if not A[u, v]:
                B = A.copy()
                B[u, v] = B[v, u] = True
                cands.append((small_rcd(B) - base, B))
        if sample:
            w = np.exp(np.array([c[0] for c in cands]) - max(c[0] for c in cands))
            A = cands[rng.choices(range(len(cands)), weights=w)[0]][1]
        else:
            A = max(cands, key=lambda c: c[0])[1]
    G = nx.from_numpy_array(A)
    degs = sorted((d for _, d in G.degree()), reverse=True)
    print(f"  entities {len(A)}, relations {G.number_of_edges()}, top degrees {degs[:6]}, "
          f"diameter {nx.diameter(G)}, cycles {G.number_of_edges() - len(A) + 1}, RCD {small_rcd(A):.2f}")


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("all", "score"):
        scoreboard()
    if what in ("all", "paths"):
        path_length_shares()
    if what in ("all", "grow"):
        print("greedy growth, 30 steps:")
        grow(30, sample=False)
        for seed in (1, 2):
            print(f"sampled growth e^(delta RCD)/Z, 30 steps, seed {seed}:")
            grow(30, sample=True, seed=seed)
