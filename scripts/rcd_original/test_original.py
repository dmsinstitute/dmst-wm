"""Tests David's two RCD definitions as recorded in the WM.

current (15592efd): per point, neighborhood = entities within RADIUS relations; RC = sum over pairs in the
  neighborhood not directly related of (simple paths between them of length L <= LMAX) * 1/L^2;
  RCD(point) = RC / (entities + relations in the neighborhood); RCD(system) = sum over points.
draft C_D (f34cdea4, notes): C_D = sum_i sum_{k=1..KMAX} n(R^k(E_i)) / (n(E_T) + n(R(E_T))),
  with R^k(E_i) read literally as the set of entities reached by k relation steps (walks of length k).
Integration = (RCD(whole) - RCD(half A) - RCD(half B)) / RCD(whole). Relations symmetric.
"""
import itertools, random, sys
import networkx as nx
import numpy as np

RADIUS, LMAX, KMAX = 3, 6, 4


def rc_paths(H):
    adj = {u: set(H[u]) for u in H}
    total = 0.0

    def dfs(start, u, seen, L):
        nonlocal total
        for v in adj[u]:
            if v in seen:
                continue
            if L + 1 >= 2 and v not in adj[start]:
                total += 1.0 / (L + 1) ** 2
            if L + 1 < LMAX:
                seen.add(v)
                dfs(start, v, seen, L + 1)
                seen.remove(v)

    for a in H:
        dfs(a, a, {a}, 0)
    return total / 2


def current(G):
    cache, tot = {}, 0.0
    for p in G:
        ball = frozenset(nx.single_source_shortest_path_length(G, p, cutoff=RADIUS))
        if ball not in cache:
            H = G.subgraph(ball)
            m = H.number_of_edges()
            cache[ball] = rc_paths(H) / (len(H) + m) if m else 0.0
        tot += cache[ball]
    return tot


def draft(G):
    n, m = len(G), G.number_of_edges()
    if m == 0:
        return 0.0
    A = nx.to_numpy_array(G, nodelist=list(G)) > 0
    P = np.eye(n, dtype=bool)
    tot = 0
    for _ in range(KMAX):
        P = (P.astype(np.int32) @ A.astype(np.int32)) > 0
        tot += P.sum()
    return tot / (n + m)


def integ(f, G):
    w = f(G)
    nodes = sorted(G)
    h = len(nodes) // 2
    parts = f(G.subgraph(nodes[:h])) + f(G.subgraph(nodes[h:]))
    return (w - parts) / w if w else 0.0


def rel(G):
    return nx.convert_node_labels_to_integers(G, ordering="sorted")


def table(f, rows):
    print(f"{'graph':34s} {'n':>4s} {'deg':>6s} {'per point':>12s} {'integ':>7s}", flush=True)
    for name, G in rows:
        print(f"{name:34s} {len(G):4d} {2*G.number_of_edges()/len(G):6.2f} {f(G)/len(G):12.3f} {integ(f, G):7.3f}", flush=True)


def two_hubs(k):
    G = nx.Graph([(0, 1)])
    for i in range(k):
        G.add_edge(0, 2 + 2 * i)
        G.add_edge(1, 3 + 2 * i)
    return G


def grow(f, steps, sample, seed=0):
    rng = random.Random(seed)
    G = nx.path_graph(2)
    for _ in range(steps):
        base, n, cands = f(G), len(G), []
        for u in list(G):
            H = G.copy(); H.add_edge(u, n); cands.append((f(H) - base, H))
        for u, v in itertools.combinations(list(G), 2):
            if not G.has_edge(u, v):
                H = G.copy(); H.add_edge(u, v); cands.append((f(H) - base, H))
        if sample:
            d = np.array([c[0] for c in cands])
            w = np.exp(d - d.max())
            G = cands[rng.choices(range(len(cands)), weights=w)[0]][1]
        else:
            G = max(cands, key=lambda c: c[0])[1]
    degs = sorted((d for _, d in G.degree()), reverse=True)
    print(f"  entities {len(G)}, relations {G.number_of_edges()}, top degrees {degs[:6]}, diameter {nx.diameter(G)}, "
          f"loops {G.number_of_edges()-len(G)+1}, per point {f(G)/len(G):.3f}", flush=True)


if __name__ == "__main__":
    name = sys.argv[1]
    f = {"current": current, "draft": draft}[name]
    print(f"===== {name} =====")
    print("-- extremes and noise sweep (n=24)")
    rows = [("no relations", nx.empty_graph(24)), ("complete", nx.complete_graph(24))]
    rows += [(f"random q={q}", nx.gnp_random_graph(24, q, seed=1)) for q in (0.1, 0.2, 0.35, 0.5, 0.7, 0.9)]
    table(f, rows)
    print("-- order vs structure vs noise (n=64)")
    mod = nx.Graph(nx.stochastic_block_model([16] * 4, [[0.3 if i == j else 0.02 for j in range(4)] for i in range(4)], seed=1))
    table(f, [("ring", nx.cycle_graph(64)), ("2D lattice 8x8", rel(nx.grid_2d_graph(8, 8))), ("3D lattice 4^3", rel(nx.grid_graph(dim=[4] * 3))),
              ("binary tree (63)", nx.balanced_tree(2, 5)), ("star (64)", nx.star_graph(63)), ("two linked hubs (64)", two_hubs(31)),
              ("modular 4x16", mod), ("random, same n,m as modular", nx.gnm_random_graph(64, mod.number_of_edges(), seed=1)),
              ("small world WS k=4 p=0.1", nx.watts_strogatz_graph(64, 4, 0.1, seed=1))])
    print("-- rock vs brain: integration as size grows")
    table(f, [(f"2D lattice {s}x{s}", rel(nx.grid_2d_graph(s, s))) for s in (6, 10, 14)] +
             [(f"3D lattice {s}^3", rel(nx.grid_graph(dim=[s] * 3))) for s in (4, 5, 6)] +
             [(f"modular {k}x16", nx.Graph(nx.stochastic_block_model([16] * k, [[0.3 if i == j else 0.08 / k for j in range(k)] for i in range(k)], seed=1))) for k in (4, 8, 12)])
    print("-- growth, 25 steps: greedy, then e^(dRCD)/Z sampled x2")
    grow(f, 25, False)
    for s in (1, 2):
        grow(f, 25, True, s)
