"""Path count x specificity, with and without the 'not directly related' rule; key graphs and scaling."""
import sys
import networkx as nx
import numpy as np
from suite import relabel, modular, hub_modules, hierarchical, star_of_stars

R, LMAX = 3, 6


def pathcount(H, exclude):
    A = nx.to_numpy_array(H)
    n = len(A)
    D = np.diag(A.sum(1))
    I = np.eye(n)
    prev, cur = A, A @ A - D
    P = cur / 4.0
    for L in range(3, LMAX + 1):
        prev, cur = cur, cur @ A - prev @ (D - I)
        P += cur / L ** 2
    if exclude:
        P[A > 0] = 0.0
    np.fill_diagonal(P, 0.0)
    return np.clip(P, 0.0, None)


def phi(K):
    W = K.sum()
    if W <= 0:
        return 0.0, 0.0
    r = K.sum(1)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = K * np.log(K * W / np.outer(r, r))
    return float(np.nansum(t) / 2), W / 2


def value(G, exclude):
    cache, tot, totw = {}, 0.0, 0.0
    for p in G:
        ball = frozenset(nx.single_source_shortest_path_length(G, p, cutoff=R))
        if ball not in cache:
            H = G.subgraph(ball)
            if H.number_of_edges():
                f, w = phi(pathcount(H, exclude))
                size = H.number_of_nodes() + H.number_of_edges()
                cache[ball] = (f / size, w / size)
            else:
                cache[ball] = (0.0, 0.0)
        tot += cache[ball][0]
        totw += cache[ball][1]
    return tot, totw


def row(label, G, exclude):
    whole, w = value(G, exclude)
    nodes = sorted(G)
    h = len(nodes) // 2
    parts = value(G.subgraph(nodes[:h]), exclude)[0] + value(G.subgraph(nodes[h:]), exclude)[0]
    frac = (whole - parts) / whole if whole > 1e-12 else 0.0
    spec = whole / w if w > 0 else 0.0
    print(f"{label:36s} {len(G):5d} {2*G.number_of_edges()/len(G):6.2f} {whole/len(G):14.4f} {spec:10.2e} {frac:8.3f}", flush=True)


if __name__ == "__main__":
    mode = sys.argv[1]
    exclude = sys.argv[2] == "excl"
    print(f"== {mode}, {'pairs not directly related only' if exclude else 'all pairs'}")
    print(f"{'graph':36s} {'n':>5s} {'deg':>6s} {'per point':>14s} {'specificity':>10s} {'integ':>8s}")
    if mode == "key":
        mod = modular()
        for label, G in [
            ("complete (60)", nx.complete_graph(60)),
            ("dense random q=0.9 (100)", nx.gnp_random_graph(100, 0.9, seed=1)),
            ("dense random q=0.5 (100)", nx.gnp_random_graph(100, 0.5, seed=1)),
            ("dense random q=0.2 (100)", nx.gnp_random_graph(100, 0.2, seed=1)),
            ("ring (400)", nx.cycle_graph(400)),
            ("3D lattice 8^3", relabel(nx.grid_graph(dim=[8] * 3))),
            ("ring lattice k=6 (WS p=0)", nx.watts_strogatz_graph(400, 6, 0, seed=1)),
            ("small world WS p=0.1", nx.watts_strogatz_graph(400, 6, 0.1, seed=1)),
            ("random regular deg 6 (400)", nx.random_regular_graph(6, 400, seed=1)),
            ("random, same n,m as modular", nx.gnm_random_graph(400, mod.number_of_edges(), seed=1)),
            ("modular 8x50", mod),
            ("hierarchical modular 8x50", hierarchical()),
            ("modules alone", modular(p_out=0.0)),
            ("modules joined only by a hub", hub_modules()),
            ("scale-free BA m=3 (400)", nx.barabasi_albert_graph(400, 3, seed=1)),
            ("scale-free clustered (400)", nx.powerlaw_cluster_graph(400, 4, 0.5, seed=1)),
            ("star of stars 20x19", star_of_stars()),
            ("star (400)", nx.star_graph(399)),
        ]:
            row(label, G, exclude)
    else:
        for k in (4, 8, 16):
            row(f"modular {k}x50", modular(k=k, p_out=0.004 * 8 / k), exclude)
        for side in (6, 8, 12):
            row(f"3D lattice {side}^3", relabel(nx.grid_graph(dim=[side] * 3)), exclude)
