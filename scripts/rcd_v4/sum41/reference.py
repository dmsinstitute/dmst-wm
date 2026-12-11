# Reference values of the same estimators on graphs of known kind and similar size.
import numpy as np, itertools, networkx as nx
from analyze import walk_matrix, spectral_dim, balls, adj_list
rng = np.random.default_rng(0)
def torus(dims):
    idx = {p: i for i, p in enumerate(itertools.product(*[range(d) for d in dims]))}; E = set()
    for p, i in idx.items():
        for k in range(len(dims)):
            q = list(p); q[k] = (q[k] + 1) % dims[k]; j = idx[tuple(q)]
            if i != j: E.add((min(i, j), max(i, j)))
    return len(idx), list(E)
def report(name, n, E, smax=320):
    A, T = walk_matrix(n, E); starts = rng.choice(n, 100, replace=False)
    ds = spectral_dim(T, starts, smax); vol, rbar = balls(adj_list(n, E), starts[:20], 14)
    print(f"{name:34s} n={n:6d} ds:", {k: round(float(v), 2) for k, v in ds.items()}, "ball exp 4->8: %.2f" % (np.log(vol[8] / vol[4]) / np.log(2)))
report("flat 4D box 8x8x8x40 (periodic)", *torus((8, 8, 8, 40)))
report("flat 4D box 6x6x6x40 (periodic)", *torus((6, 6, 6, 40)))
report("flat 3D box 10x10x10", *torus((10, 10, 10)))
report("flat 3D x long: 4x4x4x600", *torus((4, 4, 4, 600)))
G = nx.random_regular_graph(5, 20000, seed=1); report("random 5-regular (crumpled-like)", 20000, list(G.edges()))
T = nx.random_labeled_tree(20000, seed=1); report("random tree (branched)", 20000, list(T.edges()))
