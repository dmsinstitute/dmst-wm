"""RCD v2 candidates: indirect relatedness weighted by how specific it is.
weight: 'sq' -> 1/d^2 (David's), 'exp' -> 2^-d (each step halves)."""
import sys
import networkx as nx
import numpy as np
from scipy.sparse.csgraph import shortest_path
from suite import run, relabel, modular, star_of_stars

R = 3


def kappa(H, weight):
    D = shortest_path(nx.to_scipy_sparse_array(H, format="csr"), method="D", unweighted=True)
    K = np.zeros(D.shape)
    mask = np.isfinite(D) & (D >= 2)
    K[mask] = 1.0 / D[mask] ** 2 if weight == "sq" else 0.5 ** D[mask]
    return K


def phi(K):
    W = K.sum()
    if W <= 0:
        return 0.0
    r = K.sum(1)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = K * np.log(K * W / np.outer(r, r))
    return float(np.nansum(t) / 2)


def make(weight, local_fn=phi):
    def value(G):
        cache, tot = {}, 0.0
        for p in G:
            ball = frozenset(nx.single_source_shortest_path_length(G, p, cutoff=R))
            if ball not in cache:
                H = G.subgraph(ball)
                cache[ball] = local_fn(kappa(H, weight)) / (H.number_of_nodes() + H.number_of_edges()) if H.number_of_edges() else 0.0
            tot += cache[ball]
        return tot
    return value


def spider(k):
    G = nx.Graph()
    for i in range(k):
        G.add_edge(0, 2 * i + 1)
        G.add_edge(2 * i + 1, 2 * i + 2)
    return G


if __name__ == "__main__":
    w = sys.argv[1]
    f = make(w)
    if sys.argv[2] == "suite":
        run(f"v2 weight={w}", f, big=False)
    else:
        print(f"scaling, weight={w}: per-point value")
        for n in (50, 100, 200, 400):
            print(f"  star {n}: {f(nx.star_graph(n-1))/n:.4f}   spider {2*(n//2)+1}: {f(spider(n//2))/(2*(n//2)+1):.4f}"
                  f"   star of stars {n}: {f(star_of_stars(int(n**0.5), int(n**0.5)-1))/(1+int(n**0.5)**2):.4f}")
        for k in (4, 8, 16):
            G = modular(k=k, p_out=0.004 * 8 / k)
            nodes = sorted(G)
            h = len(nodes) // 2
            whole = f(G)
            print(f"  modular {k}x50: per point {whole/len(G):.4f}  integ frac {(whole - f(G.subgraph(nodes[:h])) - f(G.subgraph(nodes[h:])))/whole:.3f}")
        for side in (8, 12, 16):
            G = relabel(nx.grid_graph(dim=[side] * 3))
            nodes = sorted(G)
            h = len(nodes) // 2
            whole = f(G)
            print(f"  3D lattice {side}^3: per point {whole/len(G):.4f}  integ frac {(whole - f(G.subgraph(nodes[:h])) - f(G.subgraph(nodes[h:])))/whole:.3f}")
