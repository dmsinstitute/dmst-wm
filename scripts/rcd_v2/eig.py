import sys
import networkx as nx
import numpy as np
from scipy.sparse.csgraph import shortest_path
from suite import suite

LMAX = 6


def kmat(G):
    n = len(G)
    if G.number_of_edges() == 0:
        return np.zeros((n, n))
    D = shortest_path(nx.to_scipy_sparse_array(G, format="csr"), method="D", unweighted=True)
    K = np.zeros((n, n))
    mask = np.isfinite(D) & (D >= 2) & (D <= LMAX)
    K[mask] = 1.0 / D[mask] ** 2
    return K


def pos_eig(G):
    K = kmat(G)
    if not K.any():
        return 0.0
    w = np.linalg.eigvalsh(K)
    return float(w[w > 0].sum())


def pair_sum(G):
    return float(kmat(G).sum() / 2)


for name, f in (("sum of positive eigenvalues of K", pos_eig), ("sum over pairs (v1, global)", pair_sum)):
    print("==", name)
    print(f"{'graph':36s} {'n':>5s} {'deg':>6s} {'RC/(E+R)':>10s} {'RC/n':>9s} {'integ frac':>10s}")
    for label, G in suite(big=len(sys.argv) > 1):
        whole = f(G)
        nodes = sorted(G)
        h = len(nodes) // 2
        parts = f(G.subgraph(nodes[:h])) + f(G.subgraph(nodes[h:]))
        frac = (whole - parts) / whole if whole > 1e-12 else 0.0
        print(f"{label:36s} {len(G):5d} {2*G.number_of_edges()/len(G):6.2f} {whole/(len(G)+G.number_of_edges()):10.4f} {whole/len(G):9.4f} {frac:10.3f}")
