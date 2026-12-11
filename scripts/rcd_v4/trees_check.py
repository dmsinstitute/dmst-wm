"""Spanning-tree ("independent chains") term: log tau(G) per point on test graphs.
log tau = log det' of the graph Laplacian = log of a free-fermion partition function (Kirchhoff)."""
import sys, os, numpy as np, networkx as nx
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'rcd_v2'))
from suite import suite

def logtau(G):
    G = G.subgraph(max(nx.connected_components(G), key=len)) if G.number_of_edges() else G
    n = G.number_of_nodes()
    if n < 2: return 0.0, n
    L = nx.laplacian_matrix(G).toarray().astype(float)
    s, ld = np.linalg.slogdet(L[1:, 1:])
    return ld, n

rows = list(suite(big=True))
rng = np.random.default_rng(0)
for d in (4, 6, 8):
    rows.append((f"random {d}-regular 512", nx.random_regular_graph(d, 512, seed=1)))
rows.append(("lattice 8^3 periodic (6-reg)", nx.grid_graph([8, 8, 8], periodic=True)))
rows.append(("lattice 8x8x8 (open)", nx.grid_graph([8, 8, 8])))
rows.append(("lattice 4^4 periodic (8-reg)", nx.grid_graph([4, 4, 4, 4], periodic=True)))
print(f"{'graph':32s} {'pts':>5s} {'deg':>6s} {'logtau/pt':>10s} {'per relation':>12s}")
for name, G in rows:
    if G.number_of_edges() == 0:
        print(f"{name:32s} {G.number_of_nodes():5d}   (no relations)"); continue
    lt, n = logtau(G)
    E = G.number_of_edges()
    print(f"{name:32s} {n:5d} {2*E/G.number_of_nodes():6.2f} {lt/n:10.3f} {lt/E:12.3f}")
