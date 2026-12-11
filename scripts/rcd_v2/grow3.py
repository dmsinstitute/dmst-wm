import itertools, sys
import networkx as nx
from v2 import make

f = make("exp")
G = nx.path_graph(2)
steps = int(sys.argv[1])
for s in range(steps):
    base = f(G)
    best, bestH = None, None
    n = len(G)
    for u in list(G):
        H = G.copy(); H.add_edge(u, n)
        d = f(H) - base
        if best is None or d > best:
            best, bestH = d, H
    for u, v in itertools.combinations(list(G), 2):
        if not G.has_edge(u, v):
            H = G.copy(); H.add_edge(u, v)
            d = f(H) - base
            if d > best:
                best, bestH = d, H
    G = bestH
    if (s + 1) % 10 == 0:
        hubs = {v: d for v, d in G.degree() if d > 1}
        links = [(u, v) for u, v in G.edges() if u in hubs and v in hubs]
        print(f"step {s+1}: entities {len(G)}, relations {G.number_of_edges()}, hubs(degree) {sorted(hubs.values(), reverse=True)}, "
              f"hub-hub links {len(links)}, loops {G.number_of_edges()-len(G)+1}, RCD/point {f(G)/len(G):.3f}", flush=True)
