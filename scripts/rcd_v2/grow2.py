import itertools, random, sys
import networkx as nx
import numpy as np
from v2 import make
from suite import hub_modules

f = make(sys.argv[1] if len(sys.argv) > 1 else "exp")


def grow(steps, sample, seed=0):
    rng = random.Random(seed)
    G = nx.path_graph(2)
    for _ in range(steps):
        base = f(G)
        cands = []
        n = len(G)
        for u in list(G):
            H = G.copy(); H.add_edge(u, n); cands.append((f(H) - base, H))
        for u, v in itertools.combinations(list(G), 2):
            if not G.has_edge(u, v):
                H = G.copy(); H.add_edge(u, v); cands.append((f(H) - base, H))
        if sample:
            w = np.exp(np.array([c[0] for c in cands]) - max(c[0] for c in cands))
            G = cands[rng.choices(range(len(cands)), weights=w)[0]][1]
        else:
            G = max(cands, key=lambda c: c[0])[1]
    degs = sorted((d for _, d in G.degree()), reverse=True)
    print(f"  entities {len(G)}, relations {G.number_of_edges()}, degrees {degs}, diameter {nx.diameter(G)}, "
          f"independent loops {G.number_of_edges()-len(G)+1}, triangles {sum(nx.triangles(G).values())//3}, RCD/point {f(G)/len(G):.3f}")
    return G


if __name__ == "__main__":
    G = hub_modules()
    from v2 import kappa, phi, R
    vals = {}
    for p in G:
        H = G.subgraph(nx.single_source_shortest_path_length(G, p, cutoff=R))
        vals[p] = phi(kappa(H, "exp")) / (H.number_of_nodes() + H.number_of_edges())
    others = [v for p, v in vals.items() if p != 400]
    print(f"modules joined by a hub: hub's own RCD {vals[400]:.3f}; other points mean {np.mean(others):.3f}, max {max(others):.3f}")
    print("greedy growth, 40 steps:")
    grow(40, False)
    for s in (1, 2):
        print(f"sampled growth, 40 steps, seed {s}:")
        grow(40, True, s)
