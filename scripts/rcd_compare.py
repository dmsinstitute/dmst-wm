"""Head-to-head on small graphs: David's current path-count RC vs the v1 shortest-distance RC.
Both use radius-3 neighborhoods and divide by entities + relations in the neighborhood."""
import networkx as nx
from rcd_v1 import R, rc_size


def rc_paths(G, nodes):
    H = G.subgraph(nodes)
    adj = {u: set(H[u]) for u in H}
    total = 0.0

    def dfs(start, u, seen, L):
        nonlocal total
        for v in adj[u]:
            if v in seen:
                continue
            if L + 1 >= 2 and v not in adj[start]:
                total += 1.0 / (L + 1) ** 2
            if L + 1 < 2 * R:
                seen.add(v)
                dfs(start, v, seen, L + 1)
                seen.remove(v)

    for a in H:
        dfs(a, a, {a}, 0)
    return total / 2, H.number_of_nodes() + H.number_of_edges()


def system(G, rc):
    cache, tot = {}, 0.0
    for p in G:
        ball = frozenset(nx.single_source_shortest_path_length(G, p, cutoff=R))
        if ball not in cache:
            x, size = rc(G, ball)
            cache[ball] = x / size
        tot += cache[ball]
    return tot


def row(name, G):
    half = sorted(G)[: len(G) // 2]
    out = []
    for rc in (rc_paths, rc_size):
        whole = system(G, rc)
        parts = system(G.subgraph(half), rc) + system(G.subgraph(set(G) - set(half)), rc)
        out += [whole / len(G), (whole - parts) / whole if whole else 0.0]
    print(f"{name:34s} {len(G):4d} {2*G.number_of_edges()/len(G):6.2f} | {out[0]:12.3f} {out[1]:6.3f} | {out[2]:8.3f} {out[3]:6.3f}")


print(f"{'graph':34s} {'n':>4s} {'deg':>6s} | {'paths RCD/pt':>12s} {'integ':>6s} | {'v1 RCD/pt':>8s} {'integ':>6s}")
row("complete (16)", nx.complete_graph(16))
row("dense random q=0.5 (16)", nx.gnp_random_graph(16, 0.5, seed=1))
row("ring (64)", nx.cycle_graph(64))
row("2D lattice 8x8", nx.convert_node_labels_to_integers(nx.grid_2d_graph(8, 8), ordering="sorted"))
row("2D lattice 16x16", nx.convert_node_labels_to_integers(nx.grid_2d_graph(16, 16), ordering="sorted"))
row("star (64)", nx.star_graph(63))
mod = nx.Graph(nx.stochastic_block_model([16] * 4, [[0.3 if i == j else 0.02 for j in range(4)] for i in range(4)], seed=1))
row("modular 4x16 (64)", mod)
row("random, same n and relations", nx.gnm_random_graph(64, mod.number_of_edges(), seed=1))
