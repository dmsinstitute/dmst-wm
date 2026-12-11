"""Test graphs and a scoreboard runner for RCD candidates. Relations are symmetric."""
import random
import networkx as nx


def relabel(G):
    return nx.convert_node_labels_to_integers(G, ordering="sorted")


def modular(k=8, size=50, p_in=0.14, p_out=0.004, seed=1):
    probs = [[p_in if i == j else p_out for j in range(k)] for i in range(k)]
    return nx.Graph(nx.stochastic_block_model([size] * k, probs, seed=seed))


def hub_modules(k=8, size=50, p_in=0.14, links=5, seed=1):
    """k modules with no links between them, plus one hub related to `links` entities in each module."""
    G = modular(k, size, p_in, 0.0, seed)
    rng = random.Random(seed)
    hub = k * size
    for j in range(k):
        for v in rng.sample(range(j * size, (j + 1) * size), links):
            G.add_edge(hub, v)
    return G


def hierarchical(seed=1):
    k, size = 8, 50
    def p(i, j):
        if i == j:
            return 0.14
        return 0.008 if i // 4 == j // 4 else 0.001
    return nx.Graph(nx.stochastic_block_model([size] * k, [[p(i, j) for j in range(k)] for i in range(k)], seed=seed))


def star_of_stars(hubs=20, leaves=19):
    G = nx.Graph()
    c = 0
    nid = 1
    for _ in range(hubs):
        h = nid
        nid += 1
        G.add_edge(c, h)
        for _ in range(leaves):
            G.add_edge(h, nid)
            nid += 1
    return G


def suite(big=True):
    mod = modular()
    out = [
        ("no relations (200)", nx.empty_graph(200)),
        ("complete (60)", nx.complete_graph(60)),
        ("dense random q=0.5 (100)", nx.gnp_random_graph(100, 0.5, seed=1)),
        ("ring (400)", nx.cycle_graph(400)),
        ("3D lattice 8^3", relabel(nx.grid_graph(dim=[8] * 3))),
    ]
    if big:
        out.append(("3D lattice 12^3", relabel(nx.grid_graph(dim=[12] * 3))))
    out += [
        ("binary tree (511)", nx.balanced_tree(2, 8)),
        ("small world WS k=6 p=0.1 (400)", nx.watts_strogatz_graph(400, 6, 0.1, seed=1)),
        ("random regular deg 6 (400)", nx.random_regular_graph(6, 400, seed=1)),
        ("random, same n,m as modular", nx.gnm_random_graph(400, mod.number_of_edges(), seed=1)),
        ("modular 8x50", mod),
        ("hierarchical modular 8x50", hierarchical()),
        ("modules alone (no links between)", modular(p_out=0.0)),
        ("modules joined only by a hub", hub_modules()),
        ("scale-free BA m=3 (400)", nx.barabasi_albert_graph(400, 3, seed=1)),
        ("scale-free clustered (400)", nx.powerlaw_cluster_graph(400, 4, 0.5, seed=1)),
        ("star of stars 20x19 (401)", star_of_stars()),
        ("star (100)", nx.star_graph(99)),
        ("star (400)", nx.star_graph(399)),
    ]
    return out


def run(name, value, big=True):
    """value(G) -> extensive RCD of the system G."""
    print(f"== {name}")
    print(f"{'graph':36s} {'n':>5s} {'deg':>6s} {'per point':>10s} {'integ frac':>10s}")
    for label, G in suite(big):
        whole = value(G)
        nodes = sorted(G)
        half = nodes[: len(nodes) // 2]
        parts = value(G.subgraph(half)) + value(G.subgraph(nodes[len(nodes) // 2:]))
        frac = (whole - parts) / whole if abs(whole) > 1e-12 else 0.0
        print(f"{label:36s} {len(G):5d} {2*G.number_of_edges()/len(G):6.2f} {whole/len(G):10.4f} {frac:10.3f}")
