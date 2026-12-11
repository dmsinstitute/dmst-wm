"""Toy simulation of the DMST growth rule (WM 5944aaf1): each step, pick the next rewrite with
probability e^(dRCD)/Z, where dRCD is the summed change in RCD of the points involved.

RC(v)  = sum over nodes u != v not directly linked to v, of sum over simple paths v->u of 1/L!  (WM fa937c8b)
RCD(v) = RC(v) / (points + relations in v's neighborhood)                                     (WM e9d92bd6)
Neighborhood = nodes within LMAX steps of v. Paths are truncated at LMAX; the 1/L! tail beyond it is bounded
by sum_{L>LMAX} d^L/L!, which is printed so the truncation error is visible.

Moves (relations undirected in this first version):
  add     u-v                  a new relation between two unlinked nodes
  diverge v -> v, v'           v' copies v's relations, plus a relation v-v' (WM 378e8c8b fix)
  merge   u, v -> u            two nodes sharing a neighbor become one with the union of relations (WM 064a45d4)
"""
import argparse
import math
import random
import time
from collections import deque

LMAX = 7
INV_FACT = [1.0 / math.factorial(L) for L in range(LMAX + 1)]


def rc(adj, v):
    """Weighted count of simple paths from v to nodes not directly linked to v, by DFS up to LMAX."""
    total = 0.0
    nbrs = adj[v]
    stack = [(v, 0, frozenset([v]))]
    # iterative DFS keeping the visited set per path
    def dfs(x, L, seen):
        nonlocal total
        for y in adj[x]:
            if y in seen:
                continue
            if L + 1 >= 2 and y not in nbrs:
                total += INV_FACT[L + 1]
            if L + 1 < LMAX:
                seen.add(y)
                dfs(y, L + 1, seen)
                seen.remove(y)
    dfs(v, 0, {v})
    return total


def neighborhood_size(adj, v):
    dist = {v: 0}
    q = deque([v])
    while q:
        x = q.popleft()
        if dist[x] == LMAX:
            continue
        for y in adj[x]:
            if y not in dist:
                dist[y] = dist[x] + 1
                q.append(y)
    edges = sum(1 for x in dist for y in adj[x] if y in dist) // 2
    return len(dist) + edges


def rcd(adj, v):
    return rc(adj, v) / neighborhood_size(adj, v)


def copy(adj):
    return {k: set(s) for k, s in adj.items()}


MOVESET = "full"


def candidates(adj, next_id):
    nodes = list(adj)
    if MOVESET == "grow":
        for i, u in enumerate(nodes):
            for v in nodes[i + 1:]:
                if v not in adj[u]:
                    yield ("add", u, v)
        for v in nodes:
            yield ("leaf", v, next_id)
        return
    for i, u in enumerate(nodes):
        for v in nodes[i + 1:]:
            if v not in adj[u]:
                yield ("add", u, v)
    for v in nodes:
        yield ("diverge", v, next_id)
    for i, u in enumerate(nodes):
        for v in nodes[i + 1:]:
            if adj[u] & adj[v]:
                yield ("merge", u, v)


def apply(adj, move):
    g = copy(adj)
    kind, a, b = move
    if kind == "add":
        g[a].add(b); g[b].add(a)
        involved_before, involved_after = [a, b], [a, b]
    elif kind == "leaf":
        g[b] = {a}; g[a].add(b)
        involved_before, involved_after = [a], [a, b]
    elif kind == "diverge":
        g[b] = set(g[a]) | {a}
        for y in g[a]:
            g[y].add(b)
        g[a].add(b)
        involved_before, involved_after = [a], [a, b]
    else:  # merge b into a
        for y in g[b]:
            if y != a:
                g[y].discard(b); g[y].add(a); g[a].add(y)
        g[a].discard(b)
        del g[b]
        involved_before, involved_after = [a, b], [a]
    return g, involved_before, involved_after


def ball_dimension(adj):
    """Estimate dimension from ball growth |B(r)| ~ r^d, averaged over nodes, fit on r = 1..3."""
    import statistics
    ds = []
    for v in adj:
        dist = {v: 0}
        q = deque([v])
        while q:
            x = q.popleft()
            for y in adj[x]:
                if y not in dist:
                    dist[y] = dist[x] + 1
                    q.append(y)
        counts = [sum(1 for d in dist.values() if d <= r) for r in (1, 2, 3)]
        if counts[2] > counts[0]:
            ds.append(math.log(counts[2] / counts[0]) / math.log(3))
    return statistics.mean(ds) if ds else float("nan")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--steps", type=int, default=60)
    p.add_argument("--max-nodes", type=int, default=30)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--random", action="store_true", help="uniform choice among moves (null model)")
    p.add_argument("--moves", choices=["full", "grow"], default="full")
    p.add_argument("--beta", type=float, default=1.0, help="1 = the WM rule (no temperature)")
    a = p.parse_args()
    global MOVESET
    MOVESET = a.moves
    rng = random.Random(a.seed)
    adj = {0: {1}, 1: {0, 2}, 2: {1}}  # start: a 3-node chain
    next_id = 3
    t0 = time.time()
    for step in range(a.steps):
        cache = {}
        def score(g, v, key):
            if key not in cache:
                cache[key] = rcd(g, v)
            return cache[key]
        moves, weights = [], []
        for mv in candidates(adj, next_id):
            if mv[0] in ("diverge", "leaf") and len(adj) >= a.max_nodes:
                continue
            g, before, after = apply(adj, mv)
            d = sum(rcd(g, v) for v in after) - sum(score(adj, v, ("old", v)) for v in before)
            moves.append(mv); weights.append(d)
        if a.random:
            mv = rng.choice(moves); d = weights[moves.index(mv)]
        else:
            m = max(weights)
            w = [math.exp(a.beta * (x - m)) for x in weights]
            mv = rng.choices(moves, w)[0]; d = weights[moves.index(mv)]
        adj, _, _ = apply(adj, mv)
        if mv[0] in ("diverge", "leaf"):
            next_id += 1
        n = len(adj); e = sum(len(s) for s in adj.values()) // 2
        if step % 5 == 0 or step == a.steps - 1:
            mean_rcd = sum(rcd(adj, v) for v in adj) / n
            maxdeg = max(len(s) for s in adj.values())
            print(f"step {step:3d} {mv[0]:8s} dRCD={d:+.3f} n={n:3d} e={e:4d} meanRCD={mean_rcd:.3f} "
                  f"maxdeg={maxdeg:2d} ballDim={ball_dimension(adj):.2f} cands={len(moves)} t={time.time()-t0:.1f}s",
                  flush=True)
    maxdeg = max(len(s) for s in adj.values())
    tail = sum(maxdeg ** L / math.factorial(L) for L in range(LMAX + 1, 40))
    print(f"truncation tail bound per node (maxdeg={maxdeg}): {tail:.3g}")
    print("degrees:", sorted((len(s) for s in adj.values()), reverse=True))


if __name__ == "__main__":
    main()
