"""Second toy simulation of the DMST growth rule (WM 5944aaf1), with an adaptive path cutoff and a sparse, local
move set. Each step, every candidate rewrite is scored by the summed change in RCD of the points involved, and one
is drawn with probability e^(beta * dRCD)/Z; beta = 1 is the WM rule (no temperature). --random draws uniformly.

RC(v)  = sum over simple paths v->u to nodes not directly linked to v of 1/L!   (WM fa937c8b)
RCD(v) = RC(v) / (points + relations within X steps of v)                         (WM e9d92bd6)

Adaptive cutoff: X is the smallest length with sum_{L>X} D(D-1)^(L-1)/L! < EPS, where D is the degree cap; this
bounds the number of simple paths of each length, so the neglected tail is provably below EPS per node.

Local moves (each draws one new distinction):
  leaf      v -> v - new        a new entity related to v
  subdivide a-b -> a - new - b  a new entity drawn within an existing relation
  close     u, w at distance 2  a new relation between entities with a common neighbor
A degree cap (default 5) keeps the computation tractable; it is a computational limit, not part of the theory.
"""
import argparse
import ctypes
import json
import math
import os
import random
import subprocess
import time
from collections import deque

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SO = os.path.join(HERE, "rc_kernel.so")
if not os.path.exists(SO) or os.path.getmtime(SO) < os.path.getmtime(os.path.join(HERE, "rc_kernel.c")):
    subprocess.check_call(["gcc", "-O3", "-march=native", "-shared", "-fPIC", "-o", SO, os.path.join(HERE, "rc_kernel.c")])
lib = ctypes.CDLL(SO)
ip = np.ctypeslib.ndpointer(np.int32, flags="C")
dp = np.ctypeslib.ndpointer(np.float64, flags="C")
lib.rcd_many.argtypes = [ctypes.c_int, ip, ip, ctypes.c_int, ctypes.c_int, ip, dp, dp]

EPS = 1e-3
MEASURE = "rcd"   # "rcd" = RC / neighborhood size (WM e9d92bd6); "rc" = undivided RC
SCOPE = "involved"  # "involved" = points of the rewrite (WM 5944aaf1); "affected" = summed over all nodes


def cutoff(D):
    X = 2
    while sum(D * (D - 1) ** (L - 1) / math.factorial(L) for L in range(X + 1, X + 60)) >= EPS:
        X += 1
    return X


def rcd(adj, nodes, X):
    """RCD for the given nodes of graph adj (dict node -> set)."""
    keys = sorted(adj)
    pos = {k: i for i, k in enumerate(keys)}
    ptr = np.zeros(len(keys) + 1, np.int32)
    idx = []
    for i, k in enumerate(keys):
        idx.extend(pos[y] for y in adj[k])
        ptr[i + 1] = len(idx)
    idx = np.array(idx or [0], np.int32)
    q = np.array([pos[v] for v in nodes], np.int32)
    out = np.zeros(len(nodes)); rcv = np.zeros(len(nodes))
    lib.rcd_many(len(keys), ptr, idx, X, len(nodes), q, out, rcv)
    return rcv if MEASURE == "rc" else out


def candidates(adj, maxdeg):
    for v in adj:
        if len(adj[v]) < maxdeg:
            yield ("leaf", v, None)
    for a in adj:
        for b in adj[a]:
            if a < b:
                yield ("subdivide", a, b)
    for u in adj:
        if len(adj[u]) >= maxdeg:
            continue
        two = set()
        for x in adj[u]:
            two |= adj[x]
        for w in two:
            if w > u and w not in adj[u] and len(adj[w]) < maxdeg:
                yield ("close", u, w)


def apply(adj, move, new):
    g = {k: set(s) for k, s in adj.items()}
    kind, a, b = move
    if kind == "leaf":
        g[new] = {a}; g[a].add(new)
        return g, [a], [a, new]
    if kind == "subdivide":
        g[a].discard(b); g[b].discard(a)
        g[new] = {a, b}; g[a].add(new); g[b].add(new)
        return g, [a, b], [a, b, new]
    g[a].add(b); g[b].add(a)
    return g, [a, b], [a, b]


def stats(adj, X):
    n = len(adj)
    degs = [len(s) for s in adj.values()]
    e = sum(degs) // 2
    tri = sum(1 for v in adj for a in adj[v] for b in adj[v] if a < b and b in adj[a])
    pairs = sum(d * (d - 1) / 2 for d in degs)
    clustering = tri / pairs if pairs else 0.0
    # ball growth dimension: slope of log|B(r)| vs log r over r = 2..5, averaged over nodes
    slopes = []
    for v in adj:
        dist = {v: 0}; q = deque([v])
        while q:
            x = q.popleft()
            for y in adj[x]:
                if y not in dist:
                    dist[y] = dist[x] + 1; q.append(y)
        rs = [r for r in range(2, 6)]
        cs = [sum(1 for d in dist.values() if d <= r) for r in rs]
        if cs[-1] > cs[0]:
            slopes.append(np.polyfit(np.log(rs), np.log(cs), 1)[0])
    diam = 0
    mean_rcd = float(np.mean(rcd(adj, list(adj), X)))
    return dict(n=n, e=e, mean_deg=2 * e / n, max_deg=max(degs), clustering=round(clustering, 3),
                ball_dim=round(float(np.mean(slopes)), 2) if slopes else None, mean_rcd=round(mean_rcd, 4),
                leaves=sum(1 for d in degs if d == 1))


def run(seed, steps, max_nodes, maxdeg, beta, uniform, verbose=False):
    rng = random.Random(seed)
    adj = {0: {1}, 1: {0, 2}, 2: {1}}
    new = 3
    X = cutoff(maxdeg)
    counts = {"leaf": 0, "subdivide": 0, "close": 0}
    dvals = []
    t0 = time.time()
    for step in range(steps):
        moves = [m for m in candidates(adj, maxdeg) if not (m[0] != "close" and len(adj) >= max_nodes)]
        if not moves:
            break
        old_cache = {}
        scores = []
        old_total = float(rcd(adj, list(adj), X).sum()) if SCOPE == "affected" else 0.0
        for m in moves:
            g, before, after = apply(adj, m, new)
            if SCOPE == "affected":
                scores.append(float(rcd(g, list(g), X).sum()) - old_total)
                continue
            need = [v for v in before if v not in old_cache]
            if need:
                for v, r in zip(need, rcd(adj, need, X)):
                    old_cache[v] = r
            scores.append(float(rcd(g, after, X).sum() - sum(old_cache[v] for v in before)))
        if uniform:
            k = rng.randrange(len(moves))
        else:
            mx = max(scores)
            k = rng.choices(range(len(moves)), [math.exp(beta * (s - mx)) for s in scores])[0]
        m = moves[k]
        dvals.append(scores[k])
        counts[m[0]] += 1
        adj, _, _ = apply(adj, m, new)
        if m[0] != "close":
            new += 1
        if verbose and step % 25 == 0:
            print(step, m[0], f"{scores[k]:+.3f}", stats(adj, X), f"{time.time()-t0:.1f}s", flush=True)
    s = stats(adj, X)
    s.update(measure=MEASURE, scope=SCOPE, seed=seed, beta=beta, uniform=uniform, X=X, moves=counts, steps=step + 1,
             mean_dRCD_chosen=round(float(np.mean(dvals)), 4), secs=round(time.time() - t0, 1))
    return s, adj


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--steps", type=int, default=200)
    p.add_argument("--max-nodes", type=int, default=80)
    p.add_argument("--maxdeg", type=int, default=5)
    p.add_argument("--beta", type=float, default=1.0)
    p.add_argument("--random", action="store_true")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--verbose", action="store_true")
    p.add_argument("--out")
    p.add_argument("--measure", choices=["rcd", "rc"], default="rcd")
    p.add_argument("--scope", choices=["involved", "affected"], default="involved")
    a = p.parse_args()
    global MEASURE, SCOPE
    MEASURE, SCOPE = a.measure, a.scope
    s, adj = run(a.seed, a.steps, a.max_nodes, a.maxdeg, a.beta, a.random, a.verbose)
    print(json.dumps(s))
    if a.out:
        json.dump(dict(stats=s, edges=sorted([u, v] for u in adj for v in adj[u] if u < v)), open(a.out, "w"))


if __name__ == "__main__":
    main()
