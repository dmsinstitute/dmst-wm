"""Dimension and structure of final graphs vs reference graphs of similar size and degree.

Ball-growth (Hausdorff-like) dimension: slope of log mean |B(r)| vs log r over a middle range of r.
Spectral dimension: d_s = -2 dlog P(t)/dlog t for the lazy random walk return probability P(t), middle range of t.
"""
import collections
import glob
import itertools
import json
import random
import sys

import numpy as np


def load(path):
    adj = collections.defaultdict(set)
    for u, v in json.load(open(path))["edges"]:
        adj[u].add(v); adj[v].add(u)
    return dict(adj)


def bfs_counts(adj, v, rmax):
    dist = {v: 0}; q = collections.deque([v])
    while q:
        x = q.popleft()
        for y in adj[x]:
            if y not in dist:
                dist[y] = dist[x] + 1; q.append(y)
    c = np.zeros(rmax + 1)
    for d in dist.values():
        if d <= rmax:
            c[d:] += 1
    return c, max(dist.values())


def ball_dim(adj, r0=2, r1=5):
    cs, diams = [], []
    for v in adj:
        c, d = bfs_counts(adj, v, r1); cs.append(c); diams.append(d)
    m = np.mean(cs, 0)
    rs = np.arange(r0, r1 + 1)
    return float(np.polyfit(np.log(rs), np.log(m[r0:r1 + 1]), 1)[0]), float(np.mean(diams))


def spectral_dim(adj, t0=4, t1=16):
    keys = sorted(adj); pos = {k: i for i, k in enumerate(keys)}; n = len(keys)
    W = np.zeros((n, n))
    for k in keys:
        i = pos[k]; W[i, i] = 0.5
        for y in adj[k]:
            W[i, pos[y]] += 0.5 / len(adj[k])
    P = np.eye(n); ret = []
    for t in range(1, t1 + 1):
        P = P @ W; ret.append(np.trace(P) / n)
    ts = np.arange(t0, t1 + 1); r = np.array(ret[t0 - 1:t1])
    return float(-2 * np.polyfit(np.log(ts), np.log(r), 1)[0])


def tri_c4(adj):
    tri = sum(1 for v in adj for a in adj[v] for b in adj[v] if a < b and b in adj[a]) // 3
    c4 = 0
    for a, b in itertools.combinations(adj, 2):
        k = len(adj[a] & adj[b]); c4 += k * (k - 1) // 2
    return tri, c4 // 2


def grid(w, h):
    adj = collections.defaultdict(set)
    for x in range(w):
        for y in range(h):
            for dx, dy in ((1, 0), (0, 1)):
                if x + dx < w and y + dy < h:
                    a, b = (x, y), (x + dx, y + dy); adj[a].add(b); adj[b].add(a)
    return dict(adj)


def random_tree(n, maxdeg, seed):
    rng = random.Random(seed); adj = {0: set()}
    for i in range(1, n):
        p = rng.choice([v for v in adj if len(adj[v]) < maxdeg]); adj[i] = {p}; adj[p].add(i)
    return adj


def report(name, adj):
    n = len(adj); e = sum(len(s) for s in adj.values()) // 2
    bd, diam = ball_dim(adj); sd = spectral_dim(adj); t, c = tri_c4(adj)
    print(f"{name:22s} n={n:4d} e={e:4d} meandeg={2*e/n:.2f} triangles={t:4d} 4cycles={c:4d} "
          f"ballDim={bd:.2f} spectralDim={sd:.2f} meanEcc={diam:.1f}")


if __name__ == "__main__":
    folder = sys.argv[1] if len(sys.argv) > 1 else "runs3"
    for f in sorted(glob.glob(f"{folder}/*.json")):
        report(f.split("/")[-1][:-5], load(f))
    report("ref square grid 13x12", grid(13, 12))
    report("ref random tree", random_tree(160, 4, 0))
