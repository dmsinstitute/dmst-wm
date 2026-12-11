"""Candidate: David's path count (all chains up to 6 steps, 1/L^2), each pair weighted by how specific it is.
Chains are counted as non-backtracking walks (never immediately doubling back)."""
import sys
import networkx as nx
import numpy as np
from suite import run

R, LMAX = 3, 6


def pathcount(H):
    A = nx.to_numpy_array(H)
    n = len(A)
    D = np.diag(A.sum(1))
    I = np.eye(n)
    prev, cur = A, A @ A - D
    P = cur / 4.0
    for L in range(3, LMAX + 1):
        prev, cur = cur, cur @ A - prev @ (D - I)
        P += cur / L ** 2
    P[A > 0] = 0.0
    np.fill_diagonal(P, 0.0)
    return np.clip(P, 0.0, None)


def phi(K):
    W = K.sum()
    if W <= 0:
        return 0.0
    r = K.sum(1)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = K * np.log(K * W / np.outer(r, r))
    return float(np.nansum(t) / 2)


def make(local_fn):
    def value(G):
        cache, tot = {}, 0.0
        for p in G:
            ball = frozenset(nx.single_source_shortest_path_length(G, p, cutoff=R))
            if ball not in cache:
                H = G.subgraph(ball)
                cache[ball] = local_fn(pathcount(H)) / (H.number_of_nodes() + H.number_of_edges()) if H.number_of_edges() else 0.0
            tot += cache[ball]
        return tot
    return value


pathinfo = make(phi)
pathsum = make(lambda K: K.sum() / 2)

if __name__ == "__main__":
    run("path count x specificity", pathinfo, big=False)
    run("path count only (David's current form, walks)", pathsum, big=False)
