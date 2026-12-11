import sys
import networkx as nx
import numpy as np
from suite import run

C = 0.85


def field(G):
    nodes = list(G)
    idx = {v: i for i, v in enumerate(nodes)}
    A = nx.to_numpy_array(G, nodelist=nodes)
    d = A.sum(1)
    J = np.diag(np.where(d > 0, d, 1.0)) - C * A
    return nodes, idx, A, d, J


def mi_far(G):
    """Sum over points of the mutual information between a point and everything it is not directly related to."""
    if G.number_of_edges() == 0:
        return 0.0
    nodes, idx, A, d, J = field(G)
    S = np.linalg.inv(J)
    tot = 0.0
    for v in nodes:
        i = idx[v]
        c = [i] + [idx[u] for u in G[v]]
        if len(c) == len(nodes):
            continue
        cond = np.linalg.inv(J[np.ix_(c, c)])[0, 0]
        tot += 0.5 * np.log(S[i, i] / cond)
    return tot


def loopsum(G):
    if G.number_of_edges() == 0:
        return 0.0
    nodes, idx, A, d, J = field(G)
    sign, ld = np.linalg.slogdet(J)
    return -0.5 * (ld - np.log(np.where(d > 0, d, 1.0)).sum())


def pair_mi(G):
    """Sum over pairs not directly related of the pairwise mutual information of the field."""
    if G.number_of_edges() == 0:
        return 0.0
    nodes, idx, A, d, J = field(G)
    S = np.linalg.inv(J)
    s = np.sqrt(np.diag(S))
    rho2 = (S / np.outer(s, s)) ** 2
    mask = (A == 0)
    np.fill_diagonal(mask, False)
    return float((-0.5 * np.log(1 - rho2[mask])).sum() / 2)


if __name__ == "__main__":
    which = sys.argv[1]
    big = len(sys.argv) < 3
    run(which, {"mi_far": mi_far, "loopsum": loopsum, "pair_mi": pair_mi}[which], big)
