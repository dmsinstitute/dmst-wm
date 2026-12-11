# Analysis for sum41 runs (spec 41/42).
# For the 4D history (dual graph of 5-cliques along the ancestral line) and for the 3D presents
# (dual graph of 4-cliques): spectral dimension from random-walk return probability, and
# ball growth (Hausdorff-type dimension).
import sys, numpy as np, scipy.sparse as sp
from collections import deque

def walk_matrix(n, edges):
    i = np.array([e[0] for e in edges] + [e[1] for e in edges]); j = np.array([e[1] for e in edges] + [e[0] for e in edges])
    A = sp.csr_matrix((np.ones(len(i)), (i, j)), shape=(n, n))
    deg = np.asarray(A.sum(1)).ravel(); deg[deg == 0] = 1
    return A, sp.diags(1.0 / deg) @ A          # row-stochastic

def spectral_dim(T, starts, smax):
    n = T.shape[0]; X = np.zeros((n, len(starts))); X[starts, np.arange(len(starts))] = 1.0
    Tt = T.T.tocsr(); P = []
    for s in range(1, smax + 1):
        X = Tt @ X
        P.append(X[starts, np.arange(len(starts))].mean())
    P = np.array(P); out = {}
    for lo, hi in ((10, 20), (20, 40), (40, 80), (80, 160), (160, 320)):
        if hi <= smax:
            a = P[lo - 2] + P[lo - 1]; b = P[hi - 2] + P[hi - 1]      # average odd+even steps
            if a > 0 and b > 0: out[(lo, hi)] = -2 * np.log(b / a) / np.log(hi / lo)
    return out

def adj_list(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges: adj[a].append(b); adj[b].append(a)
    return adj

def balls(adj, starts, rmax):
    n = len(adj); vol = np.zeros(rmax + 1); dist_sum = 0; cnt = 0
    for s in starts:
        d = {s: 0}; q = deque([s]); shell = np.zeros(rmax + 1)
        while q:
            x = q.popleft(); dx = d[x]
            if dx <= rmax: shell[dx] += 1
            for y in adj[x]:
                if y not in d: d[y] = dx + 1; q.append(y)
        vol += np.cumsum(shell); dist_sum += sum(d.values()) / len(d); cnt += 1
    return vol / cnt, dist_sum / cnt

def history(path, N):
    f = open(path); L = int(f.readline()); edges = []; nb = np.zeros(L, int); n0 = np.zeros(L); n3 = np.zeros(L); life = []
    for i in range(L):
        p = f.readline().split(); nb[i] = int(p[0]); n0[i] = int(p[1]); n3[i] = int(p[2])
        for c in p[3:]:
            c = int(c)
            if c >= 0: edges.append((c, i)); life.append(i - c)
    A, T = walk_matrix(L, edges)
    rng = np.random.default_rng(0)
    mid = np.arange(int(0.4 * L), int(0.6 * L)); starts = rng.choice(mid, 150, replace=False)
    ds = spectral_dim(T, starts, 320)
    adj = adj_list(L, edges)
    vol, _ = balls(adj, starts[:40], 14)
    # time separation (in sweeps) reached at graph distance r
    tsep = np.zeros(15); tcnt = np.zeros(15)
    for s0 in starts[:40]:
        d = {int(s0): 0}; q = deque([int(s0)])
        while q:
            x = q.popleft(); dx = d[x]
            if dx >= 14: continue
            for y in adj[x]:
                if y not in d: d[y] = dx + 1; q.append(y); tsep[dx + 1] += abs(y - s0) / N; tcnt[dx + 1] += 1
    tsep = tsep / np.maximum(tcnt, 1)
    life = np.array(life) / N
    frac = np.bincount(nb, minlength=5)[1:5] / L
    return dict(L=L, ds=ds, vol=vol, life_mean=life.mean(), life_med=np.median(life), life_p99=np.quantile(life, 0.99),
                n0n3=(n0 / n3).mean(), moves=frac, tsep=tsep)

def presents(path):
    out = []; f = open(path); line = f.readline()
    while line:
        _, n3, n0 = line.split(); n3 = int(n3)
        edges = set()
        for t in range(n3):
            for u in map(int, f.readline().split()): edges.add((min(t, u), max(t, u)))
        out.append((n3, int(n0), list(edges))); line = f.readline()
    return out

def present_stats(ps):
    rng = np.random.default_rng(1); ds_acc = {}; r_acc = []; vols = []
    for n3, n0, edges in ps[-8:]:
        A, T = walk_matrix(n3, edges)
        starts = rng.choice(n3, min(100, n3), replace=False)
        for k, v in spectral_dim(T, starts, 160).items(): ds_acc.setdefault(k, []).append(v)
        vol, rbar = balls(adj_list(n3, edges), starts[:30], 12); r_acc.append(rbar); vols.append(vol)
    return {k: float(np.mean(v)) for k, v in ds_acc.items()}, float(np.mean(r_acc)), np.mean(vols, 0)

if __name__ == "__main__":
    pre, N = sys.argv[1], int(sys.argv[2])
    h = history(pre + ".history", N)
    print("HISTORY cells", h["L"], "N0/N3 along line %.3f" % h["n0n3"], "move fractions (1->4,2->3,3->2,4->1)", np.round(h["moves"][[0, 1, 2, 3]], 3))
    print("  lifetime of a 4-clique in sweeps: mean %.2f median %.3f 99%% %.2f" % (h["life_mean"], h["life_med"], h["life_p99"]))
    print("  4D spectral dimension by step range:", {k: round(v, 2) for k, v in h["ds"].items()})
    print("  4D ball volume r=1..14:", np.round(h["vol"][1:], 0).astype(int).tolist())
    print("  mean time separation (sweeps) at distance r=2,4,..,14:", np.round(h["tsep"][2::2], 2).tolist())
    v = h["vol"]; print("  4D ball growth exponent r 4->8: %.2f, 8->14: %.2f" % (np.log(v[8] / v[4]) / np.log(2), np.log(v[14] / v[8]) / np.log(14 / 8)))
    ds, rbar, vol = present_stats(presents(pre + ".presents"))
    print("PRESENT 3D spectral dimension:", {k: round(v, 2) for k, v in ds.items()}, "mean dual distance %.2f" % rbar)
    print("  3D ball volume r=1..12:", np.round(vol[1:], 0).astype(int).tolist())
