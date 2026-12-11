# Reference values (spec 43): the same estimators on dual graphs of FLAT simplicial complexes
# (Kuhn triangulation, every cube cut into d! simplices), periodic. These are the right comparison
# for dual graphs of simplicial histories (degree 5) and presents (degree 4).
import itertools, numpy as np
from analyze import walk_matrix, spectral_dim, balls, adj_list
rng = np.random.default_rng(0)
def kuhn_dual(dims):
    d = len(dims); simp = {}
    for p in itertools.product(*[range(n) for n in dims]):
        for perm in itertools.permutations(range(d)):
            q = list(p); vs = [tuple(q)]
            for ax in perm:
                q = list(q); q[ax] = (q[ax] + 1) % dims[ax]; vs.append(tuple(q))
            simp[frozenset(vs)] = len(simp)
    faces = {}
    for s, i in simp.items():
        for f in itertools.combinations(sorted(s), d): faces.setdefault(f, []).append(i)
    E = [(a, b) for f, ts in faces.items() for a, b in [ts]]
    assert all(len(ts) == 2 for ts in faces.values())
    return len(simp), E
def report(name, dims, smax=320):
    n, E = kuhn_dual(dims); A, T = walk_matrix(n, E); starts = rng.choice(n, 150, replace=False)
    ds = spectral_dim(T, starts, smax); vol, rbar = balls(adj_list(n, E), starts[:30], 14)
    print(f"{name:40s} n={n:6d} ds:", {k: round(float(v), 2) for k, v in ds.items()},
          "ball exp 4->8: %.2f 8->14: %.2f" % (np.log(vol[8] / vol[4]) / np.log(2), np.log(vol[14] / vol[8]) / np.log(14 / 8)))
report("flat 4D Kuhn dual 4x4x4 x 40", (4, 4, 4, 40))
report("flat 4D Kuhn dual 5x5x5 x 24", (5, 5, 5, 24))
report("flat 4D Kuhn dual 7x7x7x7", (7, 7, 7, 7))
report("flat 3D Kuhn dual 4x4x4 x 120 (3D slab)", (4, 4, 120))
