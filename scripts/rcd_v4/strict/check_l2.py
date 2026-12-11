# Check the cutoff-2 closed forms against brute-force path counts on random rewrites.
import random
from drc_moves import *
rng = random.Random(5)
flat = Present(*kuhn(5)); P = Present(set(flat.tets), flat.nv)
for _ in range(30): P.do23(*rng.choice([m for m in P.flips23() if 0 in m[1:]]))
for _ in range(60): P.do14(rng.choice(sorted(P.tets)))
nr = lambda v: len(P.adj[v])
err = 0
for f, d, e in rng.sample(list(P.flips23()), 40):
    c = len(P.adj[d] & P.adj[e]); err = max(err, abs(d23(P, f, d, e, 2) - (nr(d) + nr(e) - 3 * c) / 4))
for u, w in list(P.edges32())[:40]:
    c = len(P.adj[u] & P.adj[w]); err = max(err, abs(d32(P, (u, w), 2) + (nr(u) - 1 + nr(w) - 1 - 3 * c) / 4))
for t in rng.sample(sorted(P.tets), 40):
    err = max(err, abs(d14(P, t, 2) - sum(nr(a) - 3 for a in t) / 4))
for p in P.deg4()[:40]:
    err = max(err, abs(d41(P, p, 2) + sum(nr(a) - 4 for a in P.adj[p]) / 4))
print("largest mismatch", err, "flips", len(list(P.edges32())), "deg4", len(P.deg4()))
