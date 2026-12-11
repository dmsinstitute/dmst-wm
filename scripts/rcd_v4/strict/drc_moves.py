"""How much each rewrite changes David's path-count RC (simple paths between unlinked pairs, weight 1/L^2, L <= Lmax).
Configurations: flat Kuhn 3-torus; the same with one hub point grown by flips; the same with bumps (1->4 stacks).
Exact: every path is enumerated. Usage: python3 drc_moves.py Lmax samples"""
import itertools, random, sys
from collections import defaultdict

def kuhn(L):
    tets = set()
    idx = lambda p: (p[0] % L) * L * L + (p[1] % L) * L + p[2] % L
    for i, j, k in itertools.product(range(L), repeat=3):
        for perm in itertools.permutations(range(3)):
            p = [i, j, k]; vs = [idx(p)]
            for ax in perm:
                p[ax] += 1; vs.append(idx(p))
            tets.add(tuple(sorted(vs)))
    return tets, L ** 3

class Present:
    def __init__(self, tets, nv):
        self.tets = set(tets); self.nv = nv
        self.adj = defaultdict(set); self.tri = defaultdict(set)
        for t in self.tets: self._add(t)
    def _add(self, t):
        for a, b in itertools.combinations(t, 2): self.adj[a].add(b); self.adj[b].add(a)
        for f in itertools.combinations(t, 3): self.tri[f].add(t)
    def _rebuild(self):
        self.adj = defaultdict(set); self.tri = defaultdict(set)
        for t in self.tets: self._add(t)
    def flips23(self):
        for f, ts in self.tri.items():
            if len(ts) != 2: continue
            t1, t2 = ts; d = (set(t1) - set(f)).pop(); e = (set(t2) - set(f)).pop()
            if e not in self.adj[d]: yield f, d, e
    def do23(self, f, d, e):
        for t in list(self.tri[f]): self.tets.discard(t)
        for a, b in itertools.combinations(f, 2): self.tets.add(tuple(sorted((a, b, d, e))))
        self._rebuild()
    def do14(self, t):
        p = self.nv; self.nv += 1; self.tets.discard(t)
        for f in itertools.combinations(t, 3): self.tets.add(tuple(sorted(f + (p,))))
        self._rebuild(); return p
    def edges32(self):
        star = defaultdict(list)
        for t in self.tets:
            for e in itertools.combinations(t, 2): star[e].append(t)
        for e, ts in star.items():
            if len(ts) != 3: continue
            link = tuple(sorted(set().union(*ts) - set(e)))
            if link not in self.tri: yield e
    def deg4(self):
        cnt = defaultdict(int)
        for t in self.tets:
            for v in t: cnt[v] += 1
        return [v for v, c in cnt.items() if c == 4]

def paths_through_edge(adj, u, v, Lmax, linked):
    """Sum of 1/L^2 over simple paths of length 2..Lmax that use edge u-v, between unlinked endpoints."""
    tot = 0.0
    def right(y, used, Ll, x):
        nonlocal tot
        if Ll >= 2 and y not in adj[x]: tot += 1.0 / Ll ** 2
        if Ll == Lmax: return
        for z in adj[y]:
            if z not in used: used.add(z); right(z, used, Ll + 1, x); used.discard(z)
    def left(x, used, Ll):
        right(v, used, Ll + 1, x)
        if Ll + 1 == Lmax: return
        for z in adj[x]:
            if z not in used: used.add(z); left(z, used, Ll + 1); used.discard(z)
    left(u, {u, v}, 0)
    return tot

def paths_between(adj, u, v, Lmax):
    tot = 0.0
    def go(y, used, Ll):
        nonlocal tot
        if Ll == Lmax: return
        for z in adj[y]:
            if z == v:
                if Ll + 1 >= 2: tot += 1.0 / (Ll + 1) ** 2
            elif z not in used: used.add(z); go(z, used, Ll + 1); used.discard(z)
    go(u, {u}, 0); return tot

def paths_through_vertex(adj, p, Lmax):
    """Sum over simple paths of length 2..Lmax containing p, between unlinked endpoints (each path once)."""
    tot = 0.0
    # paths with p as an endpoint
    def go(y, used, Ll, x):
        nonlocal tot
        if Ll >= 2 and y not in adj[x]: tot += 1.0 / Ll ** 2
        if Ll == Lmax: return
        for z in adj[y]:
            if z not in used: used.add(z); go(z, used, Ll + 1, x); used.discard(z)
    go(p, {p}, 0, p)
    # p interior: choose two distinct neighbours a < b of p as the path's neighbours of p, extend both sides
    nb = sorted(adj[p])
    for a, b in itertools.combinations(nb, 2):
        def left(x, used, Ll):
            nonlocal tot
            def right(y, used2, L2):
                nonlocal tot
                if L2 >= 2 and y not in adj[x]: tot += 1.0 / L2 ** 2
                if L2 == Lmax: return
                for z in adj[y]:
                    if z not in used2: used2.add(z); right(z, used2, L2 + 1); used2.discard(z)
            right(b, used, Ll + 2)
            if Ll + 2 == Lmax: return
            for z in adj[x]:
                if z not in used: used.add(z); left(z, used, Ll + 1); used.discard(z)
        left(a, {p, a, b}, 0)
    return tot

def d23(P, f, d, e, Lmax):
    adj2 = {k: set(s) for k, s in P.adj.items()}; adj2[d].add(e); adj2[e].add(d)
    return paths_through_edge(adj2, d, e, Lmax, None) - paths_between(P.adj, d, e, Lmax)

def d32(P, e, Lmax):
    u, v = e
    adj2 = {k: set(s) for k, s in P.adj.items()}; adj2[u].discard(v); adj2[v].discard(u)
    return paths_between(adj2, u, v, Lmax) - paths_through_edge(P.adj, u, v, Lmax, None)

def d14(P, t, Lmax):
    adj2 = {k: set(s) for k, s in P.adj.items()}; p = -1; adj2[p] = set(t)
    for a in t: adj2[a].add(p)
    return paths_through_vertex(adj2, p, Lmax)

def d41(P, p, Lmax):
    return -paths_through_vertex(P.adj, p, Lmax)

if __name__ == "__main__":
    Lmax = int(sys.argv[1]); S = int(sys.argv[2]); rng = random.Random(1)
    flat = Present(*kuhn(6))
    hub = Present(set(flat.tets), flat.nv); h = 0
    for _ in range(80):
        c = [m for m in hub.flips23() if h in (m[1], m[2])]
        if not c: break
        hub.do23(*rng.choice(c))
    bump = Present(set(flat.tets), flat.nv)
    for _ in range(300): bump.do14(rng.choice(sorted(bump.tets)))
    def report(name, P, near=None):
        ms = list(P.flips23()); es = list(P.edges32()); d4 = P.deg4()
        if near is not None:
            ms = [m for m in ms if near in m[0] or near in m[1:]]; es = [e for e in es if near in P.adj[e[0]] | {e[0]}]
            ts = [t for t in P.tets if near in t]; d4 = [v for v in d4 if near in P.adj[v]]
        else: ts = sorted(P.tets)
        out = {}
        for lab, items, fn in (("2->3", ms, lambda m: d23(P, *m, Lmax)), ("3->2", es, lambda e: d32(P, e, Lmax)),
                               ("1->4", ts, lambda t: d14(P, t, Lmax)), ("4->1", d4, lambda v: d41(P, v, Lmax))):
            if not items: out[lab] = None; continue
            vals = [fn(x) for x in rng.sample(list(items), min(S, len(items)))]
            out[lab] = (len(items), sum(abs(x) for x in vals) / len(vals), min(vals), max(vals))
        nt = len(P.tets); deg = max(len(P.adj[v]) for v in P.adj)
        print(f"{name}: tets {nt} points {len(P.adj)} max relations at a point {deg}")
        for lab, o in out.items():
            print(f"   {lab}: " + ("none available" if o is None else f"available {o[0]} ({o[0]/nt:.2f} per tet), mean |dRC| {o[1]:.2f}, range {o[2]:.2f} .. {o[3]:.2f}"))
    report("flat", flat)
    report("hub, moves touching the hub", hub, near=h)
    report("hub, all moves", hub)
    report("bumps", bump)
