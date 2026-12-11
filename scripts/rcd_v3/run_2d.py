"""2D run of the rule with the forced RCD (RCD_SPEC 11.8 test 1). Run: python3 run_2d.py
In 2D the forced RCD is constant under allowed rewrites, so the rule makes every allowed network equally likely.
A. No layers: random sphere networks (every relation in exactly two triangles), rewrite = flip a relation. Expect dimension 4.
B. Layers: each layer a ring, triangles only between neighbouring layers, rewrites = flip, or move a point between rings. Expect 2.
Dimension from S(r), the number of points at distance r, which grows like r^(d-1); and from mean distance ~ V^(1/d).
"""
import math, random, sys
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import shortest_path

rng = random.Random(1)


def key(a, b):
    return (a, b) if a < b else (b, a)


class Sphere:
    def __init__(self, V):
        self.opp, self.nbr = {}, {v: set() for v in range(V)}
        for a, b, c in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]:
            for x, y, z in [(a, b, c), (a, c, b), (b, c, a)]:
                self.opp.setdefault(key(x, y), []).append(z)
                self.nbr[x].add(y), self.nbr[y].add(x)
        for v in range(4, V):  # put a new point inside a random triangle
            a, b = rng.choice(list(self.opp))
            c = self.opp[key(a, b)][0]
            for x, y, z in [(a, b, c), (b, c, a), (a, c, b)]:
                o = self.opp[key(x, y)]
                o[o.index(z)] = v
            self.opp[key(v, a)], self.opp[key(v, b)], self.opp[key(v, c)] = [b, c], [a, c], [a, b]
            for x in (a, b, c):
                self.nbr[v].add(x), self.nbr[x].add(v)
        self.edges = list(self.opp)

    def flip(self):
        i = rng.randrange(len(self.edges))
        a, b = self.edges[i]
        c, d = self.opp[(a, b)]
        if d in self.nbr[c] or len(self.nbr[a]) <= 3 or len(self.nbr[b]) <= 3:
            return
        self.apply(i, a, b, c, d)

    def apply(self, i, a, b, c, d):
        for (x, y), old, new in [((a, c), b, d), ((b, c), a, d), ((a, d), b, c), ((b, d), a, c)]:
            o = self.opp[key(x, y)]
            o[o.index(old)] = new
        del self.opp[(a, b)]
        self.opp[key(c, d)] = [a, b]
        self.edges[i] = key(c, d)
        self.nbr[a].discard(b), self.nbr[b].discard(a), self.nbr[c].add(d), self.nbr[d].add(c)

    def graph(self):
        return len(self.nbr), self.edges


class TreeSphere(Sphere):
    """Sphere networks weighted by their number of spanning trees, i.e. summed over a tree carried in the state (RCD_SPEC 9a).
    M is the inverse of the Laplacian with point 0 removed; tree-count ratios for a flip come from it in O(1)."""

    def __init__(self, V, power=1):  # power 2 = a field on every level (points, relations, triangles), RCD_SPEC 12
        super().__init__(V)
        self.accepted, self.power = 0, power
        self.reset()

    def reset(self):
        n = len(self.nbr)
        L = np.zeros((n, n))
        for a, b in self.edges:
            L[a, a] += 1; L[b, b] += 1; L[a, b] -= 1; L[b, a] -= 1
        self.M = np.linalg.inv(L[1:, 1:])

    def vec(self, a, b):
        return [(a - 1, 1.0)] * (a > 0) + [(b - 1, -1.0)] * (b > 0)

    def quad(self, u, w):
        return sum(x * y * self.M[i, j] for i, x in u for j, y in w)

    def flip(self):
        i = rng.randrange(len(self.edges))
        a, b = self.edges[i]
        c, d = self.opp[(a, b)]
        if d in self.nbr[c] or len(self.nbr[a]) <= 3 or len(self.nbr[b]) <= 3:
            return
        u, w = self.vec(a, b), self.vec(c, d)
        r1 = 1 - self.quad(u, u)
        ratio = r1 * (1 + self.quad(w, w) + self.quad(w, u) ** 2 / r1)
        if rng.random() >= ratio ** self.power:
            return
        for vv, sign in ((u, 1), (w, -1)):  # remove a-b, then add c-d
            Mv = sum(x * self.M[:, j] for j, x in vv)
            self.M += sign * np.outer(Mv, Mv) / (1 - sign * sum(x * Mv[j] for j, x in vv))
        self.accepted += 1
        if self.accepted % 500 == 0:
            self.reset()
        self.apply(i, a, b, c, d)


class Layers:
    """Slab t lies between rings t and t+1 (periodic). It is a cyclic list of triangles: (0, i) has its base on edge i
    of ring t, (1, k) has its base on edge k of ring t+1. Labels run in cyclic order. Weight 1/prod(ring lengths)
    makes the rule uniform over networks rather than over labellings."""

    def __init__(self, T, l0):
        self.T, self.l = T, [l0] * T
        self.slab = [[(s, i) for i in range(l0) for s in (0, 1)] for _ in range(T)]
        self.M = T * l0

    def flip(self):
        s = self.slab[rng.randrange(self.T)]
        p = rng.randrange(len(s))
        q = (p + 1) % len(s)
        if s[p][0] != s[q][0]:
            s[p], s[q] = s[q], s[p]

    @staticmethod
    def gap(s, kind, lab):  # position of (kind, lab) and how many of the other kind follow it before the next of its kind
        p = s.index((kind, lab))
        n, j = 0, (p + 1) % len(s)
        while s[j][0] != kind:
            n, j = n + 1, (j + 1) % len(s)
        return p, n

    def remove(self, t, e):
        up, dn = self.slab[t], self.slab[(t - 1) % self.T]
        up.remove((0, e))
        dn.remove((1, e))
        self.slab[t] = [(k, i - (k == 0 and i > e)) for k, i in up]
        self.slab[(t - 1) % self.T] = [(k, i - (k == 1 and i > e)) for k, i in dn]
        self.l[t] -= 1

    def slots(self, t, j):  # D's after U_(j-1) in slab t, U's after D_(j-1) in slab t-1
        l = self.l[t]
        return self.gap(self.slab[t], 0, (j - 1) % l)[1], self.gap(self.slab[(t - 1) % self.T], 1, (j - 1) % l)[1]

    def insert(self, t, j, x, y):
        l = self.l[t]
        for kind, sl, off in [(0, t, x), (1, (t - 1) % self.T, y)]:
            s = self.slab[sl]
            p = s.index((kind, (j - 1) % l))
            s = [(k, i + (k == kind and i >= j)) for k, i in s]
            s.insert(p + 1 + off, (kind, j))
            self.slab[sl] = s
        self.l[t] += 1

    def move(self):
        r = rng.randrange(self.M)
        t = 0
        while r >= self.l[t]:
            r, t = r - self.l[t], t + 1
        e = r
        if self.l[t] <= 3:
            return
        t2 = rng.randrange(self.T)
        keep = {u: list(self.slab[u]) for u in {t, (t - 1) % self.T, t2, (t2 - 1) % self.T}}
        keep_l = list(self.l)
        lt = self.l[t]
        self.remove(t, e)
        ar, ur = self.slots(t, e)
        lt2 = self.l[t2]
        j = rng.randrange(lt2 + 1)
        a, u = self.slots(t2, j)
        x, y = rng.randrange(a + 1), rng.randrange(u + 1)
        ratio = (lt2 + 1) * (a + 1) * (u + 1) / (self.l[t] + 1) / (ar + 1) / (ur + 1)
        if t2 != t:
            ratio *= lt * lt2 / ((lt - 1) * (lt2 + 1))
        if rng.random() < ratio:
            self.insert(t2, j, x, y)
        else:
            for u, sl in keep.items():
                self.slab[u] = sl
            self.l = keep_l

    def graph(self):
        off = np.concatenate([[0], np.cumsum(self.l)])
        E = []
        for t in range(self.T):
            lt, ln, s = self.l[t], self.l[(t + 1) % self.T], self.slab[t]
            v = lambda i: off[t] + i
            w = lambda k: off[(t + 1) % self.T] + k
            E += [(v(i), v((i + 1) % lt)) for i in range(lt)]
            p = s.index((0, 0))
            q = (p - 1) % len(s)
            while s[q][0] != 1:
                q = (q - 1) % len(s)
            b, c = 0, (s[q][1] + 1) % ln
            E.append((v(b), w(c)))
            for m in range(len(s)):
                k, i = s[(p + m) % len(s)]
                if k == 0:
                    assert i == b
                    b = (b + 1) % lt
                else:
                    assert i == c
                    c = (c + 1) % ln
                E.append((v(b), w(c)))
        return int(off[-1]), E


def measure(n, E, src=40):
    E = np.array(E)
    A = coo_matrix((np.ones(len(E)), (E[:, 0], E[:, 1])), shape=(n, n))
    D = shortest_path(A, directed=False, unweighted=True, indices=rng.sample(range(n), min(src, n)))
    S = np.bincount(D.astype(int).ravel()) / len(D)
    return D.mean(), S


def run(make, sweeps=150, samples=20, moves_per_sweep=None):
    sys_, Ssum, dsum = make(), None, 0.0
    n = sys_.graph()[0]
    for k in range(sweeps + samples * 10):
        for _ in range(n * 2):
            if isinstance(sys_, Layers) and rng.random() < 0.5:
                sys_.move()
            else:
                sys_.flip()
        if k >= sweeps and (k - sweeps) % 10 == 0:
            d, S = measure(*sys_.graph())
            dsum += d
            Ssum = S if Ssum is None else np.pad(Ssum, (0, max(0, len(S) - len(Ssum)))) + np.pad(S, (0, max(0, len(Ssum) - len(S))))
    return dsum / samples, Ssum / samples, sys_


def local_dim(S, lo, hi):
    r = np.arange(len(S))
    sl = np.polyfit(np.log(r[lo:hi]), np.log(S[lo:hi]), 1)[0]
    return sl + 1


if __name__ == "__main__":
    sizes = [int(a) for a in sys.argv[1:] if a.isdigit()] or [900, 2500, 6400, 14400]
    cases = [("A. no layers (sphere)", lambda V: (lambda: Sphere(V))),
             ("A2. no layers, carrying a spanning tree", lambda V: (lambda: TreeSphere(V))),
             ("A3. no layers, a field on every level (trees squared)", lambda V: (lambda: TreeSphere(V, 2))),
             ("B. layers, rings = layers = sqrt(V)", lambda V: (lambda: Layers(int(math.isqrt(V)), int(math.isqrt(V))))),
             ("B'. layers, twice as many layers", lambda V: (lambda: Layers(2 * int(math.isqrt(V)), int(math.isqrt(V)) // 2)))]
    only = [c for c in cases if c[0].split(".")[0] in sys.argv[1].split(",")] if sys.argv[1:] and not sys.argv[1].isdigit() else cases
    for label, mk in only:
        print(label)
        ds = []
        for V in sizes:
            d, S, s = run(mk(V))
            ds.append(d)
            R = int(np.argmax(S))
            dim = local_dim(S, 2, max(4, R))
            extra = f", ring lengths min/mean/max {min(s.l)}/{np.mean(s.l):.0f}/{max(s.l)}" if isinstance(s, Layers) else ""
            print(f"   V={V:5d}  mean distance {d:6.2f}  S(r) up to peak r={R}: dimension {dim:4.2f}{extra}")
        sl = np.polyfit(np.log(sizes), np.log(ds), 1)[0]
        print(f"   mean distance ~ V^{sl:.3f}  ->  dimension {1/sl:.2f}")
        r = np.arange(1, len(S))
        print("   S(r) at largest V:", " ".join(f"{x:.0f}" for x in S[1:R + 3]))
        print("   local dimension 1 + dlnS/dlnr:", " ".join(f"{1 + math.log(S[k + 1] / S[k]) / math.log((k + 1) / k):.1f}" for k in range(1, R)))
