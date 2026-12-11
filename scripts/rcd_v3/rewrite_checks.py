"""Checks for RCD_SPEC section 19: rewrites as entities, their two relations, and where handedness can come from.
Run: python3 rewrite_checks.py
1. Rewrites of a 3D network (space). A rewrite replaces the 4-cliques around a clique tau (its inputs) by the 4-cliques
   around a new clique S (its outputs); tau + S are its 5 points. Two rewrites available at the same moment either
   share an input, or would create the same new clique, or can be done in either order with the same result.
2. A regular flat history (4D grid cut into 5-cliques, swept along its diagonal): how many rewrites of each kind.
3. Two-state mode fired / not fired, read as occupied / empty, on a regular 3D arrangement.
   "A before B" allows only: both fire or both undo together. "A or B" (alternatives) allows only: fired passes from one to the other.
   Only the first: no massless particle. Only the second: no spin. Both: isolated points with spin-1/2, left = right in number.
4. One handedness on a wall. Four states per rewrite (fired or not, even or odd sub-clique). The five operators are
   fire + undo, their difference, add + remove a point, their difference, and the overall sign. A 4D arrangement in which the
   overall-sign term changes sign across a wall (the present) binds a massless spin-1/2 particle of one handedness to the wall;
   the other handedness sits at the far end (the beginning). Known mechanism (Kaplan 1992); the reading as rewrites is ours.
"""
import itertools, random
import numpy as np
from scipy.optimize import fsolve

comb, FS = itertools.combinations, frozenset


# ---------------------------------------------------------------- 1. rewrites of 3D space
class Space3:
    def __init__(self):
        self.tets, self.inc, self.new = set(), {}, 5
        for c in comb(range(5), 4):
            self.add(FS(c))

    def add(self, t):
        self.tets.add(t)
        for m in (1, 2, 3):
            for f in comb(t, m):
                self.inc.setdefault(FS(f), set()).add(t)

    def rem(self, t):
        self.tets.discard(t)
        for m in (1, 2, 3):
            for f in comb(t, m):
                f = FS(f)
                self.inc[f].discard(t)
                if not self.inc[f]:
                    del self.inc[f]

    def exists(self, c):
        return c in self.tets if len(c) == 4 else c in self.inc

    def rewrites(self):
        """All rewrites available now, as (tau, S)."""
        out = [(t, FS([self.new + i])) for i, t in enumerate(sorted(self.tets, key=sorted))]  # 1 -> 4, each with its own new point
        for f, star in self.inc.items():
            if len(star) == 5 - len(f) and len(self.tets) > 5:  # 2 -> 3, 3 -> 2, 4 -> 1
                S = FS(set().union(*star) - f)
                if len(S) == 5 - len(f) and not self.exists(S):
                    out.append((f, S))
        return out

    def available(self, r):
        tau, S = r
        if len(tau) == 4:
            return tau in self.tets and not any(S <= t for t in self.tets)
        star = self.inc.get(tau, ())
        return len(star) == len(S) and FS(set().union(*star) - tau) == S and not self.exists(S)

    @staticmethod
    def inputs(r):
        return {r[0] | (r[1] - {s}) for s in r[1]}

    @staticmethod
    def outputs(r):
        return {r[1] | (r[0] - {t}) for t in r[0]}

    def fire(self, r):
        for t in self.inputs(r):
            self.rem(t)
        for t in self.outputs(r):
            self.add(t)
        self.new = max(self.new, max(r[1]) + 1)

    def copy(self):
        c = Space3.__new__(Space3)
        c.tets, c.new = set(self.tets), self.new
        c.inc = {f: set(s) for f, s in self.inc.items()}
        return c


def relation_check(rng, states=12, moves_between=40):
    sp = Space3()
    kinds = {1: 0, 2: 0, 3: 0, 4: 0}
    tally = {"share an input": 0, "create the same clique": 0, "either order, same result": 0, "other": 0}
    for _ in range(states):
        for _ in range(moves_between):
            rs = sp.rewrites()
            if len(sp.tets) > 70:
                rs = [r for r in rs if len(r[1]) > len(r[0])] or rs
            r = rng.choice(rs)
            kinds[len(r[1])] += 1  # number of inputs
            sp.fire(r)
        rs = sp.rewrites()
        for a, b in comb(rs, 2):
            if Space3.inputs(a) & Space3.inputs(b):
                tally["share an input"] += 1
                continue
            x, y = sp.copy(), sp.copy()
            x.fire(a)
            y.fire(b)
            if x.available(b) and y.available(a):
                x.fire(b)
                y.fire(a)
                tally["either order, same result" if x.tets == y.tets else "other"] += 1
            elif (a[1] <= b[1] and b[1] <= a[0] | a[1]) or (b[1] <= a[1] and a[1] <= b[0] | b[1]):
                tally["create the same clique"] += 1
            else:
                tally["other"] += 1
    return kinds, tally


# ---------------------------------------------------------------- 2. regular flat history
def regular_history(dim=4):
    """Kuhn triangulation of the dim-cube, swept along T close to the diagonal: inputs = faces through which T enters."""
    T = np.ones(dim) + 0.01 * np.arange(dim, 0, -1)
    count = {}
    for perm in itertools.permutations(range(dim)):
        v = [np.zeros(dim)]
        for k in perm:
            v.append(v[-1] + np.eye(dim)[k])
        v = np.array(v)
        n_in = 0
        for k in range(dim + 1):
            face = np.delete(v, k, axis=0)
            nrm = np.linalg.svd(face[1:] - face[0])[2][-1]  # normal of the face
            if nrm @ (v[k] - face[0]) < 0:
                nrm = -nrm  # now pointing into the simplex
            n_in += nrm @ T > 0
        count[n_in] = count.get(n_in, 0) + 1
    return dict(sorted(count.items()))


# ---------------------------------------------------------------- 3. the two relations as two kinds of coupling
sig = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)
steps = np.array([s for s in itertools.product((-1, 0, 1), repeat=3) if s > (0, 0, 0)])


class Mode:
    """xi(p) = mu + sum over 'alternative' steps of hopping; Delta(p) = sum over 'before' steps of pair firing (odd in p)."""

    def __init__(self, rng, before, alt, mu=None):
        w = 1 / (1 + (steps ** 2).sum(1))
        self.t = (rng.normal(size=13) + 1j * rng.normal(size=13)) * w * alt
        self.D = (rng.normal(size=13) + 1j * rng.normal(size=13)) * w * before
        self.mu = rng.normal() if mu is None else mu

    def d(self, p):
        ph = np.asarray(p) @ steps.T
        xi_even = self.mu + 2 * (self.t.real * np.cos(ph)).sum(-1)
        Dl = (2j * self.D * np.sin(ph)).sum(-1)
        return np.stack([Dl.real, -Dl.imag, xi_even], -1)

    def jac(self, p, e=1e-6):
        return np.array([(self.d(p + e * np.eye(3)[j]) - self.d(p - e * np.eye(3)[j])) / (2 * e) for j in range(3)]).T

    def nodes(self, rng, tries=300):
        found = []
        for _ in range(tries):
            p, info, ok, _ = fsolve(self.d, rng.uniform(-np.pi, np.pi, 3), full_output=True, xtol=1e-13)
            if ok == 1 and np.abs(self.d(p)).max() < 1e-10:
                p = (p + np.pi) % (2 * np.pi) - np.pi
                if all(np.abs(np.angle(np.exp(1j * (p - q)))).max() > 1e-5 for q in found):
                    found.append(p)
        return found


def coupling_check(rng, n=40):
    g = np.linspace(-np.pi, np.pi, 40, endpoint=False)
    P = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1)
    half = np.arange(13) % 2
    gaps = []
    for _ in range(n):  # "before" only: smallest |d| over all momenta, in units of the count term |mu|
        m = Mode(rng, np.ones(13), np.zeros(13))
        gaps.append(np.linalg.norm(m.d(P), axis=-1).min() / abs(m.mu))
    with_nodes, zero, cnt = 0, 0, []
    for _ in range(n):
        m = Mode(rng, half, 1 - half)  # "before" on some neighbour steps, "alternative" on the others
        nd = m.nodes(rng)
        if nd:
            with_nodes += 1
            cnt.append(len(nd))
            zero += sum(int(np.sign(np.linalg.det(m.jac(p)))) for p in nd) == 0
    return gaps, with_nodes, zero, cnt


def line_check(rng):
    """'Before' only, no count term: the zeros of Delta(p) form curves."""
    m = Mode(rng, np.ones(13), np.zeros(13), mu=0.0)
    f = lambda p: m.d(p)[:2]
    p = None
    while p is None:
        q, info, ok, _ = fsolve(lambda x: np.append(f(x), 0.0), rng.uniform(-3, 3, 3), full_output=True)
        if np.abs(f(q)).max() < 1e-10:
            p = q
    L, tp, worst = 0.0, None, 0.0
    for _ in range(300):
        J = np.array([(f(p + 1e-6 * np.eye(3)[j]) - f(p - 1e-6 * np.eye(3)[j])) / 2e-6 for j in range(3)]).T
        t = np.linalg.svd(J)[2][-1]
        if tp is not None and t @ tp < 0:
            t = -t
        q = p + 0.02 * t
        for _ in range(6):
            Jq = np.array([(f(q + 1e-6 * np.eye(3)[j]) - f(q - 1e-6 * np.eye(3)[j])) / 2e-6 for j in range(3)]).T
            q = q - np.linalg.pinv(Jq) @ f(q)
        worst, L, p, tp = max(worst, np.abs(f(q)).max()), L + np.linalg.norm(q - p), q, t
    return L, worst


# ---------------------------------------------------------------- 4. one handedness on a wall
s0, sx, sy, sz = np.eye(2), sig[0], sig[1], sig[2]
G = [np.kron(sx, s0), np.kron(sy, s0), np.kron(sz, sx), np.kron(sz, sy)]  # fire + undo, difference, add + remove, difference
G5 = np.kron(sz, sz)  # overall sign: fired-or-not times even-or-odd


def wall(p, mass):
    """4D arrangement, 3 momenta p, layers along the history. mass[s] multiplies the overall-sign term on layer s."""
    L = len(mass)
    H = np.zeros((4 * L, 4 * L), complex)
    hop = (-1j * G[3] - G5) / 2
    for s in range(L):
        H[4 * s:4 * s + 4, 4 * s:4 * s + 4] = sum(np.sin(p[a]) * G[a] for a in range(3)) + (mass[s] + 4 - np.cos(p).sum()) * G5
        if s + 1 < L:
            H[4 * s:4 * s + 4, 4 * s + 4:4 * s + 8] = hop
            H[4 * s + 4:4 * s + 8, 4 * s:4 * s + 4] = hop.conj().T
    return H


def wall_check(L=40):
    mass = np.where(np.arange(L) < L // 2, -1.0, 1.0)  # past half: fired side; future half: not fired
    e, v = np.linalg.eigh(wall(np.zeros(3), mass))
    low = np.argsort(np.abs(e))[:4]
    V = v[:, low]
    layer = np.repeat(np.arange(L), 4)
    pos, u = np.linalg.eigh(V.conj().T @ (layer[:, None] * V))
    out = []
    for name, cols in (("far end (the beginning)", [0, 1]), ("wall (the present)", [2, 3])):
        B = V @ u[:, cols]
        J = np.zeros((3, 3))
        for a in range(3):
            h = B.conj().T @ ((wall(1e-4 * np.eye(3)[a], mass) - wall(-1e-4 * np.eye(3)[a], mass)) / 2e-4) @ B
            J[:, a] = [np.trace(s @ h).real / 2 for s in sig]
        q = np.array([0.03, -0.02, 0.025])
        ev = np.linalg.eigvalsh(wall(q, mass))
        out.append((name, pos[cols].mean(), np.linalg.det(J), np.linalg.svd(J, compute_uv=False), np.abs(ev).min() / np.linalg.norm(q)))
    return np.abs(e[low]).max(), np.sort(np.abs(e))[4], out


if __name__ == "__main__":
    rng = random.Random(2)
    kinds, tally = relation_check(rng)
    print("1. random history of a 3D network: rewrites by number of inputs", kinds)
    print("   pairs of rewrites available at the same moment:", tally)
    print("2. regular flat history, rewrites per cell by number of inputs:  2D space", regular_history(3), " 3D space", regular_history(4))
    nr = np.random.default_rng(1)
    gaps, with_nodes, zero, cnt = coupling_check(nr)
    print("3. 'before' only, with a count term mu: smallest |d| over all momenta = %.3f to %.3f times |mu| in 40 models (never below 1: massive)" % (min(gaps), max(gaps)))
    Lc, worst = line_check(nr)
    print("   'before' only, no count term: zeros followed along a curve of length %.1f (|Delta| < %.0e): lines, no cone" % (Lc, worst))
    print("   both relations: %d of 40 models have isolated points (median %d); left = right in number in %d of them" % (with_nodes, int(np.median(cnt)), zero))
    emax, enext, out = wall_check()
    print("4. wall: four states at zero cost (below %.0e; next state at %.2f)" % (emax, enext))
    for name, pos, det, sv, speed in out:
        print("   %-24s layer %4.1f  handedness %+d  speeds %s  energy/|q| at small q %.3f" % (name, pos, np.sign(det), np.round(sv, 3), speed))
