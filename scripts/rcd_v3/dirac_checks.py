"""Checks behind RCD_SPEC.md section 12 (2026-11-13). Run: python3 dirac_checks.py
The network's own operator: d sends a state on k-cliques to (k+1)-cliques ("is a face of", with sign), D = d + d*, L = D^2.
1. Signed sum over levels of any function of L equals the action A = chi (so A is the level-signed part of D's spectrum).
2. Relabeling invariance alone forces the coupling between neighbouring levels to be d (up to scale).
3. Symmetry elements on relations: the spectrum sees them only through loop products; the first term is the triangle sum.
4. 4D sphere networks: weight from one field with action <psi, D psi> gives a*points - b*5-cliques with computed a, b.
   The level-signed version of the same weight carries no shape information.
"""
import itertools, math, random, sys
import numpy as np

rng = random.Random(3)
nrng = np.random.default_rng(3)


def levels_from_graph(adj):
    lv = [[(v,) for v in sorted(adj)]]
    while True:
        nxt = [c + (w,) for c in lv[-1] for w in sorted(set.intersection(*(adj[v] for v in c))) if w > c[-1]]
        if not nxt:
            return lv
        lv.append(nxt)


def levels_from_tops(tops):
    lv = []
    for k in range(1, 6):
        lv.append(sorted({c for t in tops for c in itertools.combinations(sorted(t), k)}))
    return lv


def coboundaries(lv):
    ds = []
    for k in range(len(lv) - 1):
        idx = {c: i for i, c in enumerate(lv[k])}
        d = np.zeros((len(lv[k + 1]), len(lv[k])))
        for j, c in enumerate(lv[k + 1]):
            for i in range(len(c)):
                d[j, idx[c[:i] + c[i + 1:]]] = (-1) ** i
        ds.append(d)
    return ds


def random_graph(n, p):
    adj = {v: set() for v in range(n)}
    for u, v in itertools.combinations(range(n), 2):
        if rng.random() < p:
            adj[u].add(v), adj[v].add(u)
    return adj


def check_supertrace():
    print("1. Level-signed spectrum = chi (random networks, 13 points)")
    fs = [("e^(-x)", lambda x: np.exp(-x)), ("e^(-5x)", lambda x: np.exp(-5 * x)), ("1/(1+x)^2", lambda x: 1 / (1 + x) ** 2),
          ("cos x", np.cos)]
    worst, spread = 0.0, []
    for _ in range(20):
        lv = levels_from_graph(random_graph(13, rng.uniform(0.3, 0.7)))
        ds = coboundaries(lv)
        chi = sum((-1) ** k * len(l) for k, l in enumerate(lv))
        ev = []
        for k in range(len(lv)):
            L = np.zeros((len(lv[k]),) * 2)
            if k < len(ds):
                L += ds[k].T @ ds[k]
            if k > 0:
                L += ds[k - 1] @ ds[k - 1].T
            ev.append(np.linalg.eigvalsh(L))
        vals = []
        for _, f in fs:
            worst = max(worst, abs(sum((-1) ** k * f(e).sum() for k, e in enumerate(ev)) - chi))
            vals.append(sum(f(e).sum() for e in ev))
        spread.append(max(vals) - min(vals))
    print(f"   signed sum minus chi, worst over 20 networks x 4 functions: {worst:.1e}")
    print(f"   unsigned sum changes with the function (mean spread {np.mean(spread):.0f}): that part carries the shape")


def perm_rep(n, k, g, signed):
    subs = list(itertools.combinations(range(n), k))
    idx = {c: i for i, c in enumerate(subs)}
    M = np.zeros((len(subs),) * 2)
    for c in subs:
        img = [g[v] for v in c]
        order = sorted(range(k), key=lambda i: img[i])
        inv = sum(1 for a in range(k) for b in range(a + 1, k) if order[a] > order[b])
        M[idx[tuple(sorted(img))], idx[c]] = (-1) ** inv if signed else 1
    return M, subs


def check_equivariant(n=6):
    print(f"2. Maps from k-clique states to (k+1)-clique states that commute with relabeling ({n} points, all cliques present)")
    gens = [[1, 0] + list(range(2, n)), list(range(1, n)) + [0]]
    for signed in (True, False):
        out = []
        for k in range(1, n - 1):
            rows, mask = [], None
            for g in gens:
                Rk, sk = perm_rep(n, k, g, signed)
                Rk1, sk1 = perm_rep(n, k + 1, g, signed)
                rows.append(np.kron(np.eye(len(sk)), Rk1) - np.kron(Rk.T, np.eye(len(sk1))))  # vec(R1 M - M R)
            A = np.vstack(rows)
            dim_all = A.shape[1] - np.linalg.matrix_rank(A)
            inc = np.array([[set(c) <= set(t) for c in sk] for t in sk1]).T.reshape(-1)  # column-major vec
            A_loc = np.vstack([A, np.eye(A.shape[1])[~inc]])
            out.append((k, dim_all, A.shape[1] - np.linalg.matrix_rank(A_loc)))
        kind = "with sign (state flips under an odd relabeling)" if signed else "without sign"
        print(f"   {kind}: " + ", ".join(f"k={k}: {a} free (local only: {b})" for k, a, b in out))


def su2():
    q = nrng.normal(size=4)
    q /= np.linalg.norm(q)
    return np.array([[q[0] + 1j * q[1], q[2] + 1j * q[3]], [-q[2] + 1j * q[3], q[0] - 1j * q[1]]])


def check_gauge(n=12):
    adj = random_graph(n, 0.5)
    edges = [(u, v) for u in adj for v in adj[u] if u < v]
    U = {e: su2() for e in edges}

    def lap(U):
        L = np.zeros((2 * n, 2 * n), complex)
        for u in adj:
            L[2 * u:2 * u + 2, 2 * u:2 * u + 2] = len(adj[u]) * np.eye(2)
        for (u, v), M in U.items():
            L[2 * u:2 * u + 2, 2 * v:2 * v + 2] = -M
            L[2 * v:2 * v + 2, 2 * u:2 * u + 2] = -M.conj().T
        return L

    g = [su2() for _ in range(n)]
    U2 = {(u, v): g[u] @ M @ g[v].conj().T for (u, v), M in U.items()}
    e1, e2 = np.linalg.eigvalsh(lap(U)), np.linalg.eigvalsh(lap(U2))
    tri = [(a, b, c) for a, b, c in itertools.combinations(range(n), 3) if b in adj[a] and c in adj[a] and c in adj[b]]
    hol = sum(np.trace(U[(a, b)] @ U[(b, c)] @ U[(a, c)].conj().T).real for a, b, c in tri)
    deg = np.array([len(adj[v]) for v in range(n)])
    pred = 2 * (deg ** 3).sum() + 3 * 2 * (deg ** 2).sum() - 6 * hol
    print(f"3. Symmetry elements (SU(2)) on relations, {n} points, {len(edges)} relations, {len(tri)} triangles")
    print(f"   spectrum change under a separate relabeling at every point: {np.abs(e1 - e2).max():.1e}")
    print(f"   Tr L^3 = (network part) - 6 * sum over triangles of Re tr(loop product): error {abs((e1 ** 3).sum() - pred):.1e}")


class Sphere4:
    """4D sphere network kept as its 5-cliques; rewrites are the five bistellar flips."""

    def __init__(self):
        self.tops = {frozenset(c) for c in itertools.combinations(range(6), 5)}
        self.at = {v: {t for t in self.tops if v in t} for v in range(6)}
        self.new = 6

    def flip(self, k):  # k + 1 = number of points of the clique that is replaced
        t = rng.choice(tuple(self.tops)) if len(self.tops) < 50 else self._pick()
        sig = frozenset(rng.sample(sorted(t), k + 1))
        star = set.intersection(*(self.at[v] for v in sig))
        if len(star) != 5 - k:
            return False
        if k == 4:
            tau = frozenset([self.new])
            self.new += 1
            self.at[self.new - 1] = set()
        else:
            tau = frozenset(set().union(*star) - sig)
            if len(tau) != 5 - k or set.intersection(*(self.at[v] for v in tau)):
                return False
        if k == 0 and len(self.tops) <= 6:
            return False
        for s in star:
            self.tops.discard(s)
            for v in s:
                self.at[v].discard(s)
        for v in sig:
            s = (sig - {v}) | tau
            self.tops.add(s)
            for w in s:
                self.at[w].add(s)
        if k == 0:
            del self.at[next(iter(sig))]
        self._list = None
        return True

    _list = None

    def _pick(self):
        if self._list is None:
            self._list = tuple(self.tops)
        return rng.choice(self._list)


def field_weight(tops):
    lv = levels_from_tops(tops)
    S, loc = [], []
    for d in coboundaries(lv):
        s = np.linalg.svd(d, compute_uv=False)
        S.append(2 * np.log(s[s > 1e-9 * s[0]]).sum())
        loc.append(np.log(np.abs(d).sum(0)).sum())  # sum over k-cliques of ln(number of (k+1)-cliques they are part of)
    return [len(l) for l in lv], S, loc[:3]  # ln(weight of one complex field) = sum(S)


def check_induced(targets=(150, 300, 450, 600), qs=(0.02, 0.1, 0.3, 0.6, 1.0), holdout=False):
    print("4. 4D sphere networks: ln(weight) of one field with action <psi, D psi>, summed over the field")
    rows = []
    for target in targets:
        for q in qs:
            s = Sphere4()
            while len(s.tops) < target:
                s.flip(4 if rng.random() < q else 3)
            for _ in range(4 * target):
                s.flip(rng.choice((2, 2, 2, 3, 1)))
            f, S, loc = field_weight(s.tops)
            chi = f[0] - f[1] + f[2] - f[3] + f[4]
            assert chi == 2 and 2 * f[3] == 5 * f[4]
            rows.append((f[0], f[4], sum(S), S[0] - S[1] + S[2] - S[3], *loc))
    R = np.array(rows, float)
    n0, n4, F, T = R[:, 0], R[:, 1], R[:, 2], R[:, 3]
    X = np.column_stack([n0, n4, np.ones(len(R))])
    coef, *_ = np.linalg.lstsq(X, F, rcond=None)
    res = F - X @ coef
    print(f"   {len(R)} networks, 5-cliques {n4.min():.0f} to {n4.max():.0f}, 5-cliques per point {(n4 / n0).min():.1f} to {(n4 / n0).max():.1f}")
    print(f"   ln(weight) = {coef[0]:.2f} * points + {coef[1]:.3f} * 5-cliques + {coef[2]:.1f}   (R^2 = {1 - res.var() / F.var():.5f})")
    for lo, hi in ((0, 8), (8, 1e9)):
        m = (n4 / n0 >= lo) & (n4 / n0 < hi)
        if m.sum() > 4:
            c, *_ = np.linalg.lstsq(X[m], F[m], rcond=None)
            print(f"     5-cliques per point in [{lo}, {hi if hi < 1e9 else 'max'}): {c[0]:.2f} * points + {c[1]:.3f} * 5-cliques ({m.sum()} networks)")
    print(f"   level-signed version minus (ln points - ln 5-cliques): worst {np.abs(T - (np.log(n0) - np.log(n4))).max():.1e}  -> no shape information")
    X2 = np.column_stack([X, R[:, 4:7]])
    c2, *_ = np.linalg.lstsq(X2, F, rcond=None)
    res2 = F - X2 @ c2
    print(f"   remainder after the straight-line fit: rms {res.std():.2f}; after adding three local sums (ln of relations per point,")
    print(f"   triangles per relation, 4-cliques per triangle): rms {res2.std():.2f}, coefficients {c2[3]:.2f}, {c2[4]:.2f}, {c2[5]:.2f}")
    if holdout:  # fit on half the networks, test on the other half
        tr = np.arange(len(R)) % 2 == 0
        for name, Z in (("straight line", X), ("with local sums", X2)):
            c, *_ = np.linalg.lstsq(Z[tr], F[tr], rcond=None)
            print(f"   held-out rms, {name}: {(F[~tr] - Z[~tr] @ c).std():.2f}  (coefficients {np.round(c, 2)})")
    return coef


if __name__ == "__main__":
    check_supertrace()
    check_equivariant()
    check_gauge()
    if "big" in sys.argv:
        check_induced(targets=(200, 350, 500, 650, 800, 950), qs=(0.02, 0.05, 0.1, 0.2, 0.3, 0.45, 0.6, 0.8, 1.0), holdout=True)
    else:
        check_induced()
