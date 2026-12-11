"""RCD_SPEC section 35: the one number of G (34.3), as an exact calculation on the regular flat history. No sampling.
Run: python3 flat_moves.py [L]
Network: the regular 4D grid cut into 5-cliques (Kuhn), periodic with L points per direction.
G = -3 ln det' L0 + ln det' L2 - 3 ln det' L4 (34.1; L_k = D^2 on k-cliques; det' = product of non-zero eigenvalues).
For each kind of rewrite available on the grid (classified up to translations, coordinate permutations and reflection),
compute exactly the change of G, of N0 (points), N4 (5-cliques) and L = sum over points of ln q (q = 5-cliques at the
point). Then solve dG = kappa*dN0 + beta*dL + nu*dN4. 3->3 flips have dN0 = dN4 = 0, so each gives beta directly;
agreement between them tests the local form. R = beta / (kappa - nu) does not depend on the unit of D.
"""
import itertools, math, sys
import numpy as np
from scipy.sparse import coo_matrix, identity
from scipy.sparse.linalg import splu

comb = itertools.combinations
FS = frozenset
EPS = 1e-7
ZERO_MODES = {0: 1, 2: 6, 4: 1}  # Betti numbers of the 4-torus at levels 0, 2, 4


def grid(L):
    idx = lambda x: int(np.ravel_multi_index(tuple(np.mod(x, L)), (L,) * 4))
    tops = set()
    for x in itertools.product(range(L), repeat=4):
        for perm in itertools.permutations(range(4)):
            v, chain = np.array(x), [idx(x)]
            for k in perm:
                v = v + np.eye(4, dtype=int)[k]
                chain.append(idx(v))
            tops.add(FS(chain))
    coords = {idx(x): np.array(x) for x in itertools.product(range(L), repeat=4)}
    return tops, coords


def levels(tops):
    lv = [set() for _ in range(5)]
    for t in tops:
        for k in range(5):
            lv[k].update(FS(c) for c in comb(t, k + 1))
    return [sorted(tuple(sorted(c)) for c in l) for l in lv]


def cob(lo, hi):
    idx = {c: i for i, c in enumerate(lo)}
    r, c, v = [], [], []
    for j, s in enumerate(hi):
        for i in range(len(s)):
            r.append(j); c.append(idx[s[:i] + s[i + 1:]]); v.append((-1) ** i)
    return coo_matrix((v, (r, c)), shape=(len(hi), len(lo))).tocsc()


def logdet_prime(M, b):
    lu = splu((M + EPS * identity(M.shape[0], format="csc")).tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0)
    return np.log(np.abs(lu.U.diagonal())).sum() + np.log(np.abs(lu.L.diagonal())).sum() - b * math.log(EPS)


def G_of(tops):
    lv = levels(tops)
    d = [cob(lv[k], lv[k + 1]) for k in range(4)]
    L0 = d[0].T @ d[0]
    L2 = d[1] @ d[1].T + d[2].T @ d[2]
    L4 = d[3] @ d[3].T
    q = {}
    for t in tops:
        for v in t:
            q[v] = q.get(v, 0) + 1
    return (-3 * logdet_prime(L0, 1) + logdet_prime(L2, 6) - 3 * logdet_prime(L4, 1),
            len(lv[0]), len(tops), sum(math.log(x) for x in q.values()), len(lv[2]))


def move(tops, sig, newv):
    """Bistellar move on the face sig; returns the new set of 5-cliques, or None if not allowed."""
    star = [t for t in tops if sig <= t]
    k = len(sig) - 1
    if len(star) != 5 - k:
        return None
    if k == 4:
        tau = FS([newv])
    else:
        tau = FS(set().union(*star) - sig)
        if len(tau) != 5 - k or any(tau <= t for t in tops):
            return None
    out = set(tops) - set(star)
    out.update((sig - {v}) | tau for v in sig)
    return out


def canon(face, coords, L):
    """Class of a face up to translation, coordinate permutation and reflection."""
    pts = [coords[v] for v in face]
    best = None
    for perm in itertools.permutations(range(4)):
        for sgn in (1, -1):
            P = [sgn * p[list(perm)] for p in pts]
            for o in P:  # translate each point to the origin, wrap to (-L/2, L/2]
                Q = tuple(sorted(tuple(int(((c + L // 2) % L) - L // 2) for c in (p - o)) for p in P))
                best = Q if best is None or Q < best else best
    return best


if __name__ == "__main__" and "second" not in sys.argv:
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    tops, coords = grid(L)
    lv = levels(tops)
    print(f"grid L = {L}: cliques by level {[len(l) for l in lv]}")
    G0, n0, n4, l0, n2 = G_of(tops)
    origin = 0
    classes = {}
    for k in (4, 3, 2, 1, 0):  # faces through the origin, by size
        for f in lv[k]:
            if origin in f:
                c = canon(f, coords, L)
                classes.setdefault((k, c), FS(f))
    rows = []
    for (k, c), f in sorted(classes.items(), key=lambda x: -x[0][0]):
        new = move(tops, f, max(coords) + 1)
        if new is None:
            continue
        G1, m0, m4, l1, m2 = G_of(new)
        assert m2 - n2 == 2 * (m0 - n0) + 2 * (m4 - n4)
        rows.append((5 - k, k + 1, m0 - n0, m4 - n4, l1 - l0, G1 - G0))
        print(f"  {5 - k}->{k + 1} on a {len(f)}-clique: dN0 {m0 - n0:+d}  dN4 {m4 - n4:+d}  dL {l1 - l0:+.4f}  dG {G1 - G0:+.4f}", flush=True)
    R = np.array([r[2:] for r in rows], float)
    flips33 = R[(R[:, 0] == 0) & (R[:, 1] == 0)]
    if len(flips33):
        b = flips33[:, 3] / flips33[:, 2]
        print(f"3->3 flips: beta = dG/dL = {np.round(b, 3)}")
    co, res, *_ = np.linalg.lstsq(R[:, :3], R[:, 3], rcond=None)
    fit = R[:, :3] @ co
    print(f"least squares over all {len(R)} kinds: kappa {co[0]:.3f}, beta {co[1]:.3f}, nu {co[2]:.3f}; worst misfit {np.abs(fit - R[:, 3]).max():.3f}")
    print(f"R = beta / (kappa - nu) = {co[1] / (co[0] - co[2]):.3f}")


def sum_lnq(tops):
    q = {}
    for t in tops:
        for v in t:
            q[v] = q.get(v, 0) + 1
    return sum(math.log(x) for x in q.values())


def second_stage(L=4):
    """The grid alone gives only two independent equations (1->5 and 2->4) for three unknowns. One rewrite away from
    the grid, 3->3 flips (dN0 = dN4 = 0) and further moves open up; their exact changes give the missing equations.
    Rewrites with the same (dN0, dN4, dL) are computed once."""
    tops, coords = grid(L)
    lv = levels(tops)
    newv = max(coords) + 1
    starts = []
    for k in (3, 4):
        for f in lv[k]:
            if 0 in f:
                new = move(tops, FS(f), newv)
                if new is not None:
                    starts.append((k, new, FS(f)))
                    break
    rows = []
    for k, state, f in starts:
        Gs, s0, s4, ls, s2 = G_of(state)
        near = set(f) | ({newv} if k == 4 else set())
        lvs = levels(state)
        seen = set()
        for kk in (2, 3, 4):
            for g in lvs[kk]:
                g = FS(g)
                if not (g & near):
                    continue
                new = move(state, g, newv + 1)
                if new is None:
                    continue
                pre = (len({v for t in new for v in t}) - s0, len(new) - s4, round(sum_lnq(new) - ls, 5))
                if pre in seen or (kk == 3 and pre[2] == 0):
                    continue
                seen.add(pre)
                G1, m0, m4, l1, m2 = G_of(new)
                key = (m0 - s0, m4 - s4, l1 - ls, G1 - Gs)
                rows.append(key)
                print(f"  after a {5 - k}->{k + 1}: {5 - kk}->{kk + 1}: dN0 {key[0]:+d} dN4 {key[1]:+d} dL {key[2]:+.5f} dG {key[3]:+.5f}", flush=True)
    return rows


if __name__ == "__main__" and "second" in sys.argv:
    L = 4
    base = []
    tops, coords = grid(L)
    G0, n0, n4, l0, n2 = G_of(tops)
    for k, f in ((4, None), (3, None)):
        for g in levels(tops)[k]:
            if 0 in g:
                new = move(tops, FS(g), max(coords) + 1)
                if new is not None:
                    G1, m0, m4, l1, _ = G_of(new)
                    base.append((m0 - n0, m4 - n4, l1 - l0, G1 - G0))
                    break
    rows = base + second_stage(L)
    R = np.array(rows, float)
    X = R[:, [0, 2, 1]]  # dN0, dL, dN4
    co, *_ = np.linalg.lstsq(X, R[:, 3], rcond=None)
    print(f"\n{len(R)} rewrites; rank of the equations {np.linalg.matrix_rank(X, tol=1e-6)}")
    print(f"kappa {co[0]:.3f}, beta {co[1]:.3f}, nu {co[2]:.3f}; misfit: worst {np.abs(X @ co - R[:, 3]).max():.3f}, rms {np.std(X @ co - R[:, 3]):.3f}")
    flips = R[(R[:, 0] == 0) & (R[:, 1] == 0) & (np.abs(R[:, 2]) > 1e-9)]
    if len(flips):
        print(f"3->3 flips alone, beta = dG/dL: {np.round(flips[:, 3] / flips[:, 2], 3)}")
    print(f"R = beta / (kappa - nu) = {co[1] / (co[0] - co[2]):.3f}")
