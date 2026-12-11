"""Checks for RCD_SPEC section 14: symmetries of the field on 4D forms. Run: python3 symmetry_checks.py
Forms on R^4 = 16 components (subsets of 4 directions). c_mu = wedge - contraction (the large-scale form of D is p_mu c_mu).
"""
import itertools
import numpy as np

subsets = [frozenset(s) for k in range(5) for s in itertools.combinations(range(4), k)]
idx = {s: i for i, s in enumerate(subsets)}


def ext(mu):
    E = np.zeros((16, 16))
    for s in subsets:
        if mu not in s:
            E[idx[s | {mu}], idx[s]] = (-1) ** sum(1 for x in s if x < mu)
    return E


c = [ext(m) - ext(m).T for m in range(4)]
gam = np.diag([(-1.0) ** len(s) for s in subsets])  # level sign
for a in range(4):
    for b in range(4):
        assert np.allclose(c[a] @ c[b] + c[b] @ c[a], -2 * (a == b) * np.eye(16))
    assert np.allclose(gam @ c[a], -c[a] @ gam)


def commutant(mats, basis):
    """Dimension and basis of the span of `basis` elements commuting with all mats."""
    B = np.array([b.ravel() for b in basis]).T
    rows = [np.array([(m @ b - b @ m).ravel() for b in basis]).T for m in mats]
    A = np.vstack(rows)
    u, s, vt = np.linalg.svd(A)
    null = vt[(s > 1e-9).sum():] if A.shape[0] >= A.shape[1] else vt[np.linalg.matrix_rank(A):]
    return [(B @ v).reshape(16, 16) for v in null]


E = lambda i, j: np.eye(16)[:, [i]] @ np.eye(16)[[j], :]
antisym = [E(i, j) - E(j, i) for i in range(16) for j in range(i)]
herm = antisym + [E(i, j) + E(j, i) for i in range(16) for j in range(i)] + [E(i, i) for i in range(16)]  # real dims of u(16): antisym + i*sym

real_all = commutant(c, antisym)
real_gam = commutant(c + [gam], antisym)
# complex: anti-Hermitian X = A + iS, A antisymmetric, S symmetric; c real so A and S commute separately
sym = [E(i, j) + E(j, i) for i in range(16) for j in range(i)] + [E(i, i) for i in range(16)]
cx_all = len(commutant(c, antisym)) + len(commutant(c, sym))
cx_gam = len(commutant(c + [gam], antisym)) + len(commutant(c + [gam], sym))
print("symmetry generators commuting with D's large-scale form:")
print("  real field: %d (sp(2) = 10); keeping the level sign: %d (su(2)+su(2) = 6)" % (len(real_all), len(real_gam)))
print("  complex field: %d (u(4) = 16); keeping the level sign: %d (u(2)+u(2) = 8)" % (cx_all, cx_gam))

# chirality lock: spin handedness G5 = c1 c2 c3 c4. On even levels, the two su(2)'s act on opposite handedness.
G5 = c[0] @ c[1] @ c[2] @ c[3]
assert np.allclose(G5 @ G5, np.eye(16)) and np.allclose(G5 @ gam, gam @ G5)
Pe = (np.eye(16) + gam) / 2
gens = real_gam
# Casimir-like: sum of squares of generators is a symmetric matrix commuting with everything; split by ideals
K = np.array([[np.trace(a @ b.T) for b in gens] for a in gens])
# find the two ideals: generators supported on G5*gam = +1 or -1 (taste handedness = spin handedness * level sign)
T5 = G5 @ gam
out = []
for sgn in (1, -1):
    P = (np.eye(16) + sgn * T5) / 2
    sub = [g for g in commutant(c + [gam], antisym)]
    # project generators: g P is again a generator if P is central in the commutant
    proj = [g @ P for g in sub]
    r = np.linalg.matrix_rank(np.array([p.ravel() for p in proj]), tol=1e-9)
    # on even levels, where does this ideal act? measure its action on left- and right-handed parts
    act = [sum(np.abs(p @ Pe @ (np.eye(16) + h * G5) / 2).sum() for p in proj) for h in (1, -1)]
    out.append((sgn, r, act))
    print("  ideal %+d: %d generators; action on even levels: handedness +1 part %.1f, handedness -1 part %.1f" % (sgn, r, act[0], act[1]))
assert all(r == 3 for _, r, _ in out)
assert (out[0][2][0] < 1e-9) != (out[0][2][1] < 1e-9) and (out[1][2][0] < 1e-9) != (out[1][2][1] < 1e-9)
assert (out[0][2][0] < 1e-9) != (out[1][2][0] < 1e-9)
print("  => on even levels one su(2) acts only on one handedness and the other su(2) only on the other: (2,1)_L + (1,2)_R")

# local basis change: n numbers per entity, relation blocks become unitary matrices; weight unchanged
rng = np.random.default_rng(1)
N, n = 9, 4
A = np.triu((rng.random((N, N)) < 0.5).astype(float), 1)


def ru():
    q, r = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
    return q * (np.diag(r) / abs(np.diag(r)))


links = {(i, j): ru() for i in range(N) for j in range(N) if A[i, j]}
def build(links):
    D = np.zeros((N * n, N * n), complex)
    for (i, j), U in links.items():
        D[i * n:(i + 1) * n, j * n:(j + 1) * n] = U
        D[j * n:(j + 1) * n, i * n:(i + 1) * n] = U.conj().T
    return D
g = [ru() for _ in range(N)]
links2 = {(i, j): g[i] @ U @ g[j].conj().T for (i, j), U in links.items()}
s1, s2 = np.linalg.eigvalsh(build(links)), np.linalg.eigvalsh(build(links2))
print("separate basis change at every entity (n = 4): spectrum change %.1e; relation blocks stay unitary" % np.abs(s1 - s2).max())

# ---- section 15 checks
# (a) D = P (sum over points of add-point + remove-point) P, P = projector on cliques
print("section 15:")
Np = 8
adj = np.triu(rng.random((Np, Np)) < 0.55, 1)
adj = adj | adj.T
allsets = [frozenset(s) for k in range(Np + 1) for s in itertools.combinations(range(Np), k)]
pos = {s: i for i, s in enumerate(allsets)}
Gam = np.zeros((len(allsets),) * 2)
for s in allsets:
    for v in range(Np):
        if v not in s:
            sg = (-1) ** sum(1 for x in s if x < v)
            Gam[pos[s | {v}], pos[s]] = sg  # add point v
            Gam[pos[s], pos[s | {v}]] = sg  # remove point v
assert np.allclose(Gam @ Gam, Np * np.eye(len(allsets)))  # on all sets: spectrum is just +-sqrt(N), no shape
cl = [s for s in allsets if len(s) >= 1 and all(adj[a, b] for a, b in itertools.combinations(sorted(s), 2))]
ci = [pos[s] for s in cl]
Dn = Gam[np.ix_(ci, ci)]
# independent construction: coboundary d[tau, sigma] = sign if sigma is a face of tau
loc = {s: i for i, s in enumerate(cl)}
d = np.zeros((len(cl),) * 2)
for t in cl:
    st = sorted(t)
    for i, v in enumerate(st):
        f = t - {v}
        if f in loc:
            d[loc[t], loc[f]] = (-1) ** i
print("  D = P(add + remove)P equals d + d*: max difference %.1e on a random network with %d cliques" % (np.abs(Dn - (d + d.T)).max(), len(cl)))
assert np.allclose(Dn, d + d.T)

# (b) the internal su(2)'s change the level by 0 or +-2 (they mix levels)
deg = np.array([len(s) for s in subsets])
mx = set()
for g in commutant(c + [gam], antisym):
    for i, j in zip(*np.nonzero(np.abs(g) > 1e-9)):
        mx.add(int(abs(deg[i] - deg[j])))
print("  internal su(2) generators connect levels differing by:", sorted(mx))

# (c) half-field weight on a ring with symmetry element e^{i phi} around it: complex; full field: its square modulus
for phi in (0.0, 1.0, 2.5):
    n_ = 6
    M = np.zeros((n_, n_), complex)  # relations x points
    for e in range(n_):
        M[e, e], M[e, (e + 1) % n_] = -1, 1
    M[n_ - 1, 0] *= np.exp(1j * phi)
    w = np.linalg.det(M)
    print("  ring, loop element e^{i %.1f}: half-field weight %.3f%+.3fi (formula 1 - e^{i phi}), full-field weight %.3f" % (phi, w.real, w.imag, abs(w) ** 2))

# (d) 3D loop coefficient: integral_0^1 sqrt(x(1-x)) dx = pi/8  ->  weight of N two-component fields = exp(-(N/32) sum |B|^2/|p|)
xs = (np.arange(200000) + 0.5) / 200000
print("  3D loop integral %.6f (pi/8 = %.6f); strength alpha = 8/(pi N): N = 16 gives 1/alpha = %.1f; 1/alpha = 137 needs N = %.0f" % (np.sqrt(xs * (1 - xs)).mean(), np.pi / 8, np.pi * 16 / 8, 137 * 8 / np.pi))

# ---- section 16: cliques inside one 5-clique whose points are split 3 + 2 (two neighbouring moments)
# symmetry = basis changes among points of the same moment: S(U(3) x U(2)). A clique with a of the 3 points and b of the 2
# is in (Lambda^a C^3, Lambda^b C^2) with hypercharge Y = b/2 - a/3.
from fractions import Fraction as Fr
from collections import Counter
print("section 16:")
dim3, dim2 = {0: "1", 1: "3", 2: "3bar", 3: "1"}, {0: "1", 1: "2", 2: "1"}
got = Counter()
for a in range(4):
    for b in range(3):
        if (a + b) % 2 == 0:  # even number of points
            got[(dim3[a], dim2[b], Fr(b, 2) - Fr(a, 3))] += 1
# one generation as left-handed fields: Q, u^c, d^c, L, e^c, nu^c
sm = Counter({("3", "2", Fr(1, 6)): 1, ("3bar", "1", Fr(-2, 3)): 1, ("3bar", "1", Fr(1, 3)): 1,
              ("1", "2", Fr(-1, 2)): 1, ("1", "1", Fr(1)): 1, ("1", "1", Fr(0)): 1})
print("  even cliques of a 3+2 five-clique:", sorted((r3, r2, str(y)) for r3, r2, y in got))
print("  equals one Standard Model generation (with right-handed neutrino):", got == sm)
assert got == sm
tot = 0
for a in range(4):
    for b in range(3):
        # electric charge = T3 + Y; states: choose which of the 2 points -> T3
        from math import comb as C
        t3s = {0: [0], 1: [Fr(1, 2), Fr(-1, 2)], 2: [0]}[b]
        for t3 in t3s:
            tot += C(3, a) * (t3 + Fr(b, 2) - Fr(a, 3)) ** 2
print("  sum of charge^2 over all 32 cliques of one 5-clique:", tot, " x 5-cliques per point (9 to 12 in the 12.8 runs) =", float(tot) * 9, "to", float(tot) * 12)

# ---- section 17: rewrites of d-dimensional space involve d + 2 points, split k + (d + 2 - k)
print("section 17:")
for dd in (2, 3, 4):
    print("  space dimension %d: %d points per rewrite, splits %s" % (dd, dd + 2, sorted({tuple(sorted((k, dd + 2 - k), reverse=True)) for k in range(1, dd + 2)}, reverse=True)))
# electric charge is additive over points: triangle points -1/3 each, one apex +1, other apex 0
ok = True
for S in itertools.product((0, 1), repeat=5):  # first three = triangle points, last two = apex points d, e
    a, b = sum(S[:3]), sum(S[3:])
    t3 = Fr(S[3] - S[4], 2)
    ok &= (t3 + Fr(b, 2) - Fr(a, 3)) == S[3] - Fr(a, 3)
print("  charge of a clique = (apex d present) - (triangle points)/3 for all 32:", ok)
assert ok
print("  with one more two-state mode: 2^6 = 64 = 2 spin states x (16 + 16bar)")
