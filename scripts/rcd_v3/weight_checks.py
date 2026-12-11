"""Check for RCD_SPEC section 20.2: which inner product on a 5-clique's sub-cliques gives all 16 light components one speed.
Run: python3 weight_checks.py
Regular flat history as in wall_checks.py. Three inner products on the states of a 5-clique:
  unit      every sub-clique is a unit vector, different sub-cliques orthogonal (what D with entries 0, +-1 assumes)
  spread    each sub-clique's state is spread linearly over the 5-clique (Whitney 1957), all 5-cliques taken as regular
            (every relation the same length). Pure numbers, no geometry put in.
  spread-g  the same, using the actual shape of each 5-clique in the grid (the standard finite-element construction).
For each: E^2 of the 16 light components at small momentum q, for several directions.
`python3 weight_checks.py wall` (several minutes): the wall of wall_checks.py with the two spread inner products.
The two walls sit L/2 moments apart on a ring; the speeds still move with L (L = 12: up to 40% off, L = 16: up to 13%).
"""
import itertools, math
import numpy as np
from scipy.linalg import eigh
from wall_checks import CL, IDX, LEV, FACES, TOP

comb = itertools.combinations
n = len(CL)


def whitney_gram(Gg):
    """Gram matrices of the linearly spread states of a 5-clique, from the 5x5 Gram matrix of its barycentric gradients."""
    out = {}
    for k in range(5):
        fs = list(comb(range(5), k + 1))
        M = np.zeros((len(fs), len(fs)))
        for a, A in enumerate(fs):
            for b, B in enumerate(fs):
                tot = 0.0
                for j in range(k + 1):
                    for jj in range(k + 1):
                        Ar, Br = A[:j] + A[j + 1:], B[:jj] + B[jj + 1:]
                        det = np.linalg.det(Gg[np.ix_(Ar, Br)]) if k else 1.0
                        tot += (-1) ** (j + jj) * (1 + (A[j] == B[jj])) / 30.0 * det
                M[a, b] = math.factorial(k) ** 2 * tot
        out[k] = (fs, M)
    return out


def mass(p, mode):
    """Assembled inner product on the 150 clique types at momentum p."""
    M = np.zeros((n, n), complex)
    if mode == "unit":
        return np.eye(n, dtype=complex)
    reg = whitney_gram(0.4 * (5 * np.eye(5) - np.ones((5, 5))))
    for ch in CL:
        if len(ch) != 4:
            continue
        verts = np.array([(0, 0, 0, 0)] + list(ch))
        if mode == "spread-g":
            E = (verts[1:] - verts[0]).astype(float)  # rows: edge vectors from point 0
            g = np.linalg.inv(E)  # columns: gradients of lambda_1..4
            grads = np.vstack([-g.sum(1), g.T])
            W = whitney_gram(grads @ grads.T)
        else:
            W = reg
        for k in range(5):
            fs, G = W[k]
            loc = []
            for A in fs:
                base = verts[A[0]]
                loc.append((IDX[tuple(tuple(verts[i] - base) for i in A[1:])], base))
            for a, (ia, sa) in enumerate(loc):
                for b, (ib, sb) in enumerate(loc):
                    M[ia, ib] += G[a, b] * np.exp(1j * (p @ (sb - sa)))
    return M


def cob(p):
    d = np.zeros((n, n), complex)
    for j in range(n):
        for f, sg, sh in FACES[j]:
            d[j, f] += sg * np.exp(1j * (p @ sh))
    return d


def light(q, mode, eps=1e-3):
    p = eps * q
    M, d = mass(p, mode), cob(p)
    A = M @ d
    A = A + A.conj().T
    e, v = eigh(A, M)
    low = np.argsort(np.abs(e))[:17]
    rows = []
    for i in low[:16]:
        w = np.real(np.conj(v[:, i]) * (M @ v[:, i]))
        lv = next(k for k in range(4) if w[LEV == k].sum() > 0.25)
        rows.append((lv, (e[i] / eps) ** 2))
    return rows, abs(e[low[16]])


def slab_spread(p, L, mode, m=1.0, partly=0.0):
    """wall_checks.slab with the inner product `mode`. Returns (A, M) for the problem A u = E M u.
    Mass term: m * s * (level sign), made self-adjoint for M."""
    M = np.zeros((n * L, n * L), complex)
    d = np.zeros((n * L, n * L), complex)
    S = np.zeros(n * L)
    reg = whitney_gram(0.4 * (5 * np.eye(5) - np.ones((5, 5))))
    tops = []
    for ch in CL:
        if len(ch) != 4:
            continue
        verts = np.array([(0, 0, 0, 0)] + list(ch))
        if mode == "spread-g":
            g = np.linalg.inv((verts[1:] - verts[0]).astype(float))
            grads = np.vstack([-g.sum(1), g.T])
            W = whitney_gram(grads @ grads.T)
        else:
            W = reg
        for k in range(5):
            fs, G = W[k]
            loc = []
            for A in fs:
                base = verts[A[0]]
                loc.append((IDX[tuple(tuple(verts[i] - base) for i in A[1:])], base))
            tops.append((loc, G))
    for t in range(L):
        for j in range(n):
            a = n * t + j
            first, last = t % L < L // 2, (t + TOP[j]) % L < L // 2
            S[a] = (1.0 if first and last else -1.0 if not first and not last else partly) * (-1.0) ** LEV[j]
            for f, sg, sh in FACES[j]:
                d[a, n * ((t + sh.sum()) % L) + f] += sg * np.exp(1j * (p @ sh[:3]))
        if mode == "unit":
            continue
        for loc, G in tops:
            for a, (ia, sa) in enumerate(loc):
                ra = n * ((t + sa.sum()) % L) + ia
                for b, (ib, sb) in enumerate(loc):
                    M[ra, n * ((t + sb.sum()) % L) + ib] += G[a, b] * np.exp(1j * (p @ (sb - sa)[:3]))
    if mode == "unit":
        M = np.eye(n * L, dtype=complex)
    A = M @ d
    A = A + A.conj().T + 0.5 * m * (M * S[None, :] + S[:, None] * M)
    return A, M


def wall_spread(mode, L=16, m=1.0, partly=0.0):
    A, M = slab_spread(np.zeros(3), L, mode, m, partly)
    e, v = eigh(A, M)
    order = np.argsort(np.abs(e))
    cnt = int(np.argmax(np.diff(np.abs(e[order][:60]))) + 1)
    V = v[:, order[:cnt]]
    tt = np.repeat(np.arange(L), n) + np.tile(TOP, L) / 2.0
    z = V.conj().T @ (np.exp(2j * np.pi * tt / L)[:, None] * (M @ V))
    ph, u = np.linalg.eig(z)
    pos = (np.angle(ph) % (2 * np.pi)) * L / (2 * np.pi)
    present = np.abs(pos - L / 2) < L / 4
    B = V @ u[:, present]
    out = {"count": cnt, "rest": float(np.abs(e[order[:cnt]]).max()), "next": float(np.abs(e[order[cnt]])), "present": int(present.sum()), "moving": []}
    for q in (np.array([1.0, 0, 0]), np.array([0.3, -0.7, 0.5]), np.array([1.0, 1.0, 1.0])):
        k = 0.05
        Ak, Mk = slab_spread(k * q, L, mode, m, partly)
        ek, vk = eigh(Ak, Mk)
        near = [i for i in np.argsort(np.abs(ek))[:40] if np.linalg.norm(B.conj().T @ (Mk @ vk[:, i])) ** 2 > 0.5]
        out["moving"].append((q, np.sort(ek[near]) / k, np.sqrt(q @ q - q.sum() ** 2 / 4)))
    return out


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == "wall":
        for mode in ("spread-g", "spread"):
            r = wall_spread(mode)
            print("wall, inner product %s, partly actualized cliques carry no sign, m = 1: %d bound states (largest rest energy %.1e, next state %.3f), %d at the present"
                  % (mode, r["count"], r["rest"], r["next"], r["present"]))
            for q, sp, ref in r["moving"]:
                a = np.abs(sp)
                print("   motion along", q, ": |energy / momentum| from %.4f to %.4f (%d states found)" % (a.min(), a.max(), len(a))
                      + ("; exact spin-1/2 in the grid's own metric would give %.4f" % ref if mode == "spread-g" else ""))
        sys.exit()
    qs = [np.array([1.0, 0, 0, 0]), np.array([1.0, -1, 0, 0]), np.array([1.0, 1, 1, 1]), np.array([0.3, -0.7, 0.2, 0.5])]
    for mode in ("unit", "spread-g", "spread"):
        print(mode)
        for q in qs:
            rows, nxt = light(q, mode)
            by = {}
            for lv, x in rows:
                by.setdefault(lv, []).append(x)
            allx = np.array([x for _, x in rows])
            print("   q =", q, " E^2 by lower level:", {k: "%d x %.4f" % (len(x), np.mean(x)) + ("" if np.ptp(x) < 1e-6 * max(1, np.mean(x)) else " (spread %.3f)" % np.ptp(x)) for k, x in sorted(by.items())},
                  " largest/smallest %.4f" % (allx.max() / allx.min()), " q.q = %.2f, g = %.2f" % (q @ q, 0.5 * (q @ q + q.sum() ** 2)))
