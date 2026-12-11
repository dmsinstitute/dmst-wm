"""Checks for RCD_SPEC section 21: with a strong wall, the field of the 4D history lives on the present 3D network only.
Run: python3 present_checks.py   (a few minutes)
History and operator as in wall_checks.py: D + m * s * (level sign) on the regular flat history, ring of L moments.
Two ways to say which cliques carry no sign (s = 0):
  rewrites  s = +1 if every 5-clique (rewrite) containing the clique has fired, -1 if none has, 0 if some have.
            The s = 0 cliques are exactly the cliques of the present 3D network.
  points    20.2's second rule: s = +1 if all its points are actualized, -1 if none, 0 if some.
            The s = 0 cliques are the cliques that cross the present.
1. The s = 0 cliques at the present: counts by level, and the zero-cost states of D restricted to them (D0).
2. Full operator against D0 as m grows; first correction D0 - B+* (level sign / m+) B+ + B-* (level sign / m-) B-,
   B+- = the part of D joining s = 0 cliques to fired / unfired ones. For the rewrites rule that correction is
   (level sign) * (past points completing the clique / m+  -  future points completing it / m-).
3. The present network's own field: speeds of its 8 light components for three inner products (as weight_checks.py, in 3D).
"""
import itertools, math
import numpy as np
from scipy.linalg import eigh
from wall_checks import CL, IDX, LEV, TOP, FACES

comb = itertools.combinations
n = len(CL)


def ring(p, L):
    """The 'add a point' half of D on a ring of L moments, momentum p along the wall (wall_checks.slab without the wall)."""
    d = np.zeros((n * L, n * L), complex)
    for t in range(L):
        for j in range(n):
            for f, sg, sh in FACES[j]:
                d[n * t + j, n * ((t + sh.sum()) % L) + f] += sg * np.exp(1j * (p @ sh[:3]))
    return d


def signs(L, rule):
    """s for every clique, and which wall an s = 0 clique belongs to (1 = the present, 2 = the beginning)."""
    fired = lambda T: T % L < L // 2
    s, wall = np.zeros(n * L), np.zeros(n * L, int)
    for t in range(L):
        for j in range(n):
            if rule == "rewrites":  # moments of the cells whose 5-cliques contain this clique
                st = [fired(T) for T in range(t + TOP[j] - 4, t + 1)]
            else:  # its own first and last point
                st = [fired(t), fired(t + TOP[j])]
            a = n * t + j
            s[a] = 1.0 if all(st) else -1.0 if not any(st) else 0.0
            if s[a] == 0:
                wall[a] = 1 if st[0] else 2
    return s, wall


def parts(p, L, rule, mp, mm):
    d = ring(p, L)
    D = d + d.conj().T
    s, wall = signs(L, rule)
    gam = np.tile((-1.0) ** LEV, L)
    H = D + np.diag(np.where(s > 0, mp, mm) * s * gam)
    return D, H, s, wall, gam


def first_order(D, s, gam, Z, mp, mm):
    Bp, Bm = D[np.ix_(s > 0, Z)], D[np.ix_(s < 0, Z)]
    Xp = Bp.conj().T @ (gam[s > 0][:, None] * Bp)
    Xm = Bm.conj().T @ (gam[s < 0][:, None] * Bm)
    return D[np.ix_(Z, Z)] - Xp / mp + Xm / mm, Xp, Xm


def whitney_gram(Gg):
    """Gram matrices of the linearly spread states of a clique, from the Gram matrix of its barycentric gradients.
    Any number of points N (weight_checks.whitney_gram is the case N = 5). Volume left out."""
    N = len(Gg)
    out = {}
    for k in range(N):
        fs = list(comb(range(N), k + 1))
        M = np.zeros((len(fs), len(fs)))
        for a, A in enumerate(fs):
            for b, B in enumerate(fs):
                tot = 0.0
                for j in range(k + 1):
                    for jj in range(k + 1):
                        Ar, Br = A[:j] + A[j + 1:], B[:jj] + B[jj + 1:]
                        det = np.linalg.det(Gg[np.ix_(Ar, Br)]) if k else 1.0
                        tot += (-1) ** (j + jj) * (1 + (A[j] == B[jj])) / (N * (N + 1)) * det
                M[a, b] = math.factorial(k) ** 2 * tot
        out[k] = (fs, M)
    return out


def present_mass(p, L, Z, mode):
    """Inner product on the cliques of the present network (rewrites rule), assembled over its 4-cliques."""
    if mode == "unit":
        return np.eye(len(Z), dtype=complex)
    pos = {a: i for i, a in enumerate(Z)}
    M = np.zeros((len(Z), len(Z)), complex)
    reg = whitney_gram(0.5 * (4 * np.eye(4) - np.ones((4, 4))))
    for a in Z:
        t, j = divmod(a, n)
        if LEV[j] != 3:
            continue
        verts = np.array([(0, 0, 0, 0)] + list(CL[j]))
        if mode == "spread-g":  # shape of the 4-clique seen along the direction of the history
            E = (verts[1:] - verts[0]).astype(float)
            Gi = np.linalg.inv(E @ E.T - np.outer(E.sum(1), E.sum(1)) / 4)
            Gg = np.zeros((4, 4))
            Gg[1:, 1:], Gg[0, 1:], Gg[1:, 0], Gg[0, 0] = Gi, -Gi.sum(0), -Gi.sum(1), Gi.sum()
            W = whitney_gram(Gg)
        else:
            W = reg
        for k in range(4):
            fs, G = W[k]
            loc = []
            for A in fs:
                base = verts[A[0]]
                loc.append((pos[n * ((t + base.sum()) % L) + IDX[tuple(tuple(verts[i] - base) for i in A[1:])]], base))
            for x, (ia, sa) in enumerate(loc):
                for y, (ib, sb) in enumerate(loc):
                    M[ia, ib] += G[x, y] * np.exp(1j * (p @ (sb - sa)[:3]))
    return M


if __name__ == "__main__":
    L = 12
    zero3 = np.zeros(3)
    print("1. cliques with no sign at the present, per cell of the wall, and zero-cost states of D restricted to them:")
    for rule in ("rewrites", "points"):
        D, H, s, wall, gam = parts(zero3, L, rule, 1.0, 1.0)
        Z = np.where(wall == 1)[0]
        lev = np.tile(LEV, L)[Z]
        e, v = np.linalg.eigh(D[np.ix_(Z, Z)])
        zm = np.abs(e) < 1e-9
        byl = [int(round((np.abs(v[:, zm]) ** 2)[lev == k].sum())) for k in range(5)]
        print("   rule %-8s: %d cliques, by level %s; zero-cost states: %d, by level %s; next |E| = %.3f"
              % (rule, len(Z), np.bincount(lev, minlength=5), zm.sum(), byl, np.abs(e[~zm]).min()))
    print("2. full operator against D restricted to the no-sign cliques (both walls), ring of %d moments:" % L)
    q = 0.3 * np.array([0.3, -0.7, 0.5])
    for rule in ("rewrites", "points"):
        for mp, mm in ((8, 8), (32, 32), (128, 128), (32, 64), (128, 256)):
            row = []
            for p in (zero3, q):
                D, H, s, wall, gam = parts(p, L, rule, float(mp), float(mm))
                e = np.linalg.eigvalsh(H)
                low = np.sort(e[np.abs(e) < min(mp, mm) / 2])
                e0, e1 = [], []
                for w in (1, 2):
                    Z = np.where(wall == w)[0]
                    H1, Xp, Xm = first_order(D, s, gam, Z, mp, mm)
                    e0.append(np.linalg.eigvalsh(D[np.ix_(Z, Z)]))
                    e1.append(np.linalg.eigvalsh(H1))
                e0, e1 = np.sort(np.concatenate(e0)), np.sort(np.concatenate(e1))
                ok = len(low) == len(e0)
                k = np.argsort(np.abs(low))[:16]  # the 16 lightest: 8 at each wall
                row.append((ok, np.abs(low[k]).max() if p is zero3 else None,
                            np.abs(low - e0).max() if ok else np.nan, np.abs(low - e1).max() if ok else np.nan))
            print("   rule %-8s m+ = %3d, m- = %3d: states below m/2 = number of no-sign cliques: %s; largest rest energy of the 16 lightest %.2e;"
                  " largest difference from D0: %.2e (at rest), %.2e (moving); from D0 + first correction: %.2e, %.2e"
                  % (rule, mp, mm, row[0][0] and row[1][0], row[0][1], row[0][2], row[1][2], row[0][3], row[1][3]))
    D, H, s, wall, gam = parts(zero3, L, "rewrites", 1.0, 1.0)
    Z = np.where(wall == 1)[0]
    H1, Xp, Xm = first_order(D, s, gam, Z, 1.0, 1.0)
    lev, g0 = np.tile(LEV, L)[Z], gam[Z]
    offd = max(np.abs(Xp - np.diag(np.diag(Xp))).max(), np.abs(Xm - np.diag(np.diag(Xm))).max())
    npast, nfut = np.real(-np.diag(Xp) * g0), np.real(-np.diag(Xm) * g0)
    print("   rewrites rule: the first correction is a number on each clique (largest off-diagonal entry %.1e):" % offd)
    print("     past points completing a clique, mean by level:   ", [round(float(npast[lev == k].mean()), 2) for k in range(4)])
    print("     future points completing a clique, mean by level: ", [round(float(nfut[lev == k].mean()), 2) for k in range(4)])
    print("     largest |past - future| on one clique: %d" % int(round(np.abs(npast - nfut).max())))
    print("3. the present network's own field (rewrites rule): E^2 / (momentum^2 seen along the history) of the 8 light components")
    for mode in ("unit", "spread", "spread-g"):
        for qd in (np.array([1.0, 0, 0]), np.array([0.3, -0.7, 0.5]), np.array([1.0, 1.0, 1.0])):
            p = 1e-3 * qd
            d0 = ring(p, L)[np.ix_(Z, Z)]
            M = present_mass(p, L, Z, mode)
            A = M @ d0
            e, v = eigh(A + A.conj().T, M)
            low = np.argsort(np.abs(e))[:9]
            k2 = 1e-6 * (qd @ qd - qd.sum() ** 2 / 4)
            by = {}
            for i in low[:8]:
                w = np.real(np.conj(v[:, i]) * (M @ v[:, i]))
                by.setdefault(next(k for k in range(3) if w[lev == k].sum() > 0.25), []).append(e[i] ** 2 / k2)
            allx = np.concatenate(list(by.values()))
            print("   %-8s along %s: by lower level %s; largest / smallest %.4f; next state |E| = %.2f"
                  % (mode, qd, {k: "%d x %.4f" % (len(x), np.mean(x)) for k, x in sorted(by.items())}, allx.max() / allx.min(), abs(e[low[8]])))
