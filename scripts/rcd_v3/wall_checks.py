"""Checks for RCD_SPEC section 20: the real operator on a regular flat history, with the present as a wall.
Run: python3 wall_checks.py   (about a minute)
History: 4D grid cut into 5-cliques (Kuhn), as in rewrite_checks.py part 2. 150 cliques per cell: 1, 15, 50, 60, 24 by level.
Operator: D = add a point + remove a point, restricted to cliques (15.1). Every entry 0 or +-1.
Wall: D + m * s * (level sign), s = +1 on cliques that are in the actualized history, -1 on those that are not yet.
m = 1 keeps every entry 0 or +-1 (the entity's relation to itself). Two rules for a clique with only some points actualized:
it counts as not actualized (s = -1), or it carries no sign yet (s = 0).
1. Large-scale form, 16 components (forms on R^4): which half sits on the wall, and how handedness is locked to the two internal su(2)'s.
2. Regular flat history, no wall: the 16 massless components and their normalizations by level.
3. Regular flat history with the wall: bound states, gap, where they sit, their energy at rest and in motion.
The same with other inner products on a 5-clique's sub-cliques: weight_checks.py.
"""
import itertools
import numpy as np

# ------------------------------------------------------------------ 1. large-scale form
subsets = [frozenset(s) for k in range(5) for s in itertools.combinations(range(4), k)]
sidx = {s: i for i, s in enumerate(subsets)}


def ext(mu):
    E = np.zeros((16, 16))
    for s in subsets:
        if mu not in s:
            E[sidx[s | {mu}], sidx[s]] = (-1) ** sum(1 for x in s if x < mu)
    return E


c = [ext(m) - ext(m).T for m in range(4)]  # direction 3 = along the history
gam = np.diag([(-1.0) ** len(s) for s in subsets])


def commuting(mats, basis):
    A = np.vstack([np.array([(m @ b - b @ m).ravel() for b in basis]).T for m in mats])
    u, s, vt = np.linalg.svd(A)
    return [sum(v[i] * basis[i] for i in range(len(basis))) for v in vt[(s > 1e-9).sum():]]


def large_scale():
    Em = lambda i, j: np.eye(16)[:, [i]] @ np.eye(16)[[j], :]
    antisym = [Em(i, j) - Em(j, i) for i in range(16) for j in range(i)]
    gens = commuting(c + [gam], antisym)  # the two internal su(2)'s (14.2)
    Q = c[3] @ gam  # wall states at zero cost: Q = -1 on one wall, +1 on the other
    hand = c[0] @ c[1] @ c[2]  # handedness of motion along the wall
    T5 = c[0] @ c[1] @ c[2] @ c[3] @ gam  # which of the two su(2)'s
    assert np.allclose(Q @ Q, np.eye(16)) and np.allclose(Q, Q.T) and np.allclose(hand @ hand, np.eye(16))
    assert all(np.allclose(Q @ m, m @ Q) for m in gens + [hand, T5] + c[:3])  # Q is kept by motion along the wall and by both su(2)'s
    out = []
    for q in (-1, 1):
        P = (np.eye(16) + q * Q) / 2
        row = [int(round(np.trace(P)))]
        for h in (1, -1):
            Ph = P @ (np.eye(16) + h * hand) / 2
            row.append(int(round(np.trace(Ph))))
            for t in (1, -1):
                Pt = (np.eye(16) + t * T5) / 2
                act = sum(np.abs(g @ Pt @ Ph).sum() for g in gens)
                row.append(act > 1e-9)
        out.append(row)
    return out


# ------------------------------------------------------------------ 2, 3. regular flat history
def chains():
    pts = [np.array(v) for v in itertools.product((0, 1), repeat=4) if any(v)]
    res = [()]

    def rec(ch):
        last = np.zeros(4, int) if not ch else np.array(ch[-1])
        for v in pts:
            if (v >= last).all() and (v != last).any():
                res.append(ch + (tuple(v),))
                rec(ch + (tuple(v),))
    rec(())
    return res


CL = chains()  # a clique = (cell origin, increasing offsets); () is a point
IDX = {ch: i for i, ch in enumerate(CL)}
LEV = np.array([len(ch) for ch in CL])
TOP = np.array([sum(ch[-1]) if ch else 0 for ch in CL])  # latest moment among the clique's points, relative to its cell


def faces(ch):
    verts = [(0, 0, 0, 0)] + list(ch)
    out = []
    for i in range(len(verts)):
        rest = verts[:i] + verts[i + 1:]
        if rest:
            base = np.array(rest[0])
            out.append((IDX[tuple(tuple(np.array(v) - base) for v in rest[1:])], (-1) ** i, base))
    return out


FACES = [faces(ch) for ch in CL]


def motif_counts():
    """Number of 5-cliques containing each clique type."""
    n = np.zeros(len(CL))
    for ch in CL:
        if len(ch) == 4:
            verts = [(0, 0, 0, 0)] + list(ch)
            for k in range(1, 6):
                for sub in itertools.combinations(verts, k):
                    base = np.array(sub[0])
                    n[IDX[tuple(tuple(np.array(v) - base) for v in sub[1:])]] += 1
    return n


def bulk(p, w=None):
    d = np.zeros((len(CL), len(CL)), complex)
    for j in range(len(CL)):
        for f, sg, sh in FACES[j]:
            d[j, f] += sg * np.exp(1j * (p @ sh)) * (1.0 if w is None else np.sqrt(w[j] / w[f]))
    return d + d.conj().T


def sector_norms(w=None):
    """E^2 / g for the 16 light components, g = (q.q + (sum q)^2)/2, grouped by the pair of levels they live on."""
    q = np.array([0.3, -0.7, 0.2, 0.5])
    g = 0.5 * (q @ q + q.sum() ** 2)
    e, v = np.linalg.eigh(bulk(1e-4 * q, w))
    low = np.argsort(np.abs(e))[:16]
    out = {}
    for i in low:
        lv = next(k for k in range(4) if (np.abs(v[:, i]) ** 2)[LEV == k].sum() > 0.25)  # the lower of its two levels
        out.setdefault(lv, []).append((e[i] / 1e-4) ** 2 / g)
    return {k: (len(x), float(np.mean(x)), float(np.ptp(x))) for k, x in sorted(out.items())}, np.sort(np.abs(e))[16]


def slab(p, L, m=1.0, partly=-1.0):
    """Moments t = 0..L-1 (periodic). Cell at moment t holds the cliques whose earliest point is at moment t.
    p = 3 momenta along the wall. Points at moments in [0, L/2) are actualized. A clique with all points actualized has
    s = +1, with none s = -1. `partly` is s for a clique with some points actualized and some not:
    -1 = "not actualized until complete", 0 = "no sign yet" (the wall then looks the same from both sides)."""
    n = len(CL)
    H = np.zeros((n * L, n * L), complex)
    for t in range(L):
        for j in range(n):
            a = n * t + j
            first, last = t % L < L // 2, (t + TOP[j]) % L < L // 2
            s = 1.0 if first and last else -1.0 if not first and not last else partly
            H[a, a] = m * s * (-1.0) ** LEV[j]
            for f, sg, sh in FACES[j]:
                b = n * ((t + sh.sum()) % L) + f
                x = sg * np.exp(1j * (p @ sh[:3]))
                H[a, b] += x
                H[b, a] += np.conj(x)
    return H


def wall_modes(L=20, m=1.0, partly=-1.0):
    n = len(CL)
    e, v = np.linalg.eigh(slab(np.zeros(3), L, m, partly))
    order = np.argsort(np.abs(e))
    gap_idx = int(np.argmax(np.diff(np.abs(e[order][:60])) ) + 1)  # number of states below the first big jump
    low = order[:gap_idx]
    V = v[:, low]
    tt = np.repeat(np.arange(L), n) + np.tile(TOP, L) / 2.0
    ang = 2 * np.pi * tt / L
    z = V.conj().T @ (np.exp(1j * ang)[:, None] * V)  # where on the ring of moments each state sits
    ph, u = np.linalg.eig(z)
    pos = (np.angle(ph) % (2 * np.pi)) * L / (2 * np.pi)
    present = np.abs(pos - L / 2) < L / 4
    width = []
    for k in range(gap_idx):
        w = np.abs(V @ u[:, k]) ** 2
        dist = np.abs((tt - pos[k] + L / 2) % L - L / 2)
        width.append((w * dist).sum() / w.sum())
    res = {"count": gap_idx, "max_low": float(np.abs(e[low]).max()), "next": float(np.abs(e[order][gap_idx])),
           "present": int(present.sum()), "beginning": int((~present).sum()), "width": float(np.mean(width))}
    # how they move: energies at small momentum along the wall, for the states at the present
    B = np.linalg.qr(V @ u[:, present])[0]
    lev_w = [float(((np.abs(B) ** 2).sum(1))[np.tile(LEV, L) == k].sum() / B.shape[1]) for k in range(5)]
    res["levels"] = lev_w
    res["rest"] = np.sort(np.linalg.eigvalsh(B.conj().T @ slab(np.zeros(3), L, m, partly) @ B))  # energies at zero momentum
    q = np.array([0.3, -0.7, 0.5])
    g3 = 0.5 * (q @ q + q.sum() ** 2)  # same g as in part 2, for a momentum along the wall
    res["moving"] = []
    for k in (0.05, 0.1, 0.2):
        ek, vk = np.linalg.eigh(slab(k * q / np.sqrt(g3), L, m, partly))
        near = [i for i in np.argsort(np.abs(ek))[:40] if np.linalg.norm(B.conj().T @ vk[:, i]) ** 2 > 0.5]
        res["moving"].append((k, np.sort(ek[near])))
    return res


if __name__ == "__main__":
    print("1. large-scale form (16 components):")
    for name, row in zip(("wall with actualized side first (the present)", "wall the other way round (the beginning)"), large_scale()):
        print("   %s: %d states at zero cost; handedness +1: %d, of which su(2)_a acts: %s, su(2)_b acts: %s; handedness -1: %d, su(2)_a: %s, su(2)_b: %s"
              % (name, row[0], row[1], row[2], row[3], row[4], row[5], row[6]))
    print("2. regular flat history, no wall. Cliques per cell by level:", np.bincount(LEV))
    sec, nxt = sector_norms()
    print("   light components by level pair (k, k+1): count, E^2/g, spread:", {k: (a, round(b, 4), round(s, 6)) for k, (a, b, s) in sec.items()}, " next state |E| = %.2f" % nxt)
    nm = motif_counts()
    print("   5-cliques containing a clique, mean by level:", [round(float(nm[LEV == k].mean()), 2) for k in range(5)])
    sec2, _ = sector_norms(nm)
    print("   same with each 5-clique holding its own copy of its sub-cliques (weights = those counts):", {k: (a, round(b, 4)) for k, (a, b, s) in sec2.items()})
    print("3. regular flat history with the wall:")
    for name, partly in (("partly actualized cliques count as not actualized", -1.0), ("partly actualized cliques carry no sign", 0.0)):
        print("   rule:", name)
        for m in (1.0, 0.5):
            r = wall_modes(L=16, m=m, partly=partly)
            print("    m = %.1f: %d bound states (next state at %.3f); at the present: %d, at the beginning: %d; mean distance from the wall %.2f moments"
                  % (m, r["count"], r["next"], r["present"], r["beginning"], r["width"]))
            print("      energies at rest, present's states:", np.round(r["rest"], 4))
            if m == 1.0:
                print("      weight by level:", [round(x, 3) for x in r["levels"]])
                for k, ek in r["moving"]:
                    print("      momentum %.2f (in units of sqrt g): energies %s" % (k, np.round(ek, 4)))
