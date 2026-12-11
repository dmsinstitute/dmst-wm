"""Layered 4D run of the rule with the field weight (RCD_SPEC 12.7 test 2). Run: python3 cdt4.py check | pure | fit | det
Network: a set of 5-cliques. Every point has a moment 0..T-1. Every 5-clique has points in exactly two neighbouring
moments, and the points of one moment form a closed 3D network (a 3-sphere). Before the first and after the last
moment sits a single point joined to everything in that moment, so the whole network is a 4-sphere and the field
has no zero modes (no mass needed). poles=False gives periodic moments instead (S3 x S1, needs mass > 0).
Weight of a network:  exp((k0 + 6 delta) N0 - k4 N4 - delta (2 N41 + N32) - epsv (N4 - target)^2) * W^nf
  N0 points, N41 5-cliques split 4+1 or 1+4, N32 split 3+2 or 2+3, N4 = N41 + N32 (the usual CDT form).
  W = det'(D) for one field with action <psi, D psi> = det(L1) det(L3), L_k = D^2 on k-cliques (relations, 4-cliques).
Rewrites: flips inside a slab (2->4, 3->3, 4->2) and rewrites of one moment's 3D network (1->4, 2->3 and back),
each with its exact proposal ratio. The test is nf > 0 with k0 = delta = 0.
"""
import itertools, math, pickle, random, sys, time
import numpy as np
from scipy.linalg import blas

comb = itertools.combinations
FS = frozenset


class CDT4:
    def __init__(self, T, k0=0.0, delta=0.0, k4=0.0, target=1000, epsv=0.01, nf=0.0, mass=0.0, approx=(0, 0, 0), seed=1, poles=True):
        self.rng = random.Random(seed)
        self.T, self.k0, self.delta, self.k4, self.target, self.epsv = T, k0, delta, k4, target, epsv
        self.nf, self.mass, self.approx, self.poles = nf, mass, approx, poles
        self.time, self.tops, self.pos, self.cnt, self.up = {}, [], {}, {}, {}
        self.n0 = self.n41 = self.n32 = 0
        self.G = None
        self.acc, self.att = [0] * 7, [0] * 7
        for t in range(T):  # each moment is the smallest 3-sphere (5 points); slabs are the standard prism filling
            for i in range(5):
                self.time[5 * t + i] = t
        self.time[5 * T], self.time[5 * T + 1] = -1, T
        for t in range(T if not poles else T - 1):
            a, b = 5 * t, 5 * ((t + 1) % T)
            for tet in comb(range(5), 4):
                for i in range(4):
                    self._add(FS([a + v for v in tet[:i + 1]] + [b + v for v in tet[i:]]))
        if poles:
            for tet in comb(range(5), 4):
                self._add(FS(tet + (5 * T,)))
                self._add(FS([5 * (T - 1) + v for v in tet] + [5 * T + 1]))
        else:
            del self.time[5 * T], self.time[5 * T + 1]
        self.newv = 5 * T + 2

    # ---- bookkeeping: cnt[c] = number of 5-cliques containing clique c, up[c] = points w with c + w a clique
    def is41(self, s):
        ts = [self.time[v] for v in s]
        return ts.count(ts[0]) in (1, 4)

    def _add(self, s):
        self.pos[s] = len(self.tops)
        self.tops.append(s)
        cnt, up = self.cnt, self.up
        for m in (1, 2, 3, 4):
            for c in comb(s, m):
                c = FS(c)
                n = cnt.get(c, 0)
                cnt[c] = n + 1
                if n == 0:
                    up[c] = set()
                    if m > 1:
                        for w in c:
                            up[c - {w}].add(w)
                    else:
                        self.n0 += 1
        for w in s:
            up[s - {w}].add(w)
        if self.is41(s):
            self.n41 += 1
        else:
            self.n32 += 1

    def _rem(self, s):
        if self.is41(s):
            self.n41 -= 1
        else:
            self.n32 -= 1
        i = self.pos.pop(s)
        last = self.tops.pop()
        if i < len(self.tops):
            self.tops[i] = last
            self.pos[last] = i
        cnt, up = self.cnt, self.up
        for w in s:
            up[s - {w}].discard(w)
        for m in (4, 3, 2, 1):
            for c in comb(s, m):
                c = FS(c)
                n = cnt[c] - 1
                if n:
                    cnt[c] = n
                    continue
                del cnt[c], up[c]
                if m > 1:
                    for w in c:
                        up[c - {w}].discard(w)
                else:
                    self.n0 -= 1
                    del self.time[next(iter(c))]

    def base(self, s):  # the four same-moment points of a 4+1 clique
        by = {}
        for v in s:
            by.setdefault(self.time[v], []).append(v)
        for vs in by.values():
            if len(vs) == 4:
                return FS(vs)
        return None

    def mixed(self, c):
        tm = self.time
        return len({tm[v] for v in c}) == 2

    # ---- proposals: (5-cliques removed, 5-cliques added, proposal ratio / (n4 / n4')), new point or None
    def flip(self, s, k):
        f = FS(self.rng.sample(tuple(s), 6 - k))
        g = self.up[f]
        if len(g) != k:
            return None
        g = FS(g)
        if g in self.cnt or not self.mixed(f) or not self.mixed(g):
            return None
        return [f | (g - {w}) for w in g], [g | (f - {v}) for v in f], 1.0, None

    def s28(self, s):
        b = self.base(s)
        if b is None:
            return None
        u, d = self.up[b]
        v = self.newv
        return [b | {u}, b | {d}], [(b - {x}) | {v, w} for x in b for w in (u, d)], 0.8, v

    def s82(self, s):
        v = self.rng.choice(tuple(s))
        if len(self.up[FS((v,))]) != 6:
            return None
        b = self.base(s)
        if b is None or v not in b:
            return None
        (w,) = s - b
        u, d = self.up[b]
        a, bb, c = b - {v}
        (x,) = self.up[FS((v, a, bb, w))] - {c}
        if self.time[x] != self.time[v]:
            return None
        tau = FS((a, bb, c, x))
        if tau in self.cnt:
            return None
        rem = [(tau - {y}) | {v, ww} for y in tau for ww in (u, d)]
        if any(r not in self.pos for r in rem):
            return None
        return rem, [tau | {u}, tau | {d}], 1.25, None

    def s46(self, s):
        b = self.base(s)
        if b is None:
            return None
        x = self.rng.choice(tuple(b))
        f = b - {x}
        u, d = self.up[b]
        yu = self.up[f | {u}] - {x}
        if yu != self.up[f | {d}] - {x}:
            return None
        (y,) = yu
        if self.time[y] != self.time[x] or FS((x, y)) in self.cnt:
            return None
        return ([f | {z, w} for z in (x, y) for w in (u, d)],
                [(f - {z}) | {x, y, w} for z in f for w in (u, d)], 1.0, None)

    def s64(self, s):
        b = self.base(s)
        if b is None:
            return None
        e = FS(self.rng.sample(tuple(b), 2))
        if len(self.up[e]) != 5:
            return None
        u, d = self.up[b]
        g = FS(self.up[e] - {u, d})
        t = self.time[next(iter(e))]
        if len(g) != 3 or g in self.cnt or any(self.time[r] != t for r in g):
            return None
        rem = [e | (g - {z}) | {w} for z in g for w in (u, d)]
        if any(r not in self.pos for r in rem):
            return None
        return rem, [g | {p, w} for p in e for w in (u, d)], 1.0, None

    MOVES = [lambda self, s: self.flip(s, 2), lambda self, s: self.flip(s, 4), lambda self, s: self.flip(s, 3),
             s28, s82, s46, s64]
    CUM = [0.2, 0.4, 0.6, 0.7, 0.8, 0.9, 1.0]

    def step(self):
        rng = self.rng
        r = rng.random()
        m = next(i for i, c in enumerate(self.CUM) if r < c)
        self.att[m] += 1
        n4 = len(self.tops)
        prop = self.MOVES[m](self, self.tops[rng.randrange(n4)])
        if prop is None:
            return False
        rem, add, q, v = prop
        if v is not None:
            self.time[v] = self.time[next(iter(self.base(rem[0])))]
        d41 = sum(map(self.is41, add)) - sum(map(self.is41, rem))
        d4 = len(add) - len(rem)
        d32 = d4 - d41
        d0 = 1 if m == 3 else -1 if m == 4 else 0
        tg = self.target
        lnr = ((self.k0 + 6 * self.delta) * d0 - self.k4 * d4 - self.delta * (2 * d41 + d32)
               - self.epsv * ((n4 + d4 - tg) ** 2 - (n4 - tg) ** 2) + math.log(q * n4 / (n4 + d4)))
        a0, a41, a32 = self.approx
        dapp = a0 * d0 + a41 * d41 + a32 * d32  # first-stage guess of the change in ln W
        lnr += self.nf * dapp
        if lnr < 0 and rng.random() >= math.exp(lnr):
            if v is not None:
                del self.time[v]
            return False
        if self.G is None:
            self.apply(rem, add, v)
        else:
            if not self.det_move(rem, add, v, dapp):
                return False
        self.acc[m] += 1
        return True

    def apply(self, rem, add, v):
        if v is not None:
            self.newv += 1
        for s in add:
            self._add(s)
        for s in rem:
            self._rem(s)

    # ---- the field weight
    def row(self, c):
        """Row of L_k = D^2 for clique c: {clique: entry}. Diagonal = faces + cofaces; two cliques sharing a face
        get +-1 unless they lie in a common larger clique."""
        sc = sorted(c)
        upc = self.up[c]
        out = {c: len(sc) + len(upc) + self.mass}
        for i, p in enumerate(sc):
            phi = c - {p}
            for q in self.up[phi]:
                if q == p or q in upc:
                    continue
                j = sum(1 for x in sc if x < q and x != p)
                out[phi | {q}] = -1.0 if (i + j) & 1 else 1.0
        return out

    def det_init(self):
        self.slot, self.free, self.G = [{}, {}], [[], []], [None, None]
        for lv, m in enumerate((2, 4)):
            cl = [c for c in self.cnt if len(c) == m]
            n = int(1.08 * len(cl)) + 150
            self.G[lv] = np.zeros((n, n), order="F")
            self.slot[lv] = {c: i for i, c in enumerate(cl)}
            self.free[lv] = list(range(n - 1, len(cl) - 1, -1))
        self.lnW = 0.0
        self.since = 0
        self.refresh()

    def dense_L(self, lv):
        sl = self.slot[lv]
        idx = sorted(sl.values())
        loc = {i: k for k, i in enumerate(idx)}
        L = np.zeros((len(idx), len(idx)))
        for c, i in sl.items():
            for c2, x in self.row(c).items():
                L[loc[i], loc[sl[c2]]] = x
        return L, idx

    def lnW_exact(self):
        self.slot = [{c: i for i, c in enumerate(c for c in self.cnt if len(c) == m)} for m in (2, 4)]
        return sum(2 * np.log(np.diag(np.linalg.cholesky(self.dense_L(lv)[0]))).sum() for lv in (0, 1))

    def local_sums(self):  # sum over k-cliques of ln(number of (k+1)-cliques they are part of), k = points, relations, triangles
        out = [0.0, 0.0, 0.0]
        for c, u in self.up.items():
            if len(c) < 4:
                out[len(c) - 1] += math.log(len(u))
        return out

    def refresh(self):
        tot = 0.0
        for lv in (0, 1):
            L, idx = self.dense_L(lv)
            assert np.abs(L - L.T).max() < 1e-12
            ch = np.linalg.cholesky(L)
            tot += 2 * np.log(np.diag(ch)).sum()
            G = self.G[lv]
            G[:] = 0
            G[np.ix_(idx, idx)] = np.linalg.inv(L)
        drift = tot - self.lnW
        self.lnW, self.since = tot, 0
        return drift

    def det_move(self, rem, add, v, dapp):
        """Second stage: apply the rewrite, get the exact change of ln W from the stored inverses, accept or undo."""
        region = set().union(*rem, *add)
        before = [[FS(c) for c in comb(region, m) if FS(c) in self.cnt] for m in (2, 4)]
        saved = {x: self.time[x] for x in region}

        def undo():
            self.time.update(saved)
            self.apply(add, rem, None)
            if v is not None:
                self.newv -= 1

        self.apply(rem, add, v)
        work, dln = [], 0.0
        try:
            for lv, m in enumerate((2, 4)):
                G, sl = self.G[lv], self.slot[lv]
                Ti = [sl[c] for c in before[lv]]
                after = [FS(c) for c in comb(region, m) if FS(c) in self.cnt]
                loc = {c: k for k, c in enumerate(after)}
                rows = [self.row(c) for c in after]
                outside = sorted({sl[c2] for r in rows for c2 in r if c2 not in loc})
                oloc = {i: k for k, i in enumerate(outside)}
                B = np.zeros((len(after), len(after)))
                C = np.zeros((len(outside), len(after)))
                for k, r in enumerate(rows):
                    for c2, x in r.items():
                        if c2 in loc:
                            B[loc[c2], k] = x
                        else:
                            C[oloc[sl[c2]], k] = x
                # every read of G is symmetrized: otherwise rounding asymmetry doubles with each update
                Gtt = G[np.ix_(Ti, Ti)]
                Gtt = 0.5 * (Gtt + Gtt.T)
                ch1 = np.linalg.cholesky(Gtt)
                Gtt_inv = np.linalg.inv(Gtt)
                Got = 0.5 * (G[np.ix_(outside, Ti)] + G[np.ix_(Ti, outside)].T)
                Goo = G[np.ix_(outside, outside)]
                Goo = 0.5 * (Goo + Goo.T) - Got @ Gtt_inv @ Got.T
                S = B - C.T @ Goo @ C
                ch2 = np.linalg.cholesky(S)
                dln += 2 * (np.log(np.diag(ch1)).sum() + np.log(np.diag(ch2)).sum())
                work.append((Ti, after, outside, C, Gtt_inv, np.linalg.inv(S), Got))
        except np.linalg.LinAlgError:  # rounding drift: rebuild the inverses and treat as a rejection
            undo()
            self.refresh()
            self.fails = getattr(self, "fails", 0) + 1
            return False
        x = self.nf * (dln - dapp)
        if x < 0 and self.rng.random() >= math.exp(x):
            undo()
            return False
        for lv, (Ti, after, outside, C, Gtt_inv, Sinv, Got) in enumerate(work):
            sl, free = self.slot[lv], self.free[lv]
            if len(free) + len(Ti) < len(after):  # out of room: enlarge the stored inverse
                old = self.G[lv]
                n0, n = len(old), int(1.1 * len(old)) + 100
                self.G[lv] = np.zeros((n, n), order="F")
                self.G[lv][:n0, :n0] = old
                free[:0] = range(n - 1, n0 - 1, -1)
            G = self.G[lv]
            GT = 0.5 * (G[:, Ti] + G[Ti, :].T)
            Y = 0.5 * (G[:, outside] + G[outside, :].T) @ C - GT @ (Gtt_inv @ (Got.T @ C))
            U = np.asfortranarray(np.hstack([GT, Y]))
            K = np.zeros((U.shape[1],) * 2)
            nt = len(Ti)
            K[:nt, :nt], K[nt:, nt:] = -Gtt_inv, Sinv
            G = self.G[lv] = blas.dgemm(1.0, np.asfortranarray(U @ K), U, 1.0, G, trans_b=True, overwrite_c=True)
            G[Ti, :] = 0
            G[:, Ti] = 0
            for c in before[lv]:
                free.append(sl.pop(c))
            Tn = []
            for c in after:
                sl[c] = free.pop()
                Tn.append(sl[c])
            YS = -(Y @ Sinv)
            YS[Ti] = 0
            G[:, Tn] = YS
            G[Tn, :] = YS.T
            G[np.ix_(Tn, Tn)] = Sinv
        self.lnW += dln
        self.since += 1
        if self.since >= 400:
            self.drift = max(getattr(self, "drift", 0.0), abs(self.refresh()))
        return True

    # ---- measurement and checks
    def profile(self):
        n3 = [0] * self.T
        for s in self.tops:
            b = self.base(s)
            if b is not None:
                n3[self.time[next(iter(b))]] += 1
        return [x // 2 for x in n3]

    def sweep(self, n=1):
        for _ in range(n * self.target):
            self.step()

    def tune(self, sweeps, rounds=20):
        for _ in range(rounds):
            tot = 0
            for _ in range(sweeps):
                self.sweep()
                tot += len(self.tops)
            self.k4 += 2 * self.epsv * (tot / sweeps - self.target)

    def check(self):
        T, tm = self.T, self.time
        cnt = {}
        for s in self.tops:
            ts = sorted({tm[v] for v in s})
            assert len(ts) == 2 and (ts[1] - ts[0] in ((1,) if self.poles else (1, T - 1))), "5-clique not in two neighbouring moments"
            for m in (1, 2, 3, 4):
                for c in comb(s, m):
                    cnt[FS(c)] = cnt.get(FS(c), 0) + 1
        assert cnt == self.cnt and len(self.tops) == len(self.pos) == self.n41 + self.n32
        assert self.n0 == sum(1 for c in cnt if len(c) == 1) == len(tm)
        for c, n in cnt.items():
            m = len(c)
            link = self.up[c]
            assert link == {w for w in self.up[FS([next(iter(c))])] if w not in c and (c | {w} in cnt or c | {w} in self.pos)}
            if m == 4:
                assert n == 2 and len(link) == 2, "4-clique not in exactly two 5-cliques"
            if m == 3:  # link is one closed ring
                assert len(link) == n and self.ring(c, link)
            if m == 2:  # link is a sphere: points - relations + triangles = 2
                e = sum(1 for p in comb(link, 2) if c | FS(p) in cnt)
                assert len(link) - e + n == 2, "relation's surroundings are not a sphere"
            if not self.mixed(c) and m > 1:  # same-moment cliques belong to that moment's 3D network
                assert any(not self.mixed(c | FS(x)) for x in comb(link, 4 - m)) if m < 4 else True
                if m == 4:
                    assert sorted((tm[w] - tm[next(iter(c))]) % (T + 1 if self.poles else T) for w in link) == [1, T if self.poles else T - 1]
        for t in range(T):  # each moment: closed 3D network with points - relations + triangles - 4-cliques = 0
            f = [sum(1 for c in cnt if len(c) == m and all(tm[v] == t for v in c)) for m in (1, 2, 3, 4)]
            assert f[0] - f[1] + f[2] - f[3] == 0 and f[2] == 2 * f[3], f
        return True

    def ring(self, c, link):
        nb = {w: [x for x in link if x != w and c | {w, x} in self.pos] for w in link}
        if any(len(v) != 2 for v in nb.values()):
            return False
        start = next(iter(link))
        seen, cur, prev = 1, nb[start][0], start
        while cur != start:
            prev, cur = cur, next(x for x in nb[cur] if x != prev)
            seen += 1
        return seen == len(link)

    def counts(self):
        return self.n0, self.n41, self.n32


def brute_lnW(c):
    """ln W from the full operator, by singular values (independent of row() and the stored inverses)."""
    sys.path.insert(0, __file__.rsplit("/", 1)[0])
    from dirac_checks import levels_from_tops, coboundaries
    tot = 0.0
    for d in coboundaries(levels_from_tops(c.tops)):
        s = np.linalg.svd(d, compute_uv=False)
        tot += 2 * np.log(s[s > 1e-9 * s[0]]).sum()
    return tot


def centred(n3, poles=True):
    """Shift the profile so its centre of volume sits in the middle (rotate, if moments are periodic)."""
    T = len(n3)
    if poles:
        sh = T // 2 - int(round(np.dot(n3, np.arange(T)) / sum(n3)))
        out = np.zeros(T)
        for t, x in enumerate(n3):
            if 0 <= t + sh < T:
                out[t + sh] = x
        return out
    ang = 2 * math.pi * np.arange(T) / T
    z = (np.array(n3) * np.exp(1j * ang)).sum()
    c = int(round((math.atan2(z.imag, z.real) % (2 * math.pi)) / (2 * math.pi) * T)) % T
    return np.roll(n3, T // 2 - c)


def run(c, therm, meas, every=10, label="", out=None):
    """Tune k4, thermalize, then measure. Prints ratios and the centred mean profile."""
    t0 = time.time()
    c.tune(max(1, therm // 20))
    rows, prof = [], []
    for i in range(meas // every):
        c.sweep(every)
        c.k4 += 0.2 * 2 * c.epsv * (len(c.tops) - c.target) / 10  # slow drift correction
        n3 = c.profile()
        rows.append((c.n0, c.n41, c.n32, max(n3) / sum(n3), sum(1 for x in n3 if x <= 8)))
        prof.append(centred(n3, c.poles))
        if out:
            pickle.dump((label, rows, prof, c.k4), open(out, "wb"))
    r, P = np.array(rows, float), np.array(prof, float)
    n4 = r[:, 1] + r[:, 2]
    nb = np.corrcoef(P[:, :-1].ravel(), P[:, 1:].ravel())[0, 1]
    print(f"{label}  N4 {n4.mean():.0f}  k4 {c.k4:.3f}  N0/N4 {(r[:, 0] / n4).mean():.4f}  N4/N41 {(n4 / r[:, 1]).mean():.3f}"
          f"  largest moment {r[:, 3].mean():.2f}  smallest-size moments {r[:, 4].mean():.1f}/{c.T}"
          f"  time {time.time() - t0:.0f}s")
    print("   mean profile:", " ".join(f"{x:.0f}" for x in P.mean(0)))
    print("   accepted/attempted per kind:", " ".join(f"{a / max(1, b):.3f}" for a, b in zip(c.acc, c.att)), flush=True)
    return r, P


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "check"
    if mode == "check":
        c = CDT4(4, k0=1.0, delta=0.3, k4=1.0, target=150, seed=5)
        c.check()
        for i in range(40):
            c.sweep(5)
            c.check()
        print("structure checks passed;", len(c.tops), "5-cliques, counts", c.counts(), "profile", c.profile())
        print("accepted per kind:", c.acc)
    if mode == "pure":  # python3 cdt4.py pure k0 delta target T therm meas
        k0, dl, tg, T, th, me = (float(x) for x in sys.argv[2:8])
        c = CDT4(int(T), k0=k0, delta=dl, k4=0.5, target=int(tg), epsv=0.005, seed=7)
        run(c, int(th), int(me), label=f"plain k0={k0} delta={dl} target={int(tg)} T={int(T)}")
        c.check()
    if mode == "fit":  # induced couplings: regress the exact ln W of one field on N0, N41, N32
        data = []
        for k0, dl in [(0, 0), (2.2, 0.6), (5, 0.6), (2.2, -0.1), (1, 0.3), (3.5, 0.2), (4, 0), (0, 0.6), (6, 0.3)]:
            for tg in (400, 700, 1000):
                c = CDT4(6, k0=k0, delta=dl, k4=0.5, target=tg, epsv=0.005, seed=3)
                c.tune(15)
                for rep in range(2):
                    c.sweep(100)
                    data.append((c.n0, c.n41, c.n32, *c.local_sums(), c.lnW_exact()))
                print(k0, dl, tg, data[-1], flush=True)
        d = np.array(data)
        pickle.dump(d, open(sys.argv[2], "wb")) if len(sys.argv) > 2 else None
        y, one = d[:, -1], np.ones(len(d))
        for name, cols in (("N0, N41, N32", [0, 1, 2]), ("plus three local sums", [0, 1, 2, 3, 4, 5])):
            X = np.column_stack([d[:, cols], one])
            co, *_ = np.linalg.lstsq(X, y, rcond=None)
            res = y - X @ co
            tr = np.arange(len(d)) % 2 == 0
            co2, *_ = np.linalg.lstsq(X[tr], y[tr], rcond=None)
            print(f"{name}: coefficients {np.round(co, 4)}  rms {res.std():.2f}  rms on held-out half {(y[~tr] - X[~tr] @ co2).std():.2f}")
            if len(cols) == 3:
                a0, a41, a32 = co[:3]
                print(f"   one field acts like  k0 = {a0 - 6 * (a32 - a41):.3f}, delta = {a32 - a41:.3f}, k4 = {a32 - 2 * a41:.3f}"
                      f"   (ln W = {a0:.3f} N0 + {a41:.3f} N41 + {a32:.3f} N32)")
    if mode == "det":  # python3 cdt4.py det nf target T plain_sweeps det_sweeps out.pkl [k0 delta]
        nf, tg, T, ps, ds = float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
        out = sys.argv[7]
        bk0, bdl = (float(sys.argv[8]), float(sys.argv[9])) if len(sys.argv) > 9 else (0.0, 0.0)
        A0, A41, A32 = 4.691, 5.343, 5.230  # from "fit": the local guess used for the first-stage test
        k0e, dle, k4e = nf * (A0 - 6 * (A32 - A41)), nf * (A32 - A41), nf * (A32 - 2 * A41)
        c = CDT4(T, k0=bk0 + k0e, delta=bdl + dle, k4=0.5, target=tg, epsv=0.01, seed=int(1000 * nf) + tg)
        r, P = run(c, ps, ps, label=f"start: plain run at the fitted couplings k0={c.k0:.2f} delta={c.delta:.3f}")
        c.k0, c.delta, c.k4, c.nf, c.approx = bk0, bdl, c.k4 - k4e, nf, (A0, A41, A32)
        c.det_init()
        t0, rows, a0 = time.time(), [], sum(c.acc)
        for i in range(ds):
            c.sweep()
            c.k4 += 0.02 * 2 * c.epsv * (len(c.tops) - tg)
            n3 = c.profile()
            rows.append((c.n0, c.n41, c.n32, c.lnW, c.k4, *n3))
            if i % 20 == 19:
                pickle.dump((nf, tg, T, r, P, rows), open(out, "wb"))
                x = np.array(rows[-20:])
                n4 = x[:, 1] + x[:, 2]
                print(f"sweep {i + 1}  N4 {n4.mean():.0f}  N0/N4 {(x[:, 0] / n4).mean():.4f}  N4/N41 {(n4 / x[:, 1]).mean():.3f}  k4 {c.k4:.3f}"
                      f"  ln W - guess {(x[:, 3] - A0 * x[:, 0] - A41 * x[:, 1] - A32 * x[:, 2]).mean():.1f}  accepted {sum(c.acc) - a0}"
                      f"  drift {getattr(c, 'drift', 0):.1e}  fails {getattr(c, 'fails', 0)}  {time.time() - t0:.0f}s  profile {n3}", flush=True)
        c.check()
        print("structure ok; tracked ln W error", abs(c.refresh()))
