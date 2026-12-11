"""Checks for RCD_SPEC section 18: does a two-state mode (rewrite fired / not fired) become spin-1/2 in 3D?
Run: python3 spin_checks.py
Model: sites of a periodic lattice stand in for rewrites. Each carries the two states. Passing from a site to a
neighbour acts on the two states by an arbitrary complex 2x2 matrix (random, the same at every site). No spin is put in.
In momentum space H(p) = d0(p) + d(p).sigma, with sigma1 = fire + undo, sigma2 = their difference, sigma3 = fired-or-not sign.
A node is a momentum where d = 0 (the two states cost the same). Near it d = J q, q = distance from the node.
1. 3D: nodes are isolated points, each a cone H = sigma.(J q): a massless particle with two states.
2. Rotating q (in the node's own measure of distance, g = J^T J) equals turning the two-state mode: U(R) H U(R)^-1.
   A full turn gives U = -1. So the mode is spin-1/2 for that particle. Also: Berry phase pi, flux +-1.
3. Handedness (sign of det J) sums to zero over the nodes of a model.
4. Each node has its own J, so its own speed. The equal shift d0 leans the cone; if it leans too far it tips over.
5. 2D: no nodes without tuning. 4D: the zeros are curves, not points.
6. The same with fired / not fired read as occupied / empty (the form of superfluid helium-3 A, Volovik 2003).
"""
import itertools
import numpy as np
from scipy.linalg import expm
from scipy.optimize import fsolve, minimize

sig = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)


class Model:
    def __init__(self, rng, dim=3, pairing=False):
        self.steps = np.array([s for s in itertools.product((-1, 0, 1), repeat=dim) if s > (0,) * dim])
        self.T = [(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))) / (1 + s @ s) for s in self.steps]
        M = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        self.M = M + M.conj().T
        if pairing == "even":  # hopping the same in both directions
            self.T = [np.array([[t[0, 0].real, t[0, 1]], [t[1, 0], t[1, 1]]]) for t in self.T]
        if pairing:  # fired = occupied, not fired = empty: a fired rewrite hops (t); neighbouring pairs fire or undo together (D)
            self.T = [np.array([[t[0, 0], t[0, 1]], [-t[0, 1].conjugate(), -t[0, 0].conjugate()]]) for t in self.T]
            self.M = np.diag([M[0, 0].real, -M[0, 0].real]).astype(complex)
        self.a = np.array([[np.trace(s @ t) for s in sig] for t in self.T])  # d_i(p) = m_i + sum_s Re(a[s, i] e^(i p.s))
        self.m = np.array([np.trace(s @ self.M).real / 2 for s in sig])

    def H(self, p):
        h = self.M.copy()
        for s, t in zip(self.steps, self.T):
            x = t * np.exp(1j * (p @ s))
            h = h + x + x.conj().T
        return h

    def d(self, p):  # p may be an array of momenta (..., dim)
        ph = np.exp(1j * (np.asarray(p) @ self.steps.T))
        return self.m + (ph[..., None] * self.a).real.sum(-2)

    def grad_d0(self, p, e=1e-6):  # d0 = tr H / 2, the part that shifts both states equally
        f = lambda x: np.trace(self.H(x)).real / 2
        return np.array([(f(p + e * np.eye(3)[j]) - f(p - e * np.eye(3)[j])) / (2 * e) for j in range(3)])

    def h(self, p):  # traceless part of H
        return np.einsum("i,ijk->jk", self.d(p), sig)

    def jac(self, p, e=1e-6):
        n = len(p)
        return np.array([(self.d(p + e * np.eye(n)[j]) - self.d(p - e * np.eye(n)[j])) / (2 * e) for j in range(n)]).T

    def nodes(self, rng, tries=400, fixed=()):
        """Zeros of d in the first three momenta; `fixed` holds the others."""
        f = lambda q: self.d(np.concatenate([q, fixed]))
        found = []
        for _ in range(tries):
            p, info, ok, _ = fsolve(f, rng.uniform(-np.pi, np.pi, 3), full_output=True, xtol=1e-13)
            if ok != 1 or np.abs(f(p)).max() > 1e-10:
                continue
            p = (p + np.pi) % (2 * np.pi) - np.pi
            if all(np.abs(np.angle(np.exp(1j * (p - q)))).max() > 1e-5 for q in found):
                found.append(p)
        return found

    def lower(self, p):
        return np.linalg.eigh(self.h(p))[1][:, 0]


def flux(mod, p0, r, n=16):
    """Flux of the lower state's Berry curvature through a small sphere in momentum space around the node."""
    th, ph = np.linspace(0, np.pi, n + 1), np.linspace(0, 2 * np.pi, 2 * n + 1)
    u = [[mod.lower(p0 + r * np.array([np.sin(t) * np.cos(f), np.sin(t) * np.sin(f), np.cos(t)])) for f in ph] for t in th]
    tot = 0.0
    for i in range(n):
        for j in range(2 * n):
            a, b, c, e = u[i][j], u[i + 1][j], u[i + 1][j + 1], u[i][j + 1]
            tot += np.angle(np.vdot(a, b) * np.vdot(b, c) * np.vdot(c, e) * np.vdot(e, a))
    return tot / (2 * np.pi)


def loop_sign(mod, p0, Ji, r, n=200):
    """Turn the direction of motion once around (a circle in the node's own frame); overlap of the mode with itself."""
    us = [mod.lower(p0 + r * Ji @ np.array([np.cos(a), np.sin(a), 0.0])) for a in np.linspace(0, 2 * np.pi, n, endpoint=False)]
    z = 1.0
    for a, b in zip(us, us[1:] + us[:1]):
        z *= np.vdot(a, b)
    return z / abs(z)


def rotation(rng):
    ax = rng.normal(size=3)
    ax /= np.linalg.norm(ax)
    th = rng.uniform(0.3, 2.8)
    K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
    return expm(th * K), expm(-0.5j * th * np.einsum("i,ijk->jk", ax, sig)), ax


rng = np.random.default_rng(0)
n_models, counts, sum_zero, lin, rot_err, rot_err2, fl_ok, loop, speeds, tilt = 60, [], 0, [], [], [], [], [], [], []
for m in range(n_models):
    mod = Model(rng)
    nd = mod.nodes(rng)
    if not nd:
        continue
    chi, sp = [], []
    for p0 in nd:
        J = mod.jac(p0)
        Ji = np.linalg.inv(J)
        sv = np.linalg.svd(J, compute_uv=False)
        chi.append(int(np.sign(np.linalg.det(J))))
        sp.append(abs(np.linalg.det(J)) ** (1 / 3))
        tilt.append(np.linalg.norm(Ji.T @ mod.grad_d0(p0)))  # below 1: an upright or leaning cone; above 1: tipped over
        if m >= 15:
            continue
        r = 1e-4 * sv[-1]  # well inside the region where d is linear in q
        q = r * rng.normal(size=3)
        lin.append(np.linalg.norm(mod.d(p0 + q)) / np.linalg.norm(J @ q))
        R, U, ax = rotation(rng)
        a, b = mod.h(p0 + Ji @ R @ J @ q), U @ mod.h(p0 + q) @ U.conj().T
        rot_err.append(np.abs(a - b).max() / np.abs(b).max())
        a, b = mod.h(p0 + Ji @ R @ J @ q / 10), U @ mod.h(p0 + q / 10) @ U.conj().T
        rot_err2.append(np.abs(a - b).max() / np.abs(b).max())
        fl_ok.append(abs(flux(mod, p0, r) + chi[-1]) < 1e-6)
        loop.append(loop_sign(mod, p0, Ji, r))
    counts.append(len(nd))
    sum_zero += sum(chi) == 0
    if len(sp) > 1:
        speeds.append(max(sp) / min(sp))
full = expm(-0.5j * 2 * np.pi * sig[2])
print("3D: %d random models, %d have nodes; nodes per model: min %d, median %d, max %d" % (n_models, len(counts), min(counts), int(np.median(counts)), max(counts)))
print("  cone: |d| / |J q| near a node = %.5f to %.5f over %d nodes" % (min(lin), max(lin), len(lin)))
print("  rotating q by R equals turning the mode by U(R): largest relative mismatch %.1e over %d nodes, %.1e at a tenth of the distance"
      % (max(rot_err), len(rot_err), max(rot_err2)))
print("  U for a full turn = %+.0f, for two full turns = %+.0f" % (full[0, 0].real, (full @ full)[0, 0].real))
print("  direction of motion turned once around: mode returns times %.4f to %.4f (i.e. -1)" % (min(z.real for z in loop), max(z.real for z in loop)))
print("  flux through a small sphere around the node = -handedness (+-1): %d of %d nodes" % (sum(fl_ok), len(fl_ok)))
print("  handedness sums to zero in %d of %d models" % (sum_zero, len(counts)))
print("  speed differs between nodes of one model: fastest / slowest = median %.1f, max %.1f" % (np.median(speeds), max(speeds)))

print("  cone leans by less than its opening (an ordinary particle) at %d of %d nodes; tipped over at the rest" % (sum(t < 1 for t in tilt), len(tilt)))

# 2D: three conditions on two momenta
g = np.linspace(-np.pi, np.pi, 400, endpoint=False)
P = np.stack(np.meshgrid(g, g, indexing="ij"), -1)
gaps = []
for m in range(40):
    mod = Model(rng, 2)
    dn = np.linalg.norm(mod.d(P), axis=-1)
    best = minimize(lambda x: (mod.d(x) ** 2).sum(), P[np.unravel_index(dn.argmin(), dn.shape)], tol=1e-14)
    gaps.append(np.sqrt(best.fun) / dn.mean())
print("2D: smallest |d| over all momenta, relative to its mean: min %.4f, median %.3f over 40 models; never zero (no nodes without tuning)"
      % (min(gaps), np.median(gaps)))

# 4D: follow a zero along the curve it lies on (step along the direction in which d stays zero, then correct)
mod = Model(np.random.default_rng(3), 4)
start = mod.nodes(rng, fixed=(0.0,))
worst, lengths = 0.0, []
for p0 in start:
    p, t_prev, L = np.concatenate([p0, [0.0]]), None, 0.0
    for _ in range(400):
        t = np.linalg.svd(mod.jac(p))[2][-1]
        if t_prev is not None and t @ t_prev < 0:
            t = -t
        q = p + 0.02 * t
        for _ in range(6):
            q = q - np.linalg.pinv(mod.jac(q)) @ mod.d(q)
        worst = max(worst, np.abs(mod.d(q)).max())
        L += np.linalg.norm(q - p)
        p, t_prev = q, t
    lengths.append(L)
print("4D: %d zeros found at fourth momentum 0; each followed along a curve of length %.1f with |d| below %.0e throughout: zeros are curves, not points"
      % (len(start), min(lengths), worst))

# occupied / empty reading: hopping of a fired rewrite plus pairs firing or undoing together
for kind, label in ((True, "any hopping"), ("even", "hopping the same in both directions")):
    cnt, zero, tl = [], 0, []
    for m in range(40):
        mod = Model(rng, pairing=kind)
        nd = mod.nodes(rng)
        if not nd:
            continue
        Js = [mod.jac(p0) for p0 in nd]
        cnt.append(len(nd))
        zero += sum(int(np.sign(np.linalg.det(J))) for J in Js) == 0
        tl += [np.linalg.norm(np.linalg.inv(J).T @ mod.grad_d0(p0)) for p0, J in zip(nd, Js)]
    print("occupied/empty reading, %s: %d of 40 models have nodes (median %d per model); handedness sums to zero in %d; ordinary cones at %d of %d nodes"
          % (label, len(cnt), int(np.median(cnt)), zero, sum(t < 1 for t in tl), len(tl)))
