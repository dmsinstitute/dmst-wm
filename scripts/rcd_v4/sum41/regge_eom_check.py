# Exact check (spec 43.2): the two-probe mismatch on a bulk edge is the Regge field equation on that edge.
#
# On a closed 4D triangulation with all edges of length 1 (the RCD reading of a combinatorial history):
#   (a) n_e - 4*pi/gamma = -(1/gamma) * sum_{t > e} delta_t        (Euler's formula on the link of e)
#   (b) sum_{t > e} delta_t = 4*sqrt(3) * dI_R/d(l_e^2)             (Schlaefli + Heron, I_R = sum_t A_t delta_t)
# so n_e - 4*pi/gamma = -(4*sqrt(3)/gamma) * dI_R/d(l_e^2): the incidence-minus-changed-edge coefficient is the
# Regge equation of motion E_e. (b) is checked by finite differences of the full Regge action in the edge lengths.
import itertools, math, random, numpy as np

theta = math.acos(0.25); gamma = 3 * theta - math.pi

def random_s4(nmoves, seed):
    rng = random.Random(seed)
    C = {frozenset(set(range(6)) - {i}) for i in range(6)}   # boundary of the 5-simplex
    nv = 6
    for _ in range(nmoves):
        if rng.random() < 0.3:                                # 1 -> 5
            s = rng.choice(sorted(C, key=sorted)); v = nv; nv += 1
            C.remove(s); C |= {frozenset((s - {x}) | {v}) for x in s}
        else:                                                 # 2 -> 4 where legal
            s1 = rng.choice(sorted(C, key=sorted)); x = rng.choice(sorted(s1)); tau = s1 - {x}
            s2 = [s for s in C if tau < s and s != s1][0]; a, = s1 - tau; b, = s2 - tau
            if any({a, b} <= s for s in C): continue
            C -= {s1, s2}; C |= {frozenset((tau - {y}) | {a, b}) for y in tau}
    return C

def dihedrals(pts):
    # pts: 5 x 4 coordinates. Returns cos of dihedral angle at the triangle opposite vertices i, j.
    E = pts[1:] - pts[0]; G = np.linalg.inv(E)                # rows of G.T are gradients of barycentric coords 1..4
    grads = np.vstack([-(G.T).sum(0), G.T])                   # grad lambda_0 = -sum of others
    ang = {}
    for i, j in itertools.combinations(range(5), 2):
        c = -grads[i] @ grads[j] / (np.linalg.norm(grads[i]) * np.linalg.norm(grads[j]))
        ang[(i, j)] = math.acos(max(-1.0, min(1.0, c)))
    return ang

def embed(d2):
    # d2: 5x5 squared distances -> coordinates in R^4 (Gram matrix from vertex 0)
    G = 0.5 * (d2[0][:, None] + d2[0][None, :] - d2)[1:, 1:]
    L = np.linalg.cholesky(G)
    return np.vstack([np.zeros(4), L])

def area(d2ab, d2bc, d2ca):
    a, b, c = d2ab, d2bc, d2ca
    return 0.25 * math.sqrt(max(0.0, 2 * (a * b + b * c + c * a) - a * a - b * b - c * c))

def regge(C, L2):
    # I_R = sum_t A_t (2 pi - sum of dihedral angles at t); closed manifold, no boundary term.
    angsum = {}
    for s in C:
        vs = sorted(s); d2 = np.array([[0.0 if a == b else L2[frozenset((a, b))] for b in vs] for a in vs])
        ang = dihedrals(embed(d2))
        for (i, j), th in ang.items():
            t = frozenset(set(vs) - {vs[i], vs[j]}); angsum[t] = angsum.get(t, 0.0) + th
    I = 0.0
    for t, sm in angsum.items():
        a, b, c = sorted(t)
        I += area(L2[frozenset((a, b))], L2[frozenset((b, c))], L2[frozenset((c, a))]) * (2 * math.pi - sm)
    return I, angsum

for seed, moves in ((1, 0), (2, 25), (3, 60)):
    C = random_s4(moves, seed)
    edges = {frozenset(e) for s in C for e in itertools.combinations(sorted(s), 2)}
    tris = {frozenset(t) for s in C for t in itertools.combinations(sorted(s), 3)}
    L2 = {e: 1.0 for e in edges}
    I0, angsum = regge(C, L2)
    delta = {t: 2 * math.pi - angsum[t] for t in tris}
    worst_a = worst_b = 0.0; h = 1e-5
    for e in sorted(edges, key=sorted)[:40]:
        n_e = sum(1 for s in C if e <= s)
        sd = sum(delta[t] for t in tris if e <= t)
        worst_a = max(worst_a, abs((n_e - 4 * math.pi / gamma) + sd / gamma))
        Lp = dict(L2); Lp[e] += h; Lm = dict(L2); Lm[e] -= h
        dI = (regge(C, Lp)[0] - regge(C, Lm)[0]) / (2 * h)
        worst_b = max(worst_b, abs(sd - 4 * math.sqrt(3) * dI))
    nv = len({v for s in C for v in s})
    print(f"S^4 with N4={len(C)} N0={nv}: Euler identity max error {worst_a:.1e}; "
          f"sum of deficits vs 4*sqrt(3)*dI_R/dl^2 max error {worst_b:.1e} (finite difference h={h})")
print(f"flat value of the edge degree 4*pi/gamma = {4 * math.pi / gamma:.4f}  (gamma = 3*arccos(1/4) - pi = {gamma:.6f})")
