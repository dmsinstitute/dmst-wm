# Spec 45.5: how much the 4D action varies between spacetime-like orders of the same size.
# Sprinkle n points (Poisson-free: exactly n) uniformly into a 4D Minkowski causal diamond, build the order,
# compute S = n - N0 + 9 N1 - 16 N2 + 8 N3 (N_k = related pairs with k elements between). If the spread of S
# is large compared with 1/beta ~ 0.3, the phases e^{i beta S} of different spacetime-like orders are random.
import numpy as np
rng = np.random.default_rng(7)
def diamond(n):
    pts = []
    while len(pts) < n:
        x = rng.uniform(-1, 1, (4 * n, 4))
        ok = np.abs(x[:, 0]) + np.linalg.norm(x[:, 1:], axis=1) < 1
        pts.extend(x[ok][: n - len(pts)])
    return np.array(pts)
def action(p):
    dt = p[None, :, 0] - p[:, None, 0]; dx = np.linalg.norm(p[None, :, 1:] - p[:, None, 1:], axis=2)
    R = ((dt > 0) & (dt > dx)).astype(np.float32)          # R[i,j] = i precedes j
    between = R @ R; rel = R > 0; k = between[rel]
    return len(p) - np.sum(k == 0) + 9 * np.sum(k == 1) - 16 * np.sum(k == 2) + 8 * np.sum(k == 3)
for n in (250, 500, 1000, 2000):
    S = np.array([action(diamond(n)) for _ in range(12)])
    print(f"n = {n:5d}: S mean {S.mean():9.1f}  sd {S.std(ddof=1):8.1f}   sd/sqrt(n) {S.std(ddof=1)/np.sqrt(n):6.2f}   sd/n {S.std(ddof=1)/n:6.3f}", flush=True)

# Smeared (non-local) version [Benincasa thesis; Dowker and Glaser 2013, from memory; reduces to the above at eps = 1]:
# action / phase-per-free-relation  Y = N/eps - sum over related pairs of f(k, eps),
# f(k, eps) = (1-eps)^k [1 - 9 eps k/(1-eps) + 8 eps^2 k(k-1)/(1-eps)^2 - 4 eps^3 k(k-1)(k-2)/(3(1-eps)^3)].
# Removing one free direct relation changes Y by exactly 1, so the phase of a free relation is theta = beta*eps^2 and the
# phase of an order is theta*Y. Coherence of spacetime-like orders needs sd(Y) small.
def f(k, e):
    k = k.astype(np.float64)
    return (1 - e) ** k * (1 - 9 * e * k / (1 - e) + 8 * e**2 * k * (k - 1) / (1 - e) ** 2 - 4 * e**3 * k * (k - 1) * (k - 2) / (3 * (1 - e) ** 3))
def Y(p, e):
    dt = p[None, :, 0] - p[:, None, 0]; dx = np.linalg.norm(p[None, :, 1:] - p[:, None, 1:], axis=2)
    R = ((dt > 0) & (dt > dx)).astype(np.float32); k = (R @ R)[R > 0].astype(np.int64)
    return len(p) / e - f(k, e).sum()
k = np.arange(5); print("check f at eps -> 1:", np.round(f(k, 1 - 1e-9), 3), "(should be 1, -9, 16, -8, 0)")
for e in (0.3, 0.1, 0.03):
    for n in (250, 500, 1000, 2000):
        v = np.array([Y(diamond(n), e) for _ in range(12)])
        print(f"eps = {e:4.2f}  n = {n:5d}: Y mean {v.mean():10.1f}  sd {v.std(ddof=1):8.1f}  sd/sqrt(n) {v.std(ddof=1)/np.sqrt(n):6.2f}  sd/n {v.std(ddof=1)/n:6.3f}", flush=True)
