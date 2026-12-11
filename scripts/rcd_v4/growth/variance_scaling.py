# Spec 46: how the spread of the action over spacetime-like orders grows with size, measured with many samples and
# up to n = 8,000, against the derived leading term. Orders are sprinkled (exactly n points) into flat d-dim causal
# diamonds, d = 2..5; the action is the 4D Benincasa-Dowker form of Q5 at several ranges eps (eps = 1 is the short form).
# For every sample we store Y(eps) and V2(eps) = sum over related pairs of g(eps*mu)^2, where mu = n*(tau/2)^d is the
# expected number of points between the pair and g(x) = e^-x (1 - 9x + 8x^2 - 4x^3/3) is the Poisson mean of f.
# V2 is the second-order (pair) term of the exact Poisson variance expansion, and D(eps) = sum over related pairs of
# f(k, eps)^2 estimates all terms of single pairs (spec 46.3 derives that in 4D both grow like n^1.5).
# Usage: python3 variance_scaling.py D N SAMPLES SEED   (appends one line per sample to out/vs_dD_nN.txt:
#        Y for each eps, then V2 for each eps, then D for each eps, then the number of related pairs)
import sys, time, numpy as np
d, n, samples, seed = (int(a) for a in sys.argv[1:5])
EPS = (1.0, 0.3, 0.1, 0.03, 0.01)
rng = np.random.default_rng(seed)

def diamond(n, d):
    pts = []
    while sum(len(p) for p in pts) < n:
        x = rng.uniform(-1, 1, (4 * n, d))
        pts.append(x[np.abs(x[:, 0]) + np.linalg.norm(x[:, 1:], axis=1) < 1])
    return np.concatenate(pts)[:n]

def f(k, e):
    if e == 1.0:
        out = np.zeros(len(k)); out[k == 0] = 1; out[k == 1] = -9; out[k == 2] = 16; out[k == 3] = -8
        return out
    k = k.astype(np.float64); r = e / (1 - e)
    return (1 - e) ** k * (1 - 9 * r * k + 8 * r**2 * k * (k - 1) - 4 * r**3 * k * (k - 1) * (k - 2) / 3)

def g(x):
    return np.exp(-x) * (1 - 9 * x + 8 * x**2 - 4 * x**3 / 3)

def sample():
    p = diamond(n, d); p = p[np.argsort(p[:, 0])]          # time-sorted: relations only i < j
    t, x = p[:, 0], p[:, 1:]
    R = np.zeros((n, n), np.float32); tau2_all = []; B = 1000
    for a in range(0, n, B):
        dt = t[None, :] - t[a:a + B, None]
        dx2 = ((x[None, :, :] - x[a:a + B, None, :]) ** 2).sum(axis=2)
        s2 = dt * dt - dx2
        m = (dt > 0) & (s2 > 0)
        R[a:a + B] = m
        tau2_all.append(s2[m])
    k = (R @ R)[R > 0].astype(np.int64)                      # same row-major order as the boolean masks above
    mu = n * (np.concatenate(tau2_all) / 4.0) ** (d / 2)     # expected number of points between: n * (tau/2)^d
    Y = [n / e - f(k, e).sum() if e < 1 else n - f(k, e).sum() for e in EPS]
    V2 = [(g(e * mu) ** 2).sum() for e in EPS]
    D = [(f(k, e) ** 2).sum() for e in EPS]
    return Y, V2, D, len(k)

with open(f"out/vs_d{d}_n{n}.txt", "a") as fh:
    t0 = time.time()
    for s in range(samples):
        Y, V2, D, npairs = sample()
        fh.write(" ".join(f"{v:.6f}" for v in Y + V2 + D) + f" {npairs}\n"); fh.flush()
    print(f"d={d} n={n} samples={samples} time {time.time() - t0:.1f}s", flush=True)
