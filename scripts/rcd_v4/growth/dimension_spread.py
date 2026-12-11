# Spec 45.7: does the long-range 4D action select 4D? Spread of Y over orders sprinkled into flat d-dimensional
# causal diamonds, d = 2..5 (same action for all: the 4D long-range form of Q5). A spread growing like n means the
# class cancels (loss e^{-O(n^2)}); like sqrt(n) means it survives (loss e^{-O(n)}).
import numpy as np, sys
rng = np.random.default_rng(11)
def diamond(n, d):
    pts = []
    while len(pts) < n:
        x = rng.uniform(-1, 1, (8 * n, d))
        ok = np.abs(x[:, 0]) + np.linalg.norm(x[:, 1:], axis=1) < 1
        pts.extend(x[ok][: n - len(pts)])
    return np.array(pts)
def f(k, e):
    k = k.astype(np.float64)
    return (1 - e) ** k * (1 - 9 * e * k / (1 - e) + 8 * e**2 * k * (k - 1) / (1 - e) ** 2 - 4 * e**3 * k * (k - 1) * (k - 2) / (3 * (1 - e) ** 3))
def Y(p, e):
    dt = p[None, :, 0] - p[:, None, 0]; dx = np.linalg.norm(p[None, :, 1:] - p[:, None, 1:], axis=2)
    R = ((dt > 0) & (dt > dx)).astype(np.float32); k = (R @ R)[R > 0].astype(np.int64)
    return len(p) / e - f(k, e).sum()
e = float(sys.argv[1]) if len(sys.argv) > 1 else 0.1
for d in (2, 3, 4, 5):
    out = []
    for n in (250, 500, 1000, 2000):
        v = np.array([Y(diamond(n, d), e) for _ in range(12)])
        out.append((n, v.mean(), v.std(ddof=1)))
    s = "  ".join(f"n={n}: mean {m:9.0f} sd {sd:7.0f} (sd/sqrt n {sd/np.sqrt(n):5.1f}, sd/n {sd/n:5.2f})" for n, m, sd in out)
    print(f"eps={e} d={d}: {s}", flush=True)
