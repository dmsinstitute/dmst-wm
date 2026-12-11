# Exact check for spec 45.2: in any layered family whose many members come from free relations between
# neighbouring layers, the sum of e^{i beta S} (4D Benincasa-Dowker action, each order once) picks up about a
# factor (1 + e^{-i beta}) per free relation, so the family cancels when |cos(beta/2)| < 1/2.
# Exhaustive over every choice of neighbouring-layer relations (others follow by transitivity), vectorised.
import math, cmath, itertools
import numpy as np

def family_sum(layers, betas, chunk=1 << 16):
    n = sum(layers); off = np.cumsum([0] + list(layers))
    blocks = [(off[i], off[i + 1], off[i + 1], off[i + 2]) for i in range(len(layers) - 1)]
    P = sum((a1 - a0) * (b1 - b0) for a0, a1, b0, b1 in blocks)
    sums = np.zeros(len(betas), complex)
    for start in range(0, 1 << P, chunk):
        idx = np.arange(start, min(start + chunk, 1 << P), dtype=np.int64)
        bits = ((idx[:, None] >> np.arange(P)) & 1).astype(np.int64)
        R = np.zeros((len(idx), n, n), np.int64); k = 0
        for a0, a1, b0, b1 in blocks:
            m = (a1 - a0) * (b1 - b0)
            R[:, a0:a1, b0:b1] = bits[:, k:k + m].reshape(-1, a1 - a0, b1 - b0); k += m
        for _ in range(len(layers)):                      # transitive closure
            R = np.minimum(1, R + np.einsum('bij,bjk->bik', R, R))
        between = np.einsum('bij,bjk->bik', R, R)
        rel = R > 0
        def cnt(v): return ((between == v) & rel).sum(axis=(1, 2))
        S = n - cnt(0) + 9 * cnt(1) - 16 * cnt(2) + 8 * cnt(3)
        for t, beta in enumerate(betas): sums[t] += np.exp(1j * beta * S).sum()
    return P, sums

betas = [math.pi / 2, 2 * math.pi / 3, math.pi]
for layers in ((1, 3, 3, 1), (2, 2, 2, 2), (1, 4, 4, 1), (2, 3, 3, 2), (1, 2, 2, 2, 2, 1)):
    P, sums = family_sum(layers, betas)
    row = "   ".join(f"beta={b:.3f}: |sum|/count {abs(s) / 2**P:.2e} (|cos|^P {abs(math.cos(b / 2))**P:.1e})" for b, s in zip(betas, sums))
    print(f"layers {layers}  free relations P = {P:2d}  orders {2**P:8d}   {row}", flush=True)
