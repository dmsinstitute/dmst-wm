# Exact checks for spec 44.7-44.8: gravity's causal-set action (4D Benincasa-Dowker, S = n - N0 + 9 N1 - 16 N2 + 8 N3,
# N_k = related pairs with exactly k elements between) on the orders that outnumber spacetime-like ones.
#  (a) S grows like -n^2/8 on three-layer (Kleitman-Rothschild) orders and like +9 n^2/4 on "bow-tie" orders,
#      so with real weights e^{+-beta S} some non-spacetime order wins for either sign.
#  (b) With complex weights e^{i beta S}, the sum over ALL three-layer orders with given layer sizes, computed exactly,
#      against the large-n form e^{i beta n} (1 + e^{-i beta})^P, P = |A||B| + |B||C|.
import itertools, math, cmath, random
import numpy as np

def bd_action(rel):
    # rel: n x n boolean matrix, rel[i,j] = i < j in the order (transitively closed)
    R = rel.astype(np.int64); between = R @ R          # between[i,j] = # elements strictly between i and j
    k = between[rel]
    return rel.shape[0] - np.sum(k == 0) + 9 * np.sum(k == 1) - 16 * np.sum(k == 2) + 8 * np.sum(k == 3)

def closure(rel):
    R = rel.copy()
    while True:
        R2 = R | ((R.astype(np.int64) @ R.astype(np.int64)) > 0)
        if (R2 == R).all(): return R
        R = R2

def three_layer(a, b, c, AB, BC):
    n = a + b + c; rel = np.zeros((n, n), bool)
    rel[:a, a:a + b] = AB; rel[a:a + b, a + b:] = BC
    rel[:a, a + b:] = (AB.astype(int) @ BC.astype(int)) > 0
    return rel

rng = np.random.default_rng(0)
print("(a) action per n^2:")
for n in (40, 80, 160, 320):
    a, b = n // 4, n // 2
    S_kr = np.mean([bd_action(three_layer(a, b, a, rng.random((a, b)) < .5, rng.random((b, a)) < .5)) for _ in range(3)])
    h = n // 2 - 1      # bow-tie: h minimal elements below one middle element below h maximal ones (n = 2h + 1 + 1 isolated)
    rel = np.zeros((n, n), bool); rel[:h, h] = True; rel[h, h + 1:2 * h + 1] = True; rel = closure(rel)
    chain = np.triu(np.ones((n, n), bool), 1)
    print(f"  n = {n:4d}  three-layer (random) {S_kr / n**2:+.4f}   bow-tie {bd_action(rel) / n**2:+.4f}   "
          f"chain {bd_action(chain) / n:+.3f} per point   antichain {bd_action(np.zeros((n, n), bool)) / n:+.3f} per point")
print("   large-n values: three-layer -1/8 = -0.125, bow-tie +9/4 = +2.25 (per n^2)")

print("(b) sum over all three-layer orders of e^{i beta S}, exact, against e^{i beta n}(1+e^{-i beta})^P:")
for (a, b, c) in ((2, 4, 2), (2, 6, 2), (3, 6, 3)):
    P = a * b + b * c; n = a + b + c
    if P > 22:          # too many to list: exact sum by sampling is not exact; skip
        continue
    acts = []
    for bits in range(1 << P):
        m = np.array([(bits >> i) & 1 for i in range(P)], bool)
        AB = m[:a * b].reshape(a, b); BC = m[a * b:].reshape(b, c)
        acts.append(bd_action(three_layer(a, b, c, AB, BC)))
    acts = np.array(acts)
    for beta in (math.pi / 2, 2 * math.pi / 3, math.pi):
        exact = np.exp(1j * beta * acts).sum(); approx = cmath.exp(1j * beta * n) * (1 + cmath.exp(-1j * beta)) ** P
        print(f"  layers {a},{b},{c} (P = {P}, {1 << P} orders)  beta = {beta:.3f}:  |sum| / count = {abs(exact) / len(acts):.2e}"
              f"   large-n form {abs(approx) / len(acts):.2e}   |cos(beta/2)|^P = {abs(math.cos(beta / 2)) ** P:.2e}")

print("(c) exact sum over all three-layer orders with small outer layers and a growing middle layer (transfer over middle elements):")
def layer_sum(a, B, c, beta):
    # state: capped matrix k[a][c] in {0..4} (4 = 'four or more' middle elements between); amplitude complex
    pairs = a * c; states = {tuple([0] * pairs): 1.0 + 0j}
    for _ in range(B):
        new = {}
        for st, amp in states.items():
            for x in range(1 << a):
                for y in range(1 << c):
                    ph = amp * cmath.exp(-1j * beta * (bin(x).count("1") + bin(y).count("1")))   # each relation to the middle element is a link: -1 in S
                    k = list(st)
                    for i in range(a):
                        if x >> i & 1:
                            for j in range(c):
                                if y >> j & 1: k[i * c + j] = min(4, k[i * c + j] + 1)
                    t = tuple(k); new[t] = new.get(t, 0) + ph
        states = new
    f = {0: 0, 1: 9, 2: -16, 3: 8, 4: 0}
    n = a + B + c
    return sum(amp * cmath.exp(1j * beta * (n + sum(f[v] for v in st))) for st, amp in states.items())
for beta in (math.pi / 2, 2 * math.pi / 3, math.pi):
    row = []
    for B in (4, 8, 16, 32, 64):
        P = 4 * B; s = layer_sum(2, B, 2, beta)
        row.append(f"B={B}: {abs(s) / 2**P:.1e} (cos^P {abs(math.cos(beta / 2))**P:.1e})")
    print(f"  layers 2,B,2  beta = {beta:.3f}:  |sum|/count  " + "   ".join(row))
