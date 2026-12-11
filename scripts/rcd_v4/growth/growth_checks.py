# Exact checks for spec 44 (the growth reading: distinctions noticed one at a time).
#
# 1. FA's rule  P(next | C) = e^{RCD(C')} / Z(C)  over all children C' of C (one new distinction,
#    whose past is any down-set of C), with RCD a function of the unlabeled order.
#    Claim: histories that differ only in the order of noticing get equal probability for every
#    final order  <=>  Z depends only on the number of distinctions.  Then P_n(C) = L(C) e^{RCD(C)} / Lambda_n,
#    with L(C) the number of noticing orders (linear extensions) of C.
# 2. Transitive percolation is this rule with RCD = (direct relations) ln p + (unrelated pairs) ln q, Z = 1.
# 3. Noticing-order entropy: ln L for the 2D light-cone grid (exact, hook lengths) against an antichain.
import itertools, math, random
from collections import defaultdict

def downsets(past):
    # past[i] = frozenset of all elements below i (transitively closed). Down-sets of the order.
    n = len(past); out = []
    for mask in range(1 << n):
        S = {i for i in range(n) if mask >> i & 1}
        if all(past[i] <= S for i in S): out.append(frozenset(S))
    return out

def canon(past):
    n = len(past); rel = [(j, i) for i in range(n) for j in past[i]]
    best = None
    for perm in itertools.permutations(range(n)):
        key = tuple(sorted((perm[a], perm[b]) for a, b in rel))
        if best is None or key < best: best = key
    return (n, best)

def grow(nmax):
    # all naturally labelled orders (labelled histories) up to nmax, as tuples of pasts
    level = [()]; out = {0: level}
    for n in range(1, nmax + 1):
        nxt = []
        for C in level:
            for D in downsets(list(C)):
                nxt.append(C + (D,))
        out[n] = nxt; level = nxt
    return out

def links_unrelated(C):
    n = len(C); rel = sum(len(p) for p in C)
    links = sum(1 for i in range(n) for j in C[i] if not any(j in C[k] for k in C[i]))
    return links, n * (n - 1) // 2 - rel

def history_prob(C, rcd):
    # probability of the labelled history C under FA's rule with potential rcd(class)
    pr = 1.0
    for k in range(len(C)):
        P = C[:k]; Z = sum(math.exp(rcd(canon(P + (D,)))) for D in downsets(list(P)))
        pr *= math.exp(rcd(canon(C[:k + 1]))) / Z
    return pr

N = 5
H = grow(N)
classes = defaultdict(list)
for C in H[N]: classes[canon(C)].append(C)
print(f"n = {N}: {len(H[N])} labelled histories, {len(classes)} orders")

rng = random.Random(1); table = {}
def rcd_random(key):
    if key not in table: table[key] = rng.uniform(-1, 1)
    return table[key]
spread = max(max(v) / min(v) - 1 for v in ({history_prob(C, rcd_random) for C in cl} for cl in classes.values()))
print(f"random RCD: largest relative spread of history probability within one order = {spread:.3f}  (not covariant)")

p, q = 0.3, 0.7
def rcd_perc(key):
    n, rel = key
    past = [frozenset(a for a, b in rel if b == i) for i in range(n)]
    l, u = links_unrelated(past); return l * math.log(p) + u * math.log(q)
Zs = {round(sum(math.exp(rcd_perc(canon(C + (D,))) - rcd_perc(canon(C))) for D in downsets(list(C))), 12) for k in range(N) for C in H[k]}
spread = max(max(v) / min(v) - 1 for v in ({history_prob(C, rcd_perc) for C in cl} for cl in classes.values()))
total = sum(history_prob(C, rcd_perc) for C in H[N])
worst = max(abs(sum(history_prob(C, rcd_perc) for C in cl) - len(cl) * math.exp(rcd_perc(k))) for k, cl in classes.items())
print(f"percolation RCD: Z values {sorted(Zs)}; spread within an order {spread:.1e}; total probability {total:.12f}; "
      f"max |P(order) - L(order) e^RCD| = {worst:.1e}")

# 3. ordering entropy
def lnL_grid(m):   # number of linear extensions of the m x m light-cone grid = square standard Young tableaux
    n = m * m
    return math.lgamma(n + 1) - sum(math.log(i + j - 1) for i in range(1, m + 1) for j in range(1, m + 1))
def lnL_bruteforce(past):
    n = len(past); f = {frozenset(): 1}
    for S in sorted(downsets(past), key=len):
        if S: f[S] = sum(f[S - {x}] for x in S if not any(x in past[y] for y in S))
    return math.log(f[frozenset(range(n))])
grid3 = [frozenset((a, b) for a in range(3) for b in range(3) if (a <= i and b <= j) and (a, b) != (i, j)) for i in range(3) for j in range(3)]
idx = {(i, j): 3 * i + j for i in range(3) for j in range(3)}
grid3 = [frozenset(idx[x] for x in s) for s in grid3]
print(f"hook-length check, 3x3 grid: formula {math.exp(lnL_grid(3)):.0f}, brute force {math.exp(lnL_bruteforce(grid3)):.0f}")
print("2D light-cone grid vs antichain (n = m^2):  ln L / (n ln n)   and the gap  [ln n! - ln L_grid] / (n ln n)")
for m in (10, 30, 100, 300):
    n = m * m; g = lnL_grid(m); a = math.lgamma(n + 1)
    print(f"  m = {m:4d}  n = {n:6d}   grid {g / (n * math.log(n)):.3f}   antichain {a / (n * math.log(n)):.3f}   gap {(a - g) / (n * math.log(n)):.3f}")
