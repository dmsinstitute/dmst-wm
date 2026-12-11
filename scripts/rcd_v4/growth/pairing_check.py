# Spec 46.1: which pairing of histories (Q6) is consistent with amplitudes that sum to 1 at each step (Q3) and with
# covariance (Q4). Exact, over all labelled growth histories up to n = 5.
#  (a) Complex percolation (amplitude p^(links of the new element) q^(earlier elements not below it), q = 1 - p, p complex)
#      is covariant with Z = 1. Under "pair histories that end in the same structure" the total measure is not 1 and the
#      measure of a fixed event changes with the stage at which it is evaluated. Under "pair all histories of the same
#      length" (amplitude of an event = sum of its histories' amplitudes; measure = |amplitude|^2) the total is 1 and the
#      measure of an event is the same at every later stage.
#  (b) With a covariant amplitude, every history ending in C carries the same phase, so "same structure" pairing gives each
#      n-order the same measure whatever the action: the phases e^{i theta S} never act.
import itertools, cmath
from collections import defaultdict

def downsets(past):
    n = len(past); out = []
    for mask in range(1 << n):
        S = frozenset(i for i in range(n) if mask >> i & 1)
        if all(past[i] <= S for i in S): out.append(S)
    return out

def canon(past):
    n = len(past); rel = [(j, i) for i in range(n) for j in past[i]]
    return (n, min(tuple(sorted((perm[a], perm[b]) for a, b in rel)) for perm in itertools.permutations(range(n))))

p = 0.5 + 0.6j; q = 1 - p
hist = {(): 1.0 + 0j}; stage = {0: hist}
for n in range(1, 6):
    new = {}
    for C, a in hist.items():
        for D in downsets(list(C)):
            maxD = [x for x in D if not any(x in C[y] for y in D)]
            new[C + (D,)] = a * p ** len(maxD) * q ** (len(C) - len(D))
    hist = new; stage[n] = hist

def same_structure(hs, event=lambda h: True):
    amp = defaultdict(complex)
    for h, a in hs.items():
        if event(h): amp[canon(list(h))] += a
    return sum(abs(v) ** 2 for v in amp.values())

def full(hs, event=lambda h: True):
    return abs(sum(a for h, a in hs.items() if event(h))) ** 2

print("(a) complex percolation, p = 0.5 + 0.6i")
for n in range(1, 6):
    print(f"  n = {n}: total measure, same-structure pairing {same_structure(stage[n]):.4f}   all-history pairing {full(stage[n]):.4f}")
chain3 = lambda h: canon([frozenset(s) for s in h[:3]]) == canon([frozenset(), frozenset({0}), frozenset({0, 1})])
for n in (3, 4, 5):
    print(f"  event 'the first three distinctions form a chain', evaluated at n = {n}: same-structure {same_structure(stage[n], chain3):.4f}"
          f"   all-history {full(stage[n], chain3):.4f}   (|p|^4 = {abs(p) ** 4:.4f})")

print("(b) fixed n = 5, covariant amplitude e^{i theta S(C)}/Lambda per order (S = 4D Benincasa-Dowker action)")
orders = {}
for h in stage[5]:
    k = canon(list(h))
    if k not in orders: orders[k] = list(h)
def bd(past):
    n = len(past); S = n
    for i in range(n):
        for j in past[i]:
            m = sum(1 for x in range(n) if j in past[x] and x in past[i])
            S += {0: -1, 1: 9, 2: -16, 3: 8}.get(m, 0)
    return S
acts = {k: bd(v) for k, v in orders.items()}
for theta in (0.5, 2.0):
    Lam = sum(cmath.exp(1j * theta * s) for s in acts.values())
    ss = {k: 1 / abs(Lam) ** 2 for k in acts}                    # same-structure: |e^{i theta S}/Lambda|^2 for each order
    fu = {k: abs(cmath.exp(1j * theta * s) / Lam) ** 2 for k, s in acts.items()}
    neg = [k for k, s in acts.items() if s < 0]                    # event: the order has negative action
    print(f"  theta = {theta}: {len(acts)} orders. same-structure: every order gets {1 / abs(Lam) ** 2:.4f}, total {sum(ss.values()):.3f},"
          f" event 'S < 0' ({len(neg)} orders) {len(neg) / abs(Lam) ** 2:.3f} = {len(neg)} x one order;"
          f"  all-history: total {abs(sum(cmath.exp(1j * theta * s) for s in acts.values()) / Lam) ** 2:.3f},"
          f" event 'S < 0' {abs(sum(cmath.exp(1j * theta * acts[k]) for k in neg) / Lam) ** 2:.3f}")
