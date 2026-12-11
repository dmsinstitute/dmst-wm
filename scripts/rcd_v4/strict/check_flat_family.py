"""Verify the symmetry-adjusted shape counts and lattice ball from RCD_SPEC §55."""
from collections import Counter
from fractions import Fraction
from itertools import product

from check_shape_reversal import root_actions


def projective(v, p):
    inverse = pow(next(x % p for x in v if x % p), -1, p)
    return tuple(inverse*x % p for x in v)


def verify_family(p, actions):
    normals = {(1, x, y) for x, y in product(range(p), repeat=2)}
    normals.update((0, 1, x) for x in range(p))
    normals.add((0, 0, 1))
    axes = list(product((0, 1), repeat=3))[1:]
    incidence = {n: sum(sum(a*b for a, b in zip(n, axis)) % p == 0 for axis in axes)
                 for n in normals}
    counts = Counter(incidence.values())
    assert [counts[j] for j in range(4)] == [(p-3)**2, 7*p-17, 3, 6]

    remaining = normals.copy()
    masses = Counter()
    while remaining:
        n = next(iter(remaining))
        images = [projective(tuple(sum(a*b for a, b in zip(n, col)) for col in M), p)
                  for M in actions]
        orbit = set(images)
        assert {incidence[x] for x in orbit} == {incidence[n]}
        assert orbit <= remaining
        remaining -= orbit
        masses[incidence[n]] += Fraction(1, images.count(n))
    assert all(48*masses[j] == counts[j] for j in range(4))


def verify_ball():
    from check_local_shape import STEPS
    ball = {(0, 0, 0)}
    for r in range(1, 9):
        ball |= {tuple(a+b for a, b in zip(x, step)) for x in ball for step in STEPS}
        assert len(ball) == (r+1)**4-r**4
        assert all(max(0, *x)-min(0, *x) <= r for x in ball)


if __name__ == '__main__':
    actions = root_actions()
    for prime in (3, 5, 7, 13, 31):
        verify_family(prime, actions)
    verify_ball()
    print("All incidence and inverse-stabilizer counts agree for five primes. Ball volumes agree through radius 8.")
