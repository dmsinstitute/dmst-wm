"""Deterministic checks for the lifetime law, clock positivity and excursion sum."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, exp, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

from verify_rcd_curvature_vertex import moves


def check_cap_eight():
    # In the 5-tet and 8-tet spheres each individual tetrahedron is equivalent.
    parent = set(combinations(range(5), 4))
    child = next(moves(parent, 5))[0]
    keep = []
    exits = []
    for present in (parent, child):
        enabled = [s for s, _, _ in moves(present, 6) if len(s) <= 8]
        mark = min(present)
        keep.append(sum(mark in successor for successor in enabled))
        exits.append(len(enabled))
    assert keep == [4, 1] and exits == [5, 2]
    lam = 0.5
    rate = lam*np.array([5, 8])
    p = np.array([[0, keep[0]/exits[0]], [keep[1]/exits[1], 0]])
    a = np.diag(rate) @ (np.eye(2)-p)
    entrance = np.array([0.2, 0.8])
    ones = np.ones(2)
    first = entrance @ np.linalg.solve(a, ones)
    second = 2*entrance @ np.linalg.solve(a, np.linalg.solve(a, ones))
    assert np.isclose(first, 2/(5*lam))
    spectral_rates, vectors = np.linalg.eigh(a)
    weights = spectral_rates*(vectors.T @ ones)**2 / sum(a @ ones)
    for t in [0, 0.7, 4.0]:
        np.testing.assert_allclose(entrance @ expm(-t*a) @ ones, weights @ np.exp(-t*spectral_rates))
    for n in range(12):
        np.testing.assert_allclose(entrance @ np.linalg.matrix_power(p, 2*n) @ ones, 0.4**n)
    mean_ticks = entrance @ np.linalg.solve(np.eye(2)-p, ones)
    print('cap 8: clock mean, CV, rank mean:', first, sqrt(second-first**2)/first, mean_ticks)


def check_reflection():
    # Boundary of 4D cross-polytope. Nodes are the two signed choices per axis.
    seed = {tuple(2*i+j for i,j in enumerate(signs)) for signs in product(range(2), repeat=4)}
    child = next(s for s, _, _ in moves(seed, 8) if len(s)==19)
    back = [s for s, _, _ in moves(child, 9) if len(s)==16]
    assert back == [seed]
    ages = np.array([0.7, 1.2])
    mu = 0.4
    k = np.exp(-4*mu*(ages[:, None]+ages[None, :]-1)**2)
    np.testing.assert_allclose(k[0,1]**2/(k[0,0]*k[1,1]), exp(8*mu*(ages[0]-ages[1])**2))
    assert np.linalg.det(k)<0
    assert (Fraction(9,16)-Fraction(1,32))**2-Fraction(1,32)>Fraction(1,4)
    print('one subdivision, one inverse: cut-kernel determinant', np.linalg.det(k))


def egf_product(a, b, max_degree):
    return [sum(comb(i,j)*a[j]*b[i-j] for j in range(i+1)) for i in range(max_degree+1)]


def check_tree_kernel():
    # Direct walk on ordered leaf partitions. An internal node can be erased
    # only when its four immediate children are all unsplit.
    base = frozenset({()})
    distribution = Counter({base: 1})
    observed = [1]
    for step in range(1, 9):
        nxt = Counter()
        for tree, ways in distribution.items():
            if len(tree)//3 < 8-step+1:
                for leaf in tree:
                    children = {leaf+(i,) for i in range(4)}
                    nxt[(tree-{leaf}) | children] += ways
            for parent in {leaf[:-1] for leaf in tree if leaf}:
                children = {parent+(i,) for i in range(4)}
                if children <= tree:
                    nxt[(tree-children) | {parent}] += ways
        distribution = nxt
        observed.append(nxt[base])
    coefficients = [1, 0]
    for n in range(7):
        square = egf_product(coefficients, coefficients, n)
        fourth = egf_product(square, square, n)
        coefficients.append(sum(fourth[j]*coefficients[n-j] for j in range(n+1)))
    assert observed == coefficients
    print('ordered return path counts through eight events:', observed)


def check_midpoint_insertion():
    # Integrate the actual ratio over the rectangle used in the duration bound.
    mu, ell, lam, r, d, t = 0.2, 1.0, 0.5, 0.7, 0.25, 6.0
    birth, burial = -0.3, t+0.1
    def ratio(u, delta):
        left, right = u-birth, burial-u-delta
        original = (burial-birth-ell)**2
        modified = (left-ell)**2+(right-ell)**2+4*(delta-ell)**2
        saved = 2*left*right+2*delta*(left+right)-3*delta**2+6*ell*delta-5*ell**2
        np.testing.assert_allclose(saved, original-modified)
        return r*r*exp(mu*(original-modified)-3*lam*delta)
    actual = quad(lambda u: quad(lambda delta: ratio(u, delta), d, 2*d)[0],
                  t/2-d, t/2)[0]
    guaranteed = r*r*d*d*exp(-6*lam*d+mu*(2*(t/2-2*d)**2-12*d*d-5*ell*ell))
    assert actual >= guaranteed
    # Independent one-excursion Gaussian elimination for both stencils.
    data = np.array([-0.8, 0.1, 1.0, -0.5])
    outer = sum((a-b)**2 for a,b in combinations(data, 2))
    for stiffness, incidence in [(0.7, 1), (0.9, 0)]:
        integral = quad(lambda x: exp(-stiffness*(sum((x-data)**2)+incidence*outer)),
                        -np.inf, np.inf)[0]
        kernel = sqrt(np.pi/(4*stiffness))*exp(-stiffness*(0.25+incidence)*outer)
        np.testing.assert_allclose(integral, kernel)
    print('midpoint insertion integral and guaranteed lower bound:', actual, guaranteed)


def check_sphere_exception():
    # Parent 0123 can be recreated from the exterior while the apex 5 survives.
    parent = tuple(range(4))
    seed = set(combinations(range(5), 4))
    def split(present, apex):
        return (present-{parent}) | {tuple(sorted(face+(apex,))) for face in combinations(parent, 3)}
    def collapse(present, apex):
        return {tet for tet in present if apex not in tet} | {parent}
    a = split(seed, 5)
    b = collapse(a, 4)
    c = split(b, 6)
    d = collapse(c, 5)
    for present, target, fresh in [(seed,a,5),(a,b,6),(b,c,6),(c,d,7)]:
        assert any(s==target for s, _, _ in moves(present, fresh))
    assert parent in b
    assert not any(len(s)==2 for s, _,_ in moves(seed, 7))
    print('sphere exception: legal volumes', [len(x) for x in (seed,a,b,c,d)])


if __name__ == '__main__':
    check_cap_eight()
    check_reflection()
    check_tree_kernel()
    check_midpoint_insertion()
    check_sphere_exception()
