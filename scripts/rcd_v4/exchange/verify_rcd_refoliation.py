"""Exact finite checks for the local RCD clock and refoliation calculation."""
from collections import Counter
from itertools import combinations, permutations
from math import prod

import sympy as s


def boundary(tetrahedra):
    incidence = Counter(frozenset(face) for tetra in tetrahedra
                        for face in combinations(tetra, 3))
    assert all(count in (1, 2) for count in incidence.values())
    return {face for face, count in incidence.items() if count == 1}


def advance(present, simplex):
    """Return the next slice and number of inputs, or None for an illegal move."""
    inputs = {tetra for tetra in present if tetra < simplex}
    if len(inputs) not in range(1, 5):
        return None
    removed = frozenset.intersection(*inputs)
    created = simplex - removed
    if inputs != {tetra for tetra in present if removed <= tetra}:
        return None
    if any(created <= tetra for tetra in present):
        return None
    result = (present - inputs) | {simplex - {vertex} for vertex in removed}
    assert not boundary(result)
    return result, len(inputs)


def shellings(start, end, vertices, omitted):
    results = []
    for order in permutations(omitted):
        present = start
        counts = [len(start)]
        vertices_used = [len(set.union(set(), *start))]
        kinds = []
        for index in order:
            update = advance(present, vertices - {index})
            if update is None:
                break
            present, kind = update
            kinds.append(kind)
            counts.append(len(present))
            vertices_used.append(len(set.union(set(), *present)))
        else:
            assert present == end
            results.append((order, counts, vertices_used, kinds))
    return results


def check_fillings():
    vertices = frozenset(range(6))
    outer = {vertices - {i, j} for i in range(3) for j in range(3, 6)}
    past = {vertices - {0, 3}, vertices - {0, 4}}
    future = outer - past
    assert boundary(past) == boundary(future)
    cap = {face | {6} for face in boundary(past)}
    start, end = past | cap, future | cap
    assert not boundary(start) and not boundary(end)
    left = shellings(start, end, vertices, range(3))
    right = shellings(start, end, vertices, range(3, 6))
    assert [row[0] for row in left] == [(0, 1, 2), (0, 2, 1)]
    assert [row[0] for row in right] == [(3, 4, 5), (4, 3, 5)]
    p, rate, a, b, rho = s.symbols('p lambda a b rho')
    u = s.symbols('u', positive=True)
    def kernel(rows, alpha=1, beta=1):
        total = 0
        for order, sizes, points, kinds in rows:
            weight = prod(a if k == 1 else b for k in kinds)
            transport = prod(alpha if k == 1 else beta
                             for i, k in zip(order, kinds) if i != 5)
            total += weight * transport / prod(
                p + rate * (n - rho * v) for n, v in zip(sizes, points))
        return total
    ratio = s.factor(kernel(left) / kernel(right))
    assert s.simplify(ratio - (p + rate*(11-7*rho))/(p + rate*(9-6*rho))) == 0
    print('Clock kernel ratio', ratio.subs(rho, 0))
    for rows, expected in [(left, (5, 5)), (right, (4, 3))]:
        for (alpha, beta), exponent in zip([(u**3, u), (u, u**2)], expected):
            assert s.simplify(kernel(rows, alpha, beta)/kernel(rows) - u**exponent) == 0
        print('Orders, sizes, point counts, move input counts:', rows)
        print('Probe correlation powers:', expected)

    # Quadratic boundary matter insertions. All vertex values in the patch
    # are fixed by one or both external slices.
    def edges(facets):
        return {frozenset(pair) for face in facets for pair in combinations(face, 2)}

    def edge_counts(order):
        present = start
        active, changed = Counter(), Counter()
        for i in order:
            simplex = vertices - {i}
            successor, _ = advance(present, simplex)
            active.update(edges([simplex]))
            changed.update(edges(present) ^ edges(successor))
            present = successor
        return active, changed

    left_counts = edge_counts(left[0][0])
    right_counts = edge_counts(right[0][0])
    assert all(edge_counts(row[0]) == left_counts for row in left)
    assert all(edge_counts(row[0]) == right_counts for row in right)
    assert left_counts[1] == right_counts[1] and left_counts[1]
    x, y = s.symbols('x y')
    values = [x, -x, 0, y, -y, 0]
    delta = 0
    for i, j in combinations(range(6), 2):
        edge = frozenset((i, j))
        count = left_counts[0][edge] - right_counts[0][edge]
        assert count == (2 if i >= 3 else -2 if j < 3 else 0)
        delta += count*(values[i]-values[j])**2
    assert s.expand(delta) == 12*(y**2-x**2)
    print('Difference in the incidence probe quadratic form:', s.expand(delta))
    # A second choice of past on the same 3-to-3 boundary.
    past = {vertices - {0, j} for j in range(3, 6)}
    future = outer - past
    assert boundary(past) == boundary(future)
    cap = {face | {6} for face in boundary(past)}
    left = shellings(past | cap, future | cap, vertices, range(3))
    right = shellings(past | cap, future | cap, vertices, range(3, 6))
    assert len(left) == 2 and len(right) == 6
    assert all(sorted(kinds) == [1, 2, 3] for _, _, _, kinds in left + right)
    ratio = s.factor((kernel(left)/kernel(right)).subs(rho, 0))
    assert s.simplify(ratio - (p+12*rate)*(p+13*rate) /
                      (3*(p+8*rate)*(p+11*rate))) == 0
    print('Second boundary ratio', ratio)


def check_nested():
    vertices = frozenset(range(4))
    start = {vertices} | {(vertices - {v}) | {6} for v in vertices}
    first, kind = advance(start, vertices | {4})
    assert kind == 1
    coords = [s.zeros(3, 1), *[s.eye(3)[:, i] for i in range(3)]]
    center = sum(coords, s.zeros(3, 1))/4
    shifts = []
    for i, point in enumerate(coords):
        child = (vertices - {i}) | {4}
        final, kind = advance(first, child | {5})
        assert kind == 1 and len(final) == len(start) + 6
        shifts.append((center-point)/4)
    assert sum(shifts, s.zeros(3, 1)) == s.zeros(3, 1)
    tensor = sum((d*d.T for d in shifts), s.zeros(3))
    n, m, f = s.symbols('N M F')
    dn, dm, df = [s.Matrix(s.symbols(name + '0:3')) for name in ('n','m','f')]
    lhs = sum((n*(m+dm.dot(d))-m*(n+dn.dot(d)))*(f+df.dot(d)) for d in shifts)
    assert s.expand(lhs - ((n*dm-m*dn).T*tensor*df)[0]) == 0
    assert tensor.is_positive_definite
    assert shifts[3][2] == -s.Rational(3,16)
    print('Nested shift tensor (unit coordinate simplex)', tensor)


if __name__ == '__main__':
    check_nested()
    check_fillings()
