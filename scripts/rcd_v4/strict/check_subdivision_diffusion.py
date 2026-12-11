"""Finite checks for RCD_SPEC §57 on the tetrahedron dual graph."""
from collections import Counter, defaultdict
from itertools import combinations, product

import numpy as np

from check_two_move_shape import periodic_present, point_cost
from drc_moves import Present


def dual_spectrum(tets):
    faces = defaultdict(list)
    for i, tet in enumerate(sorted(tets)):
        for face in combinations(tet, 3):
            faces[face].append(i)
    lap = np.eye(len(tets))
    for incident in faces.values():
        i, j = incident
        lap[i, j] -= .25
        lap[j, i] -= .25
    assert np.allclose(lap.sum(axis=1), 0)
    return np.linalg.eigvalsh(lap)


def verify_spectra():
    sides = (3, 3, 3)
    present, _ = periodic_present(sides)
    tets = sorted(present.tets)
    base = dual_spectrum(tets)
    grid = np.sort([sum(1-np.cos(2*np.pi*k/3) for k in q)/3
                    for q in product(range(3), repeat=3)])
    tol = 1e-10
    assert np.all(base[:len(grid)] <= grid/2 + tol)
    assert np.all(base[:len(grid)] >= grid/(12+4*grid) - tol)
    assert base[len(grid)] >= .25 - tol
    for stride in (7, 2, 1):
        children = set(tets)
        for i, tet in enumerate(tets[::stride], start=present.nv):
            children.remove(tet)
            children.update(face+(i,) for face in combinations(tet, 3))
        fine = dual_spectrum(children)
        assert np.all(fine[:len(base)] <= base+tol)
        assert np.all(fine[:len(base)] >= base/(12+base)-tol)
        assert fine[len(base)] >= 1-tol


def verify_move_costs():
    base, _ = periodic_present((4, 4, 4))
    selection = sorted(base.tets)[:15]

    def overlap(tets):
        counts = Counter(v for tet in tets for v in tet)
        return sum(n*(n-1)//2 for n in counts.values())

    pair_count = overlap(selection)
    assert overlap(base.tets-set(selection)) == 276*base.nv - 92*len(selection) + pair_count
    for order in (selection, reversed(selection)):
        child = Present(base.tets, base.nv)
        total = 0
        for tet in order:
            total += point_cost(child, tet)
            child.do14(tet)
        assert total == 44*len(selection) + pair_count


def verify_character_multiplicities(p):
    normals = {(1, x, y) for x, y in product(range(p), repeat=2)}
    normals.update((0, 1, x) for x in range(p))
    normals.add((0, 0, 1))
    counts = Counter()
    for n in normals:
        # Compute the annihilator by testing two independent kernel vectors.
        pivot = next(i for i, x in enumerate(n) if x)
        kernel = []
        for j in range(3):
            if j != pivot:
                v = [0]*3
                v[j], v[pivot] = 1, -n[j]
                kernel.append(v)
        for q in product(range(p), repeat=3):
            if all(sum(x*y for x,y in zip(q, v)) % p == 0 for v in kernel):
                counts[q] += 1
    assert len(counts) == p**3
    assert counts.pop((0,0,0)) == p*p+p+1
    assert set(counts.values()) == {1}


if __name__ == '__main__':
    verify_spectra()
    verify_move_costs()
    for prime in (3, 5, 7):
        verify_character_multiplicities(prime)
    print("Both spectral comparisons and all high-mode floors pass; character multiplicities agree.")
