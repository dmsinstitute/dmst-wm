"""Exact legality and lifetime checks for asynchronous sweeps of a flat Kuhn cover."""
from collections import Counter
from itertools import combinations, permutations

AXES = tuple(permutations((0, 1, 2, 3)))


def inversions(p):
    return sum(a > b for a, b in combinations(p, 2))


def layer(length, height):
    # Positions around the cyclic x_2 axis whose consecutive ranks differ by <=2.
    ranks = list(range(0, length, 2)) + list(reversed(range(1, length, 2)))
    permitted = [p for p in AXES if (height - inversions(p)) % 2 == 0]
    for j in sorted(range(length), key=ranks.__getitem__):
        for k in range(length):
            for m in range(length):
                for pair in (p for p in permitted if p < p[::-1]):
                    for p in (pair, pair[::-1]):
                        x = [k + 2*m - (height - inversions(p))//2, j, k, m]
                        vertices = []
                        for axis in (*p, None):
                            vertices.append((-x[0]+x[2]+2*x[3],
                                             x[1]%length, x[2]%length, x[3]%length))
                            if axis is not None:
                                x[axis] += 1
                        incoming = {4} | {i for i in range(1, 4) if p[i-1] > p[i]}
                        tets = [frozenset(vertices[:i] + vertices[i+1:]) for i in range(5)]
                        yield ([tets[i] for i in sorted(incoming)],
                               [tet for i, tet in enumerate(tets) if i not in incoming])


def proper_and_full_faces(tet):
    return (frozenset(face) for n in range(1, 5) for face in combinations(tet, n))


def check(length):
    first = list(layer(length, 0))
    count = len(first)
    assert count == 12 * length**3
    present = {tet for incoming, _ in first for tet in incoming}
    assert len(present) == 30 * length**3
    initial_size = len(present)
    incidence = Counter(face for tet in present for face in proper_and_full_faces(tet))
    born = {}
    spread = 0
    step = 0
    records = 0
    for height in range(3):
        for incoming, outgoing in layer(length, height):
            removed = frozenset.intersection(*incoming)
            created = frozenset.intersection(*outgoing)
            assert incidence[removed] == len(incoming) and incidence[created] == 0
            for tet in incoming:
                present.remove(tet)
                incidence.subtract(proper_and_full_faces(tet))
                if height:
                    birth_height, birth_step = born.pop(tet)
                    assert birth_height == height - 1
                    spread = max(spread, abs(step-birth_step-count))
                    records += 1
            for tet in outgoing:
                assert tet not in present
                present.add(tet)
                incidence.update(proper_and_full_faces(tet))
                born[tet] = height, step
            assert abs(len(present) - initial_size) <= 3
            step += 1
    assert spread <= 3*count//length
    assert records == 2*initial_size
    print(f'L={length}  legal moves={step}  complete lifetimes={records}'
          f'  mean rank lifetime={count}  maximum deviation={spread}')


if __name__ == '__main__':
    for length in (3, 4, 6):
        check(length)
