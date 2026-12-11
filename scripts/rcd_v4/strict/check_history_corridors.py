"""Verify the §58 event-walk formulas and inspect saved sum44 histories."""
from collections import Counter
from fractions import Fraction
from math import comb
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "sum41"))
from analyze import walk_matrix


def history_edges(events):
    # Live labels carry the index of their most recent creator.
    live = {}
    edges = []
    for i, (old, new) in enumerate(events):
        for tet in old:
            birth = live.pop(tet, None)
            if birth is not None:
                edges.append((birth, i))
        live.update((tet, i) for tet in new)
    return edges


def toggles(schedule):
    active = set()
    for root in schedule:
        children = [(root, j) for j in range(4)]
        if root in active:
            active.remove(root)
            yield children, [root]
        else:
            active.add(root)
            yield [root], children


def return_even(k, a):
    q = Fraction(a*(5-a), 25)
    return sum(comb(k, 2*j)*comb(2*j, j)*q**(2*j)*(1-2*q)**(k-2*j)
               for j in range(k//2+1))


def check_interleaving():
    nsites, rounds = 3, 50
    assert not history_edges(toggles(range(nsites)))
    edges = history_edges(toggles(list(range(nsites))*rounds))
    for (birth, death), multiplicity in Counter(edges).items():
        assert death-birth == nsites
        assert multiplicity == (4 if birth//nsites % 2 == 0 else 1)
    _, walk = walk_matrix(nsites*rounds, edges)
    root = (rounds//2)*nsites
    distribution = np.eye(1, nsites*rounds, root).ravel()
    for t in range(1, 21):
        distribution = walk.T @ distribution
        expected = 0 if t % 2 else float(return_even(t//2, 1))
        assert abs(distribution[root]-expected) < 2e-15


def inspect_history(path):
    with path.open() as f:
        n = int(next(f))
        neighbors = [Counter() for _ in range(n)]
        for i in range(n):
            line = list(map(int, next(f).split()))
            assert len(line) == 3 + line[0]
            for j in line[3:]:
                if j >= 0:
                    assert j < i
                    neighbors[i][j] += 1
                    neighbors[j][i] += 1
    mid = neighbors[2*n//5:3*n//5]
    complete = [a for a in mid if a.total() == 5]
    junctions = sum(len(a) >= 3 for a in complete)
    print(f"{path.name}: {len(complete)}/{len(mid)} complete middle events, "
          f"{junctions} junctions among complete events.")


if __name__ == '__main__':
    check_interleaving()
    print("Interleaved toggle graph agrees with exact returns through step 20.")
    for arg in sys.argv[1:]:
        inspect_history(Path(arg))
