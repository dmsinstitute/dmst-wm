"""Exact symmetry and reverse-site checks for RCD_SPEC §54."""
from fractions import Fraction
from itertools import combinations

import networkx as nx

from check_local_shape import STEPS

BASIS = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def root_actions():
    # The link is flag. Two neighbors span a triangle with 0 exactly
    # when their difference is also a lattice step.
    link = nx.Graph()
    for u, v in combinations(STEPS, 2):
        if tuple(a-b for a, b in zip(u, v)) in STEPS:
            link.add_edge(u, v)
    actions = []
    for action in nx.isomorphism.GraphMatcher(link, link).isomorphisms_iter():
        columns = [action[e] for e in BASIS]
        for v, image in action.items():
            assert image == tuple(sum(x * col[i] for x, col in zip(v, columns))
                                  for i in range(3))
        actions.append(columns)
    return actions


def descends(columns, periods):
    return all((size * column[i]) % periods[i] == 0
               for size, column in zip(periods, columns) for i in range(3))


def symmetry_order(tets):
    # The two incidence classes have distinct names and must be preserved.
    graph = nx.Graph()
    for t in tets:
        graph.add_node(t, kind='tet')
        for v in t:
            graph.add_node(v, kind='vertex')
            graph.add_edge(t, v)
    graph_match = nx.isomorphism.GraphMatcher(
        graph, graph, node_match=lambda a, b: a['kind'] == b['kind'])
    return sum(1 for _ in graph_match.isomorphisms_iter())


if __name__ == '__main__':
    actions = root_actions()
    assert len(actions) == 48
    for k in (2, 3, 4):
        cube = (32*k,)*3
        tube = (32, 32, 32*k**3)
        assert sum(descends(M, cube) for M in actions) == 48
        assert sum(descends(M, tube) for M in actions) == 8
    # Boundary of a 4-simplex and the sphere after a single subdivision.
    sphere = set(combinations(range(5), 4))
    face = (0, 1, 2, 3)
    subdivided = (sphere - {face}) | {f + (5,) for f in combinations(face, 3)}
    inverse_sites = [v for v in range(6)
                     if sum(v in t for t in subdivided) == 4 and
                     tuple(sorted(set().union(*(t for t in subdivided if v in t)) - {v}))
                     not in subdivided]
    assert inverse_sites == [4, 5]
    sym_a, sym_b = symmetry_order(sphere), symmetry_order(subdivided)
    assert (sym_a, sym_b) == (120, 48)
    forward, backward = len(sphere), len(inverse_sites)
    assert Fraction(forward, sym_a) == Fraction(backward, sym_b)
    kernel_ratio = Fraction(forward, len(sphere)) / Fraction(backward, len(subdivided))
    assert kernel_ratio == Fraction(len(subdivided)*sym_a, len(sphere)*sym_b) == 4
    print("Root stabilizers 48 and 8. Sphere symmetry orders 120 and 48; "
          "forward/reverse sites 5 and 2; transfer ratio 4.")
