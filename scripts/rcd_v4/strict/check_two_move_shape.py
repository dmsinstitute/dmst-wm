"""Exact cutoff-two history counts, reduced by translations of the initial torus."""
from collections import Counter
from itertools import permutations, product

from drc_moves import Present


def periodic_present(sides):
    def vertex(x):
        a, b, c = (i % size for i, size in zip(x, sides))
        return (a * sides[1] + b) * sides[2] + c

    tetrahedra = set()
    seeds = []
    for origin in product(*(range(size) for size in sides)):
        for axes in permutations(range(3)):
            x = list(origin)
            vertices = [vertex(x)]
            for axis in axes:
                x[axis] += 1
                vertices.append(vertex(x))
            tet = tuple(sorted(vertices))
            tetrahedra.add(tet)
            if origin == (0, 0, 0):
                seeds.append(tet)
    return Present(tetrahedra, sides[0]*sides[1]*sides[2]), seeds


def flip_cost(P, d, e):
    return len(P.adj[d]) + len(P.adj[e]) - 3*len(P.adj[d] & P.adj[e])


def point_cost(P, tet):
    return sum(len(P.adj[a])-3 for a in tet)


def row(P):
    # Costs are signed integers in units of one quarter of RC.
    counts = Counter(("14", point_cost(P, tet)) for tet in P.tets)
    counts.update(("23", flip_cost(P, d, e)) for _, d, e in P.flips23())
    for u, v in P.edges32():
        counts["32", 2-flip_cost(P, u, v)] += 1
    for p in P.deg4():
        opposite = tuple(sorted(P.adj[p]))
        if len(opposite) == 4 and opposite not in P.tets:
            counts["41", -sum(len(P.adj[a])-4 for a in opposite)] += 1
    return counts


def two_move_histogram(sides):
    P, seeds = periodic_present(sides)
    initial = row(P)
    assert all(kind in ("14", "23") for kind, _ in initial)
    counts = Counter()
    # For flips sum over the faces of the six tetrahedra in a unit cube.
    # Every face appears twice once all translated seeds have been counted.
    incident_flips = {face: (d, e) for face, d, e in P.flips23()}
    for tet in seeds:
        moves = [("14", point_cost(P, tet), (tet,), 2)]
        for i in range(4):
            face = tet[:i] + tet[i+1:]
            if face in incident_flips:
                d, e = incident_flips[face]
                moves.append(("23", flip_cost(P, d, e), (face, d, e), 1))
        for kind, cost, args, multiplicity in moves:
            child = Present(P.tets, P.nv)
            if kind == "14":
                child.do14(*args)
            else:
                child.do23(*args)
            for second, n in row(child).items():
                counts[(kind, cost), second] += P.nv*multiplicity*n
    assert all(value % 2 == 0 for value in counts.values())
    return {key: value//2 for key, value in counts.items()}


if __name__ == "__main__":
    a = two_move_histogram((8, 8, 12))
    b = two_move_histogram((6, 8, 16))
    assert a == b
    assert len(a) == 17 and sum(a.values()) == 191_112_192
    print(f"All {len(a)} signed-cost and move-type classes agree; {sum(a.values())} histories per torus.")
