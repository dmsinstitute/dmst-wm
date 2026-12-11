"""Check the finite pair of periodic Kuhn graphs used in RCD_SPEC §51."""
from itertools import product
from fractions import Fraction
from collections import Counter, deque

STEPS = [tuple(sign * a for a in bits)
         for bits in product((0, 1), repeat=3) if any(bits)
         for sign in (-1, 1)]


def ball_and_distances(sides, radius):
    origin = (0, 0, 0)
    distance = {origin: 0}
    queue = deque([origin])
    local_edges = set()

    def lift(v):
        return tuple(a if 2*a < size else a-size for a, size in zip(v, sides))

    while queue:
        v = queue.popleft()
        depth = distance[v]
        for dx, dy, dz in STEPS:
            w = ((v[0]+dx) % sides[0], (v[1]+dy) % sides[1], (v[2]+dz) % sides[2])
            if w not in distance:
                distance[w] = depth + 1
                queue.append(w)
            if depth <= radius and distance[w] <= radius:
                local_edges.add((lift(v), lift(w)))
    assert len(distance) == sides[0]*sides[1]*sides[2]
    return local_edges, Fraction(sum(distance.values()), len(distance))


def return_counts(sides, max_half_length):
    """Join two half walks at a common endpoint using reversal symmetry."""
    layer = Counter({(0, 0, 0): 1})
    counts = [1]
    for _ in range(max_half_length):
        following = Counter()
        for (x, y, z), multiplicity in layer.items():
            for dx, dy, dz in STEPS:
                w = ((x+dx) % sides[0], (y+dy) % sides[1], (z+dz) % sides[2])
                following[w] += multiplicity
        counts.append(sum(n * following[v] for v, n in layer.items()))
        counts.append(sum(n*n for n in following.values()))
        layer = following
    return counts


if __name__ == "__main__":
    cube, cube_mean = ball_and_distances((64, 64, 64), 9)
    tube, tube_mean = ball_and_distances((32, 32, 256), 9)
    assert cube == tube
    assert cube_mean <= 48 < 64 <= tube_mean
    print(f"Identical rooted radius-9 balls, {len(cube)//2} undirected edges each.")
    print(f"Exact mean vertex distances including the root: cube {cube_mean}, tube {tube_mean}.")

    cube_returns = return_counts((64, 64, 64), 16)
    tube_returns = return_counts((32, 32, 256), 16)
    assert cube_returns[:32] == tube_returns[:32]
    assert tube_returns[32] - cube_returns[32] == 6
    print("Return counts agree through step 31. Excess at step 32: six walks.")
