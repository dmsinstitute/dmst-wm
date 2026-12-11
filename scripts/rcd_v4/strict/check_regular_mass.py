"""Check local multiplicities, reconstruction, and commuting costs in §56."""
from collections import Counter
from itertools import combinations

from check_two_move_shape import periodic_present, row, point_cost
from drc_moves import Present


def check_children(P, seeds):
    flip_sites = {face: (d, e) for face, d, e in P.flips23()}
    for tet in seeds:
        child = Present(P.tets, P.nv)
        birth = child.do14(tet)
        assert [v for v in child.adj if len(child.adj[v]) == 4] == [birth]
        link = tuple(sorted(child.adj[birth]))
        recovered = {t for t in child.tets if birth not in t} | {link}
        assert recovered == P.tets
        for face in combinations(tet, 3):
            child = Present(P.tets, P.nv)
            d, e = flip_sites[face]
            child.do23(face, d, e)
            high = tuple(sorted(v for v in child.adj if len(child.adj[v]) == 15))
            assert high == tuple(sorted((d, e)))
            assert high in set(child.edges32())
            star = {t for t in child.tets if set(high) <= set(t)}
            inverse_face = set.union(*(set(t) for t in star)) - set(high)
            recovered = child.tets - star
            recovered.update(tuple(sorted(inverse_face | {v})) for v in high)
            assert recovered == P.tets


def check_patch_packing(P, sides):
    def index(x, y, z):
        return x*sides[1]*sides[2] + y*sides[2] + z

    patches = [(index(x,y,z), index(x+1,y,z), index(x+1,y+1,z), index(x+1,y+1,z+1))
               for x in range(0, sides[0], 2) for y in range(0, sides[1], 2)
               for z in range(0, sides[2], 2)]
    assert 8*len(patches) == P.nv
    assert len(set().union(*patches)) == 4*len(patches)
    child = Present(P.tets, P.nv)
    for t in patches:
        assert t in child.tets and point_cost(child, t) == 44
        child.do14(t)
    assert len(child.tets) == 6*P.nv + 3*len(patches)
    for v in range(P.nv, child.nv):
        assert sum(len(child.adj[u])-4 for u in child.adj[v]) == 44


if __name__ == '__main__':
    for sides in ((6, 6, 6), (6, 6, 8)):
        P, seeds = periodic_present(sides)
        assert row(P) == Counter({('14', 44): 6*P.nv, ('23', 16): 12*P.nv})
        check_children(P, seeds)
        check_patch_packing(P, sides)
    print("Both tori pass initial-row, inverse reconstruction and disjoint toggle checks.")
