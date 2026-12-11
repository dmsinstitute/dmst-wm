"""Check the curvature insertion on actual Pachner paths, including reversals."""
from collections import Counter, defaultdict
from itertools import combinations
from math import acos, pi
import numpy as np


def faces(simplices, size):
    return {tuple(p) for s in simplices for p in combinations(sorted(s), size)}


def moves(present, fresh):
    # A removed face of size r has exactly 5-r input tetrahedra in a move.
    stars = defaultdict(set)
    for tet in present:
        for size in range(1, 5):
            for face in combinations(tet, size):
                stars[face].add(tet)
    for a, star in stars.items():
        if len(star) != 5-len(a):
            continue
        union = set().union(*star)
        if len(a) == 4:
            union.add(fresh)
        b = union-set(a)
        if len(union) != 5 or tuple(sorted(b)) in stars:
            continue
        if {tuple(sorted(union-{i})) for i in b} != star:
            continue
        next_slice = (present-star) | {tuple(sorted(union-{i})) for i in a}
        yield next_slice, tuple(sorted(union)), fresh+int(len(a)==4)


def check_path(slices, firings):
    # Give each new edge or triangle its own ID even when its endpoints recur.
    live = {k: {face: (0,face) for face in faces(slices[0],k)} for k in (2,3)}
    hits, ends = Counter(), Counter()
    edges_of = {}
    for t, tid in live[3].items():
        edges_of[tid] = [live[2][e] for e in combinations(t,2)]
    for step, (simplex, after) in enumerate(zip(firings, slices[1:]), 1):
        ids = {}
        for k in (2,3):
            old = live[k]
            new = {f: old.get(f,(step,f)) for f in faces(after,k)}
            ids[k] = old | new
            for f in old.keys() ^ new.keys():
                ends[ids[k][f]] += 1
            for f in combinations(simplex,k):
                hits[ids[k][f]] += 1
            live[k] = new
        for t in combinations(simplex,3):
            edges_of[ids[3][t]] = [ids[2][e] for e in combinations(t,2)]

    tri_ends, tri_hits = Counter(), Counter()
    for t, edges in edges_of.items():
        for e in edges:
            tri_ends[e] += ends[t]
            tri_hits[e] += hits[t]
    for e in tri_ends.keys() | tri_hits.keys():
        assert tri_ends[e] == hits[e]+2*ends[e]
        assert tri_hits[e] == 3*hits[e]
    return hits, ends, edges_of


def verify_elimination(slices, firings):
    hits, ends, edges_of = check_path(slices, firings)
    theta = acos(0.25)
    gamma = 3*theta-pi
    scale = 2*pi/gamma
    boundary = sorted(set().union(*slices[0], *slices[-1]))
    interior = sorted(set().union(*firings)-set(boundary))
    assert interior
    verts = boundary+interior
    anchors = len(boundary)
    edges = sorted({e for es in edges_of.values() for e in es})
    d = np.zeros((len(edges),len(verts)))
    for row, (_, (i,j)) in enumerate(edges):
        d[row,verts.index(i)] = -1
        d[row,verts.index(j)] = 1
    responses = []
    for weights in ([hits[e] for e in edges],[scale*ends[e] for e in edges]):
        lap = d.T @ (np.array(weights)[:,None]*d)
        U = np.vstack([np.eye(anchors), -np.linalg.solve(lap[anchors:,anchors:],lap[anchors:,:anchors])])
        responses.append((U.T@lap@U, d@U))
    (li, gi),(lc, gc) = responses
    rhs = np.zeros_like(li)
    for t, es in edges_of.items():
        ids = [edges.index(e) for e in es]
        rhs -= (pi*ends[t]-theta*hits[t])/gamma * gi[ids].T@gc[ids]
    error = np.max(np.abs((li-lc)-rhs))
    assert error < 1e-11
    return error


def main():
    initial = {tuple(t) for t in combinations(range(5),4)}
    total = 0
    example = None
    def visit(slices, firings, fresh):
        nonlocal total, example
        if firings:
            check_path(slices,firings)
            total += 1
            if set().union(*firings)-set().union(*slices[0],*slices[-1]):
                example = (slices,firings)
        if len(firings) < 3:
            for nxt, event, nxt_fresh in moves(slices[-1],fresh):
                visit(slices+[nxt],firings+[event],nxt_fresh)
    visit([initial],[],5)
    print('All nonempty legal paths through three moves:', total)
    print('Maximum entry error on the blocked-response example:', verify_elimination(*example))
    print('Minimum bulk absolute deficit per simplex incidence:', acos(0.25)-2*pi/5)


if __name__ == '__main__':
    main()
