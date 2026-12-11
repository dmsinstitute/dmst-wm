"""Compare direct legal histories with the transfer along an irregular stellar tree."""
from fractions import Fraction
from itertools import combinations
from math import comb
import numpy as np
from scipy.linalg import solve_banded
from verify_rcd_stellar_cores import expand, run
from verify_rcd_refoliation import boundary

C = 14/5
ANCHORS = frozenset(range(4))


def history(depth, side, kinds):
    root = frozenset(range(5))
    inputs = {root-{i} for i in range(kinds)}
    start = inputs | {f|{99} for f in boundary(inputs)}
    private = iter(range(5, 99))

    def refine(cur, parent, levels):
        if not levels:
            return [parent], run(cur, [parent])[0]
        center = next(private)
        events = []
        tip = next(iter(parent-ANCHORS))
        for child in expand(cur,parent,center):
            if tip not in child:
                part,cur = refine(cur,child,levels-1)
            elif 0 not in child and side:
                part = expand(cur,child,next(private))
                cur = run(cur,part)[0]
            else:
                part = [child]
                cur = run(cur,part)[0]
            events.extend(part)
        return events,cur

    events, end = refine(start,root,depth)
    assert end == run(start,[root])[0]
    _, counts_i, counts_c = run(start,events)
    _, base_i, base_c = run(start,[root])
    return [(counts_i,base_i,1), (counts_c,base_c,7)]


def energy(counts, f):
    n = 1+max(v for e in counts for v in e)
    n = max(n,len(f))
    l = np.zeros((n,n))
    for (a,b), w in counts.items():
        l[a,a] += w
        l[b,b] += w
        l[a,b] -= w
        l[b,a] -= w
    if n>5:
        l = l[:5,:5]-l[:5,5:]@np.linalg.solve(l[5:,5:],l[5:,:5])
    return f@l@f


def chain(f, depth, h, side):
    """The gain in f^t L f; solve the tridiagonal interior minimum."""
    a = f[:4]
    mean = a.mean()
    delta = a[1:].mean()-mean
    spread = np.sum((a-mean)**2)
    side_spread = np.sum((a[1:]-a[1:].mean())**2)
    w = C*int(side)
    left = 4*C+h/25+4*w
    right = h+4*w
    off = -h/5-w
    src = 3*w*delta
    const = depth*(5*C*spread+5*w*side_spread+6*w*delta**2)
    x0 = f[4]-mean
    linear = np.full(depth,2*src)
    linear[-1] = src
    linear[0] -= off*x0
    band = np.zeros((3,depth))
    band[1] = left+right
    band[1,-1] = right
    band[0,1:] = off
    band[2,:-1] = off
    opt = solve_banded((1,1),band,linear)
    return const+left*x0*x0-2*src*x0-linear@opt


def verify():
    f = np.array([0.17,0.9,-0.5,0.2,-0.7])
    tests = 0
    for k in range(1,5):
        for side in [False,True]:
            for depth in (1,2,3,4):
                for (counts,base,scale), h in zip(history(depth,side,k),(20,70)):
                    direct = scale*(energy(counts,f)-energy(base,f))
                    np.testing.assert_allclose(direct,chain(f,depth,h,side),rtol=2e-13)
                    tests += 1
    f1 = np.array([0,1,1,1,1.])
    f4a = np.array([0,0,0,0,1.])
    f4b = np.array([0,0,0,1,1.])
    for h, bare, target in [(20,120,Fraction(35,17)),(70,112,Fraction(27,13))]:
        depth=20000
        e1 = bare+chain(f1,depth,h,True)+chain(f1,depth,h,False)
        e4 = bare+chain(f4a,depth,h,True)+chain(f4b,depth,h,False)
        assert abs(e1/e4-float(target)) < 0.001
        print(f'h={h}, depth {depth}: direction ratio {e1/e4:.8f}; limit {target}')
    assert Fraction(27,13)-Fraction(35,17)==Fraction(4,221)
    for n in range(1,80):
        assert Fraction(comb(5*n,n),4*n+1)<=Fraction(3125,256)**n
    print('Direct shelling/elimination checks:',tests)


if __name__=='__main__':
    verify()
