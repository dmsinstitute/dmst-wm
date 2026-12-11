"""Check Pachner realizations, two-round elimination and annealed core response."""
from collections import Counter
from itertools import combinations, permutations, product
from fractions import Fraction as F
from math import exp

import numpy as np
import sympy as sp
from scipy.linalg import cho_factor, cho_solve
from scipy.special import logsumexp

from verify_rcd_refoliation import advance, boundary
from verify_rcd_tensor_excursions import green_table, block


def edges(present):
    return {tuple(sorted(edge)) for tetra in present for edge in combinations(tetra, 2)}


def expand(present, simplex, center, order=None):
    incoming = [i for i in sorted(simplex) if simplex-{i} in present]
    outgoing = [i for i in sorted(simplex) if i not in incoming]
    if order is None:
        order = incoming+outgoing
    assert set(order[:len(incoming)]) == set(incoming)
    return [(simplex-{i}) | {center} for i in order]


def run(present, events):
    incidence, changed = Counter(), Counter()
    for event in events:
        after, _ = advance(present, event)
        incidence.update(tuple(sorted(edge)) for edge in combinations(event, 2))
        changed.update(edges(present) ^ edges(after))
        present = after
    return present, incidence, changed


def lap(weights, vertices):
    index = {v:i for i,v in enumerate(vertices)}
    l = sp.zeros(len(vertices))
    for (a,b), weight in weights.items():
        i,j = index[a],index[b]
        l[i,i] += weight
        l[j,j] += weight
        l[i,j] -= weight
        l[j,i] -= weight
    return l


def verify_local():
    simplex = frozenset(range(5))
    tested = 0
    for k in range(1,5):
        incoming = {simplex-{i} for i in range(k)}
        start = incoming | {tri|{99} for tri in boundary(incoming)}
        end, base_i, base_c = run(start, [simplex])
        for left in permutations(range(k)):
            for right in permutations(range(k,5)):
                events = expand(start, simplex, 5, left+right)
                final, inc, ch = run(start, events)
                assert final == end
                expected = base_c.copy()
                expected.update({(i,5):2 for i in range(5)})
                assert ch == expected
                assert all(inc[i,5] == 4 for i in range(5))
                assert all(inc[e] == 3 for e in base_i)
                tested += 1
        cur = start
        nested = []
        for i,event in enumerate(expand(start, simplex, 5)):
            replacement = expand(cur, event, 6+i)
            nested.extend(replacement)
            cur, _, _ = run(cur, replacement)
        final, inc, ch = run(start, nested)
        assert final==end
        ci,cc = lap(base_i,range(5)),lap(base_c,range(5))
        r = sp.Rational(19,5)
        for fine, reference in [(inc,r*r*ci), (ch,cc+(r*r-1)*ci/7)]:
            l = lap(fine,range(11))
            reduced = l[:5,:5]-l[:5,5:]*l[5:,5:].inv()*l[5:,:5]
            assert reduced == reference
    print('Local shell orders checked:', tested, '; exact 25-event eliminations:', 8)


def verify_unbalanced():
    simplex = frozenset(range(5))
    first = {simplex-{0}}
    start = first | {tri|{99} for tri in boundary(first)}
    _, bi, bc = run(start,[simplex])
    old = lap(bi,range(5))-7*lap(bc,range(5))
    proj = sp.eye(5)-sp.ones(5)/5
    c = sp.Rational(14,5)
    for bits in product((0,1),repeat=5):
        cur, events = start, []
        for j, event in enumerate(expand(start,simplex,5)):
            add = expand(cur,event,6+j) if bits[j] else [event]
            events.extend(add)
            cur,_,_ = run(cur,add)
        _,inc,ch = run(start,events)
        vs = list(range(6))+[6+j for j,bit in enumerate(bits) if bit]
        def eliminate(weights):
            l = lap(weights,vs)
            return l[:5,:5]-l[:5,5:]*l[5:,5:].inv()*l[5:,:5]
        m = sum(bits)
        vec = proj*sp.Matrix(bits)
        extra = -50*c**2*(vec*vec.T)/((20+4*c*m)*(70+4*c*m))
        assert eliminate(inc)-7*eliminate(ch)-old == extra
    print('Exact irregular two-level checks:', 32)


def verify_annealed():
    size = 3
    nodes = size**4
    indices = np.arange(nodes).reshape((size,)*4)
    verts = np.array(list(product(range(size), repeat=4)))
    parent = np.vstack([np.zeros(4,int),np.cumsum(np.eye(4,dtype=int),axis=0)])
    offsets = [np.array(o) for o in [(0,0,0,0),(1,0,0,0),(0,1,0,0),(0,0,1,0)]]
    five = np.eye(5)-np.ones((5,5))/5
    logw = np.zeros(2**len(offsets))
    responses = []
    patterns = list(product((0,1),repeat=len(offsets)))
    dipole = np.zeros(nodes)
    dipole[indices[0,0,0,0]],dipole[indices[1,0,0,0]] = 1,-1
    for s, b in [(True,14),(False,2)]:
        _, sym = green_table(size,s)
        sym[(0,)*4] = 1
        l0 = block(np.fft.ifftn(sym).real,verts,verts)
        jumps = []
        for o in offsets:
            j = indices[tuple(((parent+o)%size).T)]
            jump = np.zeros_like(l0)
            jump[np.ix_(j,j)] = b*five
            jumps.append(jump)
        response = []
        for n,pat in enumerate(patterns):
            l = l0 + sum(bit*j for bit,j in zip(pat,jumps))
            ch = cho_factor(l)
            logw[n] -= np.log(np.diag(ch[0])).sum()
            response.append(dipole @ cho_solve(ch,dipole))
        responses.append(np.array(response))
    probs = np.exp(logw-logsumexp(logw))
    x,y = responses
    cov = ((x-probs@x)*(y-probs@y))@probs
    assert cov>0
    # Resolved single-site conditional influences for the determinant law.
    logs = dict(zip(patterns,logw))
    def conditional(p,i):
        a,b = list(p),list(p)
        a[i],b[i] = 0,1
        return 1/(1+exp(logs[tuple(a)]-logs[tuple(b)]))
    worst = 0
    for p in patterns:
        for i in range(len(p)):
            other = list(p)
            other[i] = 1-p[i]
            worst = max(worst,sum(abs(conditional(p,j)-conditional(other,j))
                                  for j in range(len(p)) if j!=i))
    bound = sum(b*e/(8*(1-e)**2) for b,e in [(F(14,5),F(7,60)),(F(24,5),F(1,5))])
    assert worst <= float(bound) < 0.25
    print('Exact finite-ensemble mixed dipole covariance:',cov)
    print('Measured influence sum:',worst,'; proved uniform upper bound:',float(bound))


if __name__=='__main__':
    verify_local()
    verify_unbalanced()
    verify_annealed()
