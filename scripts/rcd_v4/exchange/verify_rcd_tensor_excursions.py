"""Check the shear, normalized exchange, and two-insertion determinant on Kuhn boxes."""
from itertools import combinations, product
from math import exp, factorial, sqrt

import numpy as np

FACET = np.array([[0,0,0,0], [1,0,1,0], [1,1,1,0], [1,1,1,1]])
ONES = np.ones(4)
PROJECT = np.eye(4) - np.ones((4,4))/4
U = np.array([1,-1,0,0])
V = np.array([0,0,1,-1])


def green_table(size, incidence):
    momenta = np.ogrid[tuple(slice(0,size) for _ in range(4))]
    symbol = np.zeros((size,)*4)
    for bits in product(range(2), repeat=4):
        count = sum(bits)
        if count:
            weight = factorial(count)*factorial(5-count) if incidence else 2
            angle = sum(grid for grid, bit in zip(momenta, bits) if bit)*2*np.pi/size
            symbol += 2*weight*(1-np.cos(angle))
    symbol[(0,)*4] = np.inf
    return np.fft.ifftn(1/symbol).real, symbol


def block(green, left, right):
    return green[tuple((left[:, None]-right[None, :]).transpose(2,0,1))]


def response(green, facet, b):
    restriction = block(green, facet, facet)
    screened = b*PROJECT @ np.linalg.solve(np.eye(4)+b*PROJECT@restriction@PROJECT, PROJECT)
    return facet.T@screened@facet


def check(size, incidence):
    green, symbol = green_table(size, incidence)
    a, b, bound = (60, 10, 1/17) if incidence else (8, 2, 3/23)
    metric = response(green, FACET, b)
    shear = np.zeros((4,4))
    for s12, s34 in product((False, True), repeat=2):
        coords = ([1,0] if s12 else [0,1]) + ([3,2] if s34 else [2,3])
        shear += (-1)**(s12+s34)*response(green, FACET[:,coords], b)
    np.testing.assert_allclose(shear@ONES, np.zeros(4), atol=1e-12)
    assert abs(np.trace(shear))<1e-12
    value = U@metric@V/a
    np.testing.assert_allclose(U@shear@V/a, 4*value)
    assert abs(value*a/b-0.5) <= sqrt(3)*bound/2
    # Weighted Foster sum on these finite translation-invariant networks.
    foster = 0.0
    for bits in product(range(2), repeat=4):
        count = sum(bits)
        if count:
            weight = factorial(count)*factorial(5-count) if incidence else 2
            foster += 2*weight*(green[(0,)*4]-green[bits])
    np.testing.assert_allclose(foster, 1-size**(-4))
    if size==3:
        # Direct determinant on the full box, independently of four-site screening.
        vertices = np.array(list(product(range(size), repeat=4)))
        nodes = len(vertices)
        # Lift the constant mode to eigenvalue one. The defect kills constants.
        symbol[(0,)*4] = 1
        l0 = block(np.fft.ifftn(symbol).real, vertices, vertices)
        direct = []
        indices = np.arange(nodes).reshape((size,)*4)
        other = FACET+np.array([0,0,1,0])
        for facet in [FACET, other]:
            idx = indices[tuple((facet%size).T)]
            delta = np.zeros_like(l0)
            delta[np.ix_(idx,idx)] = b*PROJECT
            direct.append(delta)
        ld = lambda m: np.linalg.slogdet(m)[1]
        log_ratio = (ld(l0+direct[0])+ld(l0+direct[1])-ld(l0)-ld(l0+sum(direct)))/2
        local = np.eye(4)+b*PROJECT @ block(green,FACET,FACET) @ PROJECT
        cross = b*PROJECT @ block(green,FACET,other) @ PROJECT
        eig, vec = np.linalg.eigh(local)
        norm = (vec/np.sqrt(eig)) @ vec.T
        transfer = norm@cross@norm
        predicted = -ld(np.eye(4)-transfer@transfer.T)/2
        np.testing.assert_allclose(log_ratio, predicted, atol=3e-13)
        assert predicted>0
    return value


if __name__ == '__main__':
    for size in (3, 8, 16):
        print(f'L={size}: calibrated shear / 4:', [check(size,s) for s in (True,False)])
    upper = (0.5+sqrt(3)/34)/6
    lower = (0.5-3*sqrt(3)/46)/4
    assert upper < lower
    rho = 0.1
    gap = 1-18/exp(1)*rho/(1-rho)**2
    assert gap>0
    print('uniform incidence upper and changed-edge lower:', upper, lower)
    print('convexity lower factor at rho=0.1:', gap)
