"""Exact verification of macro 2<->4 and sign-indefinite 3<->3 bistellar flips on 4D Kuhn histories."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
import math
import numpy as np
import sympy as sp
from scipy.linalg import cho_factor, cho_solve
from scipy.special import logsumexp

from verify_rcd_refoliation import advance, boundary
from verify_rcd_stellar_cores import run
from verify_rcd_tensor_excursions import green_table, block


def simplex_verts(perm, shift=(0, 0, 0, 0)):
    cur = list(shift)
    vs = [tuple(cur)]
    for axis in perm:
        cur = list(cur)
        cur[axis] += 1
        vs.append(tuple(cur))
    return frozenset(vs)


def shift_fset(fs, sh):
    return frozenset(tuple(v[i] + sh[i] for i in range(4)) for v in fs)


def canon_d(u, v):
    d = tuple(v[i] - u[i] for i in range(4))
    for x in d:
        if x != 0:
            return d if x > 0 else tuple(-y for y in d)
    raise ValueError("zero edge")


def kuhn_facet_outgoing(perm, shift):
    """Exact combinatorial Bruhat + cube-layer orientation of the 5 facets of a Kuhn 4-simplex."""
    cur = list(shift)
    vs = [tuple(cur)]
    for ax in perm:
        cur = list(cur)
        cur[ax] += 1
        vs.append(tuple(cur))
    s = frozenset(vs)
    inc, out = set(), set()
    out.add(s - {vs[0]})  # outgoing across x_{perm[0]} = shift + 1
    inc.add(s - {vs[4]})  # incoming across x_{perm[3]} = shift
    for k in (1, 2, 3):
        if perm[k - 1] > perm[k]:
            inc.add(s - {vs[k]})
        else:
            out.add(s - {vs[k]})
    return inc, out


def verify_24_local_and_bruhat():
    """Verify all 12 pos=1 macro 2<->4 flips, exact probe increments, Bruhat DAG depth, and clocks."""
    cap_v = (99, 99, 99, 99)
    perms = list(permutations(range(4)))
    seen = set()
    checked_pairs = 0
    total_4_orders = 0

    for perm in perms:
        if perm in seen:
            continue
        p2 = (perm[0], perm[2], perm[1], perm[3])
        seen.add(perm)
        seen.add(p2)
        if perm[1] > perm[2]:
            perm, p2 = p2, perm  # ensure perm precedes p2 in Bruhat order

        s1, s2 = simplex_verts(perm), simplex_verts(p2)
        T = s1 & s2
        assert len(T) == 4
        pv = next(iter(s1 - T))
        qv = next(iter(s2 - T))

        inc1, out1 = kuhn_facet_outgoing(perm, (0, 0, 0, 0))
        inc2, out2 = kuhn_facet_outgoing(p2, (0, 0, 0, 0))
        assert (out1 & inc2) == {T}
        past = (inc1 | inc2) - {T}
        future = (out1 | out2) - {T}
        cap = {tri | {cap_v} for tri in boundary(past)}
        start, end = past | cap, future | cap

        r2, inc_2, ch_2 = run(start, [s1, s2])
        assert r2 == end

        R4 = [frozenset({pv, qv}) | (T - {v}) for v in T]
        legal_R = []
        for order in permutations(R4):
            try:
                r4, inc_4, ch_4 = run(start, list(order))
                if r4 == end:
                    legal_R.append((order, inc_4, ch_4))
            except TypeError:
                pass
        assert len(legal_R) in (2, 4, 6)
        total_4_orders += len(legal_R)

        # Verify exact probe increments for EVERY legal 4-order!
        expected_dC = {tuple(sorted([pv, qv])): 2}
        expected_dI = {tuple(sorted([pv, qv])): 4}
        for a in T:
            expected_dI[tuple(sorted([pv, a]))] = 2
            expected_dI[tuple(sorted([qv, a]))] = 2
        for _, inc_4, ch_4 in legal_R:
            dI = {e: inc_4[e] - inc_2[e] for e in set(inc_4) | set(inc_2) if inc_4[e] != inc_2[e]}
            dC = {e: ch_4[e] - ch_2[e] for e in set(ch_4) | set(ch_2) if ch_4[e] != ch_2[e]}
            assert dI == expected_dI
            assert dC == expected_dC
        checked_pairs += 1

    assert checked_pairs == 12

    # Check Bruhat DAG acyclicity & exact sub-window depth for both 6-pair and 12-pair families
    dag_edges = []
    for p in perms:
        for k in range(3):
            if p[k] < p[k + 1]:
                q = list(p)
                q[k], q[k + 1] = q[k + 1], q[k]
                dag_edges.append((p, tuple(q)))

    chosen_6 = []
    for b, c in combinations(range(4), 2):
        rem = sorted(set(range(4)) - {b, c})
        a, d = rem[0], rem[1]
        chosen_6.append(((a, b, c, d), (a, c, b, d)))

    # Verify global simplex & new-edge disjointness of chosen_6 across neighboring cubes
    edge_mult, simp_mult = Counter(), Counter()
    for sh in product(range(-1, 3), repeat=4):
        for p1, p2 in chosen_6:
            s1, s2 = simplex_verts(p1, sh), simplex_verts(p2, sh)
            simp_mult[s1] += 1
            simp_mult[s2] += 1
            u, v = next(iter(s1 - s2)), next(iter(s2 - s1))
            edge_mult[tuple(sorted([u, v]))] += 1
    assert max(simp_mult.values()) == 1
    for p1, p2 in chosen_6:
        s1, s2 = simplex_verts(p1), simplex_verts(p2)
        u, v = next(iter(s1 - s2)), next(iter(s2 - s1))
        assert edge_mult[tuple(sorted([u, v]))] == 1

    depths = {}
    for label, pair_set in [("12-pair", set(perms)), ("6-pair", {p for pair in chosen_6 for p in pair})]:
        node_of = {}
        for p in perms:
            if p in pair_set:
                node_of[p] = ("P", min(p, (p[0], p[2], p[1], p[3])))
            else:
                node_of[p] = ("S", p)
        nodes = set(node_of.values())
        adj = {u: set() for u in nodes}
        indeg = {u: 0 for u in nodes}
        for u, v in dag_edges:
            cu, cv = node_of[u], node_of[v]
            if cu != cv and cv not in adj[cu]:
                adj[cu].add(cv)
                indeg[cv] += 1
        lvl = {u: 0 for u in nodes}
        q = [u for u in nodes if indeg[u] == 0]
        vis = 0
        while q:
            cur = q.pop()
            vis += 1
            for nxt in adj[cur]:
                lvl[nxt] = max(lvl[nxt], lvl[cur] + 1)
                indeg[nxt] -= 1
                if indeg[nxt] == 0:
                    q.append(nxt)
        assert vis == len(nodes)
        depths[label] = max(lvl.values()) + 1

    assert depths["12-pair"] == 6 and depths["6-pair"] == 7
    print(f"2<->4 local checks: {checked_pairs} pairs ({total_4_orders} legal 4-orders); Bruhat depths = {depths}")
    return chosen_6


def verify_rayleigh_foster_bounds(chosen_6):
    """Verify exact rational Rayleigh & Foster bounds for 2<->4, pure 3<->3, and joint ensembles."""
    kuhn_wI, kuhn_wC = {}, {}
    step_map = {}
    for d in product((0, 1), repeat=4):
        if any(d):
            j = sum(d)
            wI = math.factorial(j) * math.factorial(5 - j)
            wC = 2
            kuhn_wI[d] = wI
            kuhn_wC[d] = wC
            step_map[d] = (wI, wC)
            step_map[tuple(-x for x in d)] = (wI, wC)

    # 8 edge-disjoint 2-step paths between e_0 and e_1 in 4D Kuhn graph
    u, v = (1, 0, 0, 0), (0, 1, 0, 0)
    paths = []
    for d1, (wI1, wC1) in step_map.items():
        mid = tuple(u[i] + d1[i] for i in range(4))
        d2 = tuple(v[i] - mid[i] for i in range(4))
        if d2 in step_map:
            wI2, wC2 = step_map[d2]
            paths.append((mid, d1, d2, wI1, wI2, wC1, wC2))
    assert len(paths) == 8

    C_eff_I = sum(F(wI1 * wI2, wI1 + wI2) for _, _, _, wI1, wI2, _, _ in paths)
    C_eff_C = sum(F(wC1 * wC2, wC1 + wC2) for _, _, _, _, _, wC1, wC2 in paths)
    assert C_eff_I == F(60, 1) and C_eff_C == F(8, 1)

    R_I_pq_ub = F(1, 1) / C_eff_I  # 1/60
    R_C_pq_ub = F(1, 1) / C_eff_C  # 1/8
    eps_C_ub = 2 * R_C_pq_ub       # 1/4
    # 8 boundary edges of every pos=1 2->4 flip: 4 orbit-A + 4 orbit-B -> 2*4*(R_A+R_B) < 8/120 = 1/15
    eps_I_ub = 4 * R_I_pq_ub + F(1, 15)  # 2/15
    assert eps_C_ub == F(1, 4) and eps_I_ub == F(2, 15)

    dir_I, dir_C = Counter(), Counter()
    for p1, p2 in chosen_6:
        s1, s2 = simplex_verts(p1), simplex_verts(p2)
        T = s1 & s2
        pv, qv = next(iter(s1 - s2)), next(iter(s2 - s1))
        for d1, (wI1, wC1) in step_map.items():
            mid = tuple(pv[i] + d1[i] for i in range(4))
            d2 = tuple(qv[i] - mid[i] for i in range(4))
            if d2 in step_map:
                wI2, wC2 = step_map[d2]
                cd1 = canon_d((0, 0, 0, 0), d1)
                cd2 = canon_d((0, 0, 0, 0), d2)
                dir_C[cd1] += F(2, 1) * F(wC1, C_eff_C)
                dir_C[cd2] += F(2, 1) * F(wC2, C_eff_C)
                dir_I[cd1] += F(4, 1) * F(wI1, C_eff_I)
                dir_I[cd2] += F(4, 1) * F(wI2, C_eff_I)
        for a in T:
            for uu in (pv, qv):
                dir_I[canon_d(a, uu)] += F(2, 1)

    H_C_ub = max(dir_C[d] / kuhn_wC[d] for d in dir_C)
    H_I_ub = max(dir_I[d] / kuhn_wI[d] for d in dir_I)
    assert H_C_ub == F(2, 1) and H_I_ub == F(6, 5)

    # Integral path-coupling bound for PSD 2<->4: (H_I eps_I + H_C eps_C) / 8
    alpha_6_sharp = (H_I_ub * eps_I_ub + H_C_ub * eps_C_ub) / 8
    alpha_12_sharp = 2 * alpha_6_sharp
    assert alpha_6_sharp == F(33, 400) and alpha_12_sharp == F(33, 200)

    # Now verify Orbit-1 3<->3 and Joint (1x 3<->3 + 5x 2<->4) bounds on 1-flipped background
    A1 = frozenset([(0, 0, 0, 1), (1, 0, 0, 1), (1, 1, 1, 1)])
    B1 = frozenset([(0, 0, 0, 0), (1, 0, 1, 1), (1, 1, 0, 1)])
    bg_wI = Counter(kuhn_wI)
    s1_0, s2_0 = simplex_verts((0, 1, 2, 3)), simplex_verts((0, 2, 1, 3))
    T0 = s1_0 & s2_0
    p0, q0 = next(iter(s1_0 - T0)), next(iter(s2_0 - T0))
    bg_wI[canon_d(p0, q0)] += 4
    for a in T0:
        bg_wI[canon_d(p0, a)] += 2
        bg_wI[canon_d(q0, a)] += 2

    edges_A1 = [canon_d(x, y) for x, y in combinations(A1, 2)]
    edges_B1 = [canon_d(x, y) for x, y in combinations(B1, 2)]
    assert len(set(edges_A1 + edges_B1)) == 6

    Lmin_wI = Counter(bg_wI)
    for d in edges_A1:
        Lmin_wI[d] -= 2
    assert min(F(Lmin_wI[d], kuhn_wI[d]) for d in kuhn_wI) == F(5, 6)

    abs_33 = Counter({d: 2 for d in edges_A1 + edges_B1})
    H_33_ub = max(F(abs_33[d], Lmin_wI[d]) for d in abs_33)
    eps_33_ub = max(F(2, Lmin_wI[d]) for d in edges_A1 + edges_B1)
    assert H_33_ub == F(1, 2) and eps_33_ub == F(1, 2)
    alpha_33 = H_33_ub * eps_33_ub / (8 * (1 - eps_33_ub))
    assert alpha_33 == F(1, 16)

    # Joint 1x(3<->3) + 5x(2<->4) per cube:
    # Since L_min >= (5/6) L_{I, Kuhn}, sum of 5x(2<->4) <= (6/5)/(5/6) L_min = (36/25) L_min,
    # plus H_33 = 1/2 => H_I_joint <= 97/50; eps_I_max = max(1/2, (2/15)/(5/6)) = 1/2.
    # For 2<->4 sites in C: H_C <= 2, eps_C <= 1/4, PSD denominator 1 -> 2*(1/4)/8 = 1/16!
    # Wait: conservative joint bound using 1/(1-eps_I_max) on I and 1 on C:
    H_I_joint = F(6, 5) / F(5, 6) + H_33_ub
    eps_I_joint = max(eps_33_ub, eps_I_ub / F(5, 6))
    assert H_I_joint == F(97, 50) and eps_I_joint == F(1, 2)
    alpha_joint = H_I_joint * eps_I_joint / (8 * (1 - eps_I_joint)) + H_C_ub * eps_C_ub / 8
    assert alpha_joint == F(61, 200)  # 97/400 + 1/16 = 122/400 = 61/200 = 0.305!
    print(f"Exact rational bounds: alpha_6(2<->4)={alpha_6_sharp}, alpha_12(2<->4)={alpha_12_sharp}, "
          f"alpha(3<->3)={alpha_33}, alpha(joint)={alpha_joint}")
    return A1, B1


def verify_33_and_periodic_windows(chosen_6, A1, B1):
    """Verify Orbit-1 3<->3 exact dC=0, exact clock symmetry (2,3,2), and M=5 infinite-cover schedule."""
    s1_0, s2_0 = simplex_verts((0, 1, 2, 3)), simplex_verts((0, 2, 1, 3))
    T0 = s1_0 & s2_0
    p0, q0 = next(iter(s1_0 - T0)), next(iter(s2_0 - T0))
    inc1, out1 = kuhn_facet_outgoing((0, 1, 2, 3), (0, 0, 0, 0))
    inc2, out2 = kuhn_facet_outgoing((0, 2, 1, 3), (0, 0, 0, 0))
    past_0 = (inc1 | inc2) - {T0}
    future_0 = (out1 | out2) - {T0}
    cap_v = (99, 99, 99, 99)
    cap_0 = {tri | {cap_v} for tri in boundary(past_0)}
    start_0, end_0 = past_0 | cap_0, future_0 | cap_0
    R4_0 = [frozenset({p0, q0}) | (T0 - {v}) for v in T0]

    legal_R4 = []
    for perm_R in permutations(R4_0):
        try:
            r, _, _ = run(start_0, list(perm_R))
            if r == end_0:
                legal_R4.append(list(perm_R))
        except TypeError:
            pass
    assert len(legal_R4) == 6

    s3_base = [A1 | frozenset(b2) for b2 in combinations(B1, 2)]
    s3_B_base = [B1 | frozenset(a2) for a2 in combinations(A1, 2)]
    chosen_5_map = {}
    for p1, p2 in chosen_6:
        if p1 == (0, 1, 2, 3):
            continue
        chosen_5_map[p1] = ("C24", p1)
        chosen_5_map[p2] = ("C24", p1)

    # Check ALL 6 legal R4 background orientations!
    strides = []
    for R_ord in legal_R4:
        R_out = {}
        for i, s in enumerate(R_ord):
            outs = set()
            for f in (s - {v} for v in s):
                if f in future_0:
                    outs.add(f)
                elif f not in past_0:
                    j = [k for k in range(4) if k != i and f < R_ord[k]][0]
                    if i < j:
                        outs.add(f)
            R_out[s] = outs

        r_in_s3 = [i for i, s_loc in enumerate(R_ord) if shift_fset(s_loc, (0, 0, 0, 1)) in s3_base]
        assert len(r_in_s3) == 1
        r_idx_33 = r_in_s3[0]

        def block_of(kind, sh, tag):
            if kind == "K":
                if tag in ((3, 0, 1, 2), (3, 0, 2, 1)):
                    return ("C33",), sh
                if tag in chosen_5_map:
                    return chosen_5_map[tag], sh
                return ("K", tag), sh
            if tag == r_idx_33:
                return ("C33",), (sh[0], sh[1], sh[2], sh[3] - 1)
            return ("R4", tag), sh

        f_out, f_in = {}, {}
        for sh in product((-1, 0, 1), repeat=4):
            for perm in permutations(range(4)):
                if perm in ((0, 1, 2, 3), (0, 2, 1, 3)):
                    continue
                s = simplex_verts(perm, sh)
                blk = block_of("K", sh, perm)
                inc, out = kuhn_facet_outgoing(perm, sh)
                for f in out:
                    f_out[f] = blk
                for f in inc:
                    f_in[f] = blk
            for idx, s_loc in enumerate(R_ord):
                s = shift_fset(s_loc, sh)
                blk = block_of("R4", sh, idx)
                outs = {shift_fset(f, sh) for f in R_out[s_loc]}
                for f in (s - {v} for v in s):
                    if f in outs:
                        f_out[f] = blk
                    else:
                        f_in[f] = blk

        # Verify Orbit-1 3<->3 boundary moves, exact dC == 0, exact dI = 2(Q_B - Q_A), and kinds (2,3,2)!
        past_33, fut_33 = set(), set()
        for s in s3_base:
            for v in s:
                f = s - {v}
                if sum(1 for s2 in s3_base if f < s2) == 1:
                    if f_in[f] == (("C33",), (0, 0, 0, 0)):
                        past_33.add(f)
                    else:
                        assert f_out[f] == (("C33",), (0, 0, 0, 0))
                        fut_33.add(f)
        cap_33 = {tri | {cap_v} for tri in boundary(past_33)}
        st33, en33 = past_33 | cap_33, fut_33 | cap_33

        def legal_info(evts):
            out_list = []
            for p in permutations(evts):
                try:
                    r, inc, ch = run(st33, list(p))
                    if r == en33:
                        cur = st33
                        ks = []
                        for e in p:
                            cur, k = advance(cur, e)
                            ks.append(k)
                        out_list.append((tuple(ks), inc, ch))
                except TypeError:
                    pass
            return out_list

        resA = legal_info(s3_base)
        resB = legal_info(s3_B_base)
        assert [x[0] for x in resA] == [(2, 3, 2), (2, 3, 2)]
        assert [x[0] for x in resB] == [(2, 3, 2), (2, 3, 2)]
        assert resA[0][2] == resB[0][2]  # EXACT dC == 0!
        dI = {e: resB[0][1][e] - resA[0][1][e]
              for e in set(resA[0][1]) | set(resB[0][1]) if resA[0][1][e] != resB[0][1][e]}
        expected_33_dI = {tuple(sorted(e)): +2 for e in combinations(B1, 2)}
        expected_33_dI.update({tuple(sorted(e)): -2 for e in combinations(A1, 2)})
        assert dI == expected_33_dI

        # Find minimal integer stride M on infinite-cover quotient graph
        q_edges = set()
        all_types = set()
        for f, (tu, shu) in f_out.items():
            if f in f_in:
                tv, shv = f_in[f]
                all_types.add(tu)
                all_types.add(tv)
                dsh = tuple(shv[i] - shu[i] for i in range(4))
                if (tu, dsh) != (tv, (0, 0, 0, 0)):
                    q_edges.add((tu, tv, sum(dsh)))
        for M in range(1, 20):
            r = {t: 0 for t in all_types}
            for _ in range(len(all_types) + 2):
                changed = False
                for tu, tv, dl in q_edges:
                    req = r[tu] + 1 - M * dl
                    if r[tv] < req:
                        r[tv] = req
                        changed = True
                if not changed:
                    for tu, tv, dl in q_edges:
                        assert M * dl + r[tv] - r[tu] >= 1
                    strides.append(M)
                    break
            else:
                continue
            break
    assert len(strides) == 6 and min(strides) == 5
    print(f"Orbit-1 3<->3 checks: all 6 background R4 orders legal, exact dC=0, exact (2,3,2) clock symmetry, strides={strides}")


def verify_finite_torus_and_shear(A1, B1):
    """Exact 3^4 finite-torus checks for FKG positivity, exact 3<->3 decoupling, influence bounds, and shear vertices."""
    L = 3
    nodes = L ** 4
    indices = np.arange(nodes).reshape((L,) * 4)
    verts = np.array(list(product(range(L), repeat=4)))
    vidx = lambda v: indices[tuple(x % L for x in v)]

    _, sym_I = green_table(L, True)
    _, sym_C = green_table(L, False)
    sym_I[(0,) * 4] = 1.0
    sym_C[(0,) * 4] = 1.0
    L_I0 = block(np.fft.ifftn(sym_I).real, verts, verts)
    L_C0 = block(np.fft.ifftn(sym_C).real, verts, verts)

    def make_24(p1, p2, sh):
        s1, s2 = simplex_verts(p1, sh), simplex_verts(p2, sh)
        T = list(s1 & s2)
        pv, qv = next(iter(s1 - s2)), next(iter(s2 - s1))
        dI, dC = np.zeros((nodes, nodes)), np.zeros((nodes, nodes))
        def ae(M, u, v, w):
            iu, iv = vidx(u), vidx(v)
            M[iu, iu] += w; M[iv, iv] += w; M[iu, iv] -= w; M[iv, iu] -= w
        ae(dC, pv, qv, 2.0)
        ae(dI, pv, qv, 4.0)
        for a in T:
            ae(dI, pv, a, 2.0)
            ae(dI, qv, a, 2.0)
        return dI, dC

    def make_33(sh):
        A, B = shift_fset(A1, sh), shift_fset(B1, sh)
        dI = np.zeros((nodes, nodes))
        def ae(M, u, v, w):
            iu, iv = vidx(u), vidx(v)
            M[iu, iu] += w; M[iv, iv] += w; M[iu, iv] -= w; M[iv, iu] -= w
        for u, v in combinations(B, 2): ae(dI, u, v, +2.0)
        for u, v in combinations(A, 2): ae(dI, u, v, -2.0)
        return dI, np.zeros((nodes, nodes))

    dipole = np.zeros(nodes)
    dipole[vidx((0, 0, 0, 0))] = 1.0
    dipole[vidx((1, 0, 0, 0))] = -1.0
    pats = list(product((0, 1), repeat=4))

    def eval_ens(LI_b, LC_b, jI, jC, zs):
        logw = np.zeros(len(pats))
        uI, uC = np.zeros(len(pats)), np.zeros(len(pats))
        for n, pat in enumerate(pats):
            LI = LI_b + sum(b * j for b, j in zip(pat, jI))
            LC = LC_b + sum(b * j for b, j in zip(pat, jC))
            cI, cC = cho_factor(LI), cho_factor(LC)
            logw[n] = sum(b * np.log(z) for b, z in zip(pat, zs)) \
                      - np.log(np.diag(cI[0])).sum() - np.log(np.diag(cC[0])).sum()
            uI[n] = dipole @ cho_solve(cI, dipole)
            uC[n] = dipole @ cho_solve(cC, dipole)
        probs = np.exp(logw - logsumexp(logw))
        cov = ((uI - probs @ uI) * (uC - probs @ uC)) @ probs
        varI = ((uI - probs @ uI) ** 2) @ probs
        logs = dict(zip(pats, logw))
        def cond(p, i):
            a, b = list(p), list(p); a[i], b[i] = 0, 1
            return 1.0 / (1.0 + np.exp(logs[tuple(a)] - logs[tuple(b)]))
        worst = 0.0
        for p in pats:
            for i in range(4):
                q = list(p); q[i] = 1 - q[i]
                worst = max(worst, sum(abs(cond(p, j) - cond(q, j)) for j in range(4) if j != i))
        return cov, varI, worst

    # (A) 2<->4 ensemble on bare Kuhn
    jI24, jC24 = zip(*[
        make_24((0, 1, 2, 3), (0, 2, 1, 3), (0, 0, 0, 0)),
        make_24((0, 1, 3, 2), (0, 3, 1, 2), (0, 0, 0, 0)),
        make_24((1, 0, 2, 3), (1, 2, 0, 3), (1, 0, 0, 0)),
        make_24((2, 0, 1, 3), (2, 1, 0, 3), (0, 1, 0, 0)),
    ])
    cov24, _, inf24 = eval_ens(L_I0, L_C0, jI24, jC24, [1.0, 2.5, 0.4, 5.0])
    assert cov24 > 0 and inf24 < float(F(33, 400))

    # (B) Pure sign-indefinite 3<->3 on 1-flipped background
    L_Ibg, L_Cbg = L_I0.copy(), L_C0.copy()
    for sh in product(range(L), repeat=4):
        dI, dC = make_24((0, 1, 2, 3), (0, 2, 1, 3), sh)
        L_Ibg += dI; L_Cbg += dC
    jI33, jC33 = zip(*[make_33(sh) for sh in [(0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0)]])
    cov33, varI33, inf33 = eval_ens(L_Ibg, L_Cbg, jI33, jC33, [1.0, 1.0, 1.0, 1.0])
    assert abs(cov33) < 1e-16 and varI33 > 0 and inf33 < float(F(1, 16))

    # (C) Joint 3<->3 + 2<->4 on 1-flipped background
    jIJ = [jI33[0], jI33[1], make_24((0, 1, 3, 2), (0, 3, 1, 2), (0, 0, 0, 0))[0],
           make_24((1, 0, 2, 3), (1, 2, 0, 3), (1, 0, 0, 0))[0]]
    jCJ = [jC33[0], jC33[1], make_24((0, 1, 3, 2), (0, 3, 1, 2), (0, 0, 0, 0))[1],
           make_24((1, 0, 2, 3), (1, 2, 0, 3), (1, 0, 0, 0))[1]]
    covJ, _, infJ = eval_ens(L_Ibg, L_Cbg, jIJ, jCJ, [1.0, 1.0, 3.0, 0.2])
    assert infJ < float(F(61, 200))

    # Exact bare & screened shear vertices of single 2->4 flip (0,1,2,3)<->(0,2,1,3)
    k0, k1, k2, k3 = sp.symbols("k0 k1 k2 k3", real=True)
    kvec = sp.Matrix([k0, k1, k2, k3])
    s1_0, s2_0 = simplex_verts((0, 1, 2, 3)), simplex_verts((0, 2, 1, 3))
    T0 = list(s1_0 & s2_0)
    p0, q0 = next(iter(s1_0 - s2_0)), next(iter(s2_0 - s1_0))
    VC_b = sp.Rational(1, 8) * 2 * (kvec.dot(sp.Matrix(p0) - sp.Matrix(q0))) ** 2
    VI_b = sp.Rational(1, 60) * (
        4 * (kvec.dot(sp.Matrix(p0) - sp.Matrix(q0))) ** 2
        + 2 * sum((kvec.dot(sp.Matrix(p0) - sp.Matrix(a))) ** 2
                  + (kvec.dot(sp.Matrix(q0) - sp.Matrix(a))) ** 2 for a in T0)
    )
    assert VC_b.subs({k0: 0, k1: 1, k2: -1, k3: 0}) == 1
    assert VI_b.subs({k0: 0, k1: 1, k2: -1, k3: 0}) == sp.Rational(8, 15)
    assert VC_b.subs({k0: 1, k1: 0, k2: 0, k3: -1}) == 0
    assert VI_b.subs({k0: 1, k1: 0, k2: 0, k3: -1}) == sp.Rational(2, 15)

    # Screened exact identity V_C^scr = 1 / (1 + 2 R_C(e_1 - e_2)) on L=12 torus
    L_s = 12
    _, sI = green_table(L_s, True)
    _, sC = green_table(L_s, False)
    m = sI > 1e-12
    iI = np.zeros_like(sI); iI[m] = 1.0 / sI[m]
    iC = np.zeros_like(sC); iC[m] = 1.0 / sC[m]
    GI, GC = np.fft.ifftn(iI).real, np.fft.ifftn(iC).real
    verts6 = [p0, q0] + T0
    G6I = np.array([[GI[tuple((np.array(verts6[r]) - np.array(verts6[c])) % L_s)] for c in range(6)] for r in range(6)])
    G6C = np.array([[GC[tuple((np.array(verts6[r]) - np.array(verts6[c])) % L_s)] for c in range(6)] for r in range(6)])
    D6I, D6C = np.zeros((6, 6)), np.zeros((6, 6))
    D6C[0, 0] = D6C[1, 1] = 2.0; D6C[0, 1] = D6C[1, 0] = -2.0
    D6I[0, 0] = D6I[1, 1] = 4.0; D6I[0, 1] = D6I[1, 0] = -4.0
    for idx in range(2, 6):
        for r in (0, 1):
            D6I[r, r] += 2.0; D6I[idx, idx] += 2.0; D6I[r, idx] -= 2.0; D6I[idx, r] -= 2.0
    X = np.array(verts6, dtype=float)
    TI = X.T @ ((1.0 / 60.0) * D6I @ np.linalg.inv(np.eye(6) + G6I @ D6I)) @ X
    TC = X.T @ ((1.0 / 8.0) * D6C @ np.linalg.inv(np.eye(6) + G6C @ D6C)) @ X
    kpar, kperp = np.array([0., 1., -1., 0.]), np.array([1., 0., 0., -1.])
    RC_12 = 2.0 * (GC[(0, 0, 0, 0)] - GC[(0, 1, L_s - 1, 0)])
    np.testing.assert_allclose(kpar @ TC @ kpar, 1.0 / (1.0 + 2.0 * RC_12), rtol=1e-12)
    assert abs(kperp @ TC @ kperp) < 1e-14 and (kperp @ TI @ kperp) > 0.13
    print(f"Finite 3^4 checks: Cov_24={cov24:.3e}>0 (inf={inf24:.5f}), Cov_33={cov33:.2e} (Var_I={varI33:.3e}, inf={inf33:.5f}), "
          f"inf_joint={infJ:.5f}")
    print(f"L=12 screened 2->4 shear: V_C(par)={kpar@TC@kpar:.6f}, V_I(par)={kpar@TI@kpar:.6f}, "
          f"V_C(perp)=0, V_I(perp)={kperp@TI@kperp:.6f}")


if __name__ == "__main__":
    chosen_6 = verify_24_local_and_bruhat()
    A1, B1 = verify_rayleigh_foster_bounds(chosen_6)
    verify_33_and_periodic_windows(chosen_6, A1, B1)
    verify_finite_torus_and_shear(A1, B1)
    print("ALL MACRO BISTELLAR CHECKS PASSED!")
