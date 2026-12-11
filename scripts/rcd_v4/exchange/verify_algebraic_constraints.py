"""Exact symbolic/algebraic checks for RCD_SPEC §48 (Gisin-Polchinski, 5-clique KO-dim 6, N_gen >= 3)."""
import numpy as np
import sympy as sp


def verify_gisin_polchinski():
    """Verify the exact superluminal signaling gap of local score-reweighted Born rules."""
    beta, c0, c1 = sp.symbols("beta C_0 C_1", real=True)
    w0, w1 = sp.exp(beta * c0), sp.exp(beta * c1)
    # Alice steers Bob's maximally entangled qubit into Z-basis or X-basis ensembles of I/2.
    P_Z0 = sp.Rational(1, 2) * (w0 * 1 / (w0 * 1 + w1 * 0)) + sp.Rational(1, 2) * (0)
    P_X0 = w0 * sp.Rational(1, 2) / (w0 * sp.Rational(1, 2) + w1 * sp.Rational(1, 2))
    gap = sp.simplify(P_Z0 - P_X0)
    expected = sp.Rational(1, 2) * sp.tanh(beta * (c1 - c0) / 2)
    assert sp.simplify((gap - expected).rewrite(sp.exp)) == 0
    print("48.1 Gisin-Polchinski signaling gap verified:", expected)


def build_fermions(n):
    dim = 1 << n
    a, adag = [], []
    for j in range(n):
        mat = np.zeros((dim, dim), dtype=complex)
        for s in range(dim):
            if (s >> j) & 1:
                sign = -1 if (bin(s & ((1 << j) - 1)).count("1") % 2) else 1
                mat[s ^ (1 << j), s] = sign
        a.append(mat)
        adag.append(mat.conj().T)
    gamma = np.diag([(-1) ** bin(s).count("1") for s in range(dim)]).astype(complex)
    return a, adag, gamma


def verify_5clique_ko6_and_connes():
    """Verify KO-dim 6 on Λ(C^5), order-one exclusion of Phi(phi_X), and Pati-Salam -> SM breaking by M_R."""
    # Check KO signs for n = d + 1 vertices (n = 3, 4, 5)
    ko_table = {}
    for n in (3, 4, 5):
        a, adag, gamma = build_fermions(n)
        dim = 1 << n
        C = np.eye(dim, dtype=complex)
        for j in range(n):
            C = C @ (a[j] + adag[j])
        eps = int(round(np.real((C @ C.conj())[0, 0])))
        eps_pp = int(round(np.real((C @ gamma.conj() @ np.linalg.inv(C))[0, 0] / gamma[0, 0])))
        X0 = a[0] + adag[0]
        Y0 = -1j * (a[0] - adag[0])
        eps_pX = int(round(np.real(np.trace(C @ X0.conj() @ np.linalg.inv(C) @ X0) / dim)))
        eps_pY = int(round(np.real(np.trace(C @ Y0.conj() @ np.linalg.inv(C) @ Y0) / dim)))
        assert eps_pX == eps_pY
        ko_table[n] = (eps, eps_pX, eps_pp)
    assert ko_table[3] == (-1, +1, -1)  # d=2: KO-dim 2
    assert ko_table[4] == (+1, -1, +1)  # d=3: not KO-dim 6
    assert ko_table[5] == (+1, +1, -1)  # d=4 (5-clique): EXACT KO-dim 6!

    # Detailed checks on Λ(C^5)
    rng = np.random.default_rng(42)
    a, adag, gamma = build_fermions(5)
    C_plus = np.eye(32, dtype=complex)
    for j in range(5):
        C_plus = C_plus @ (a[j] + adag[j])
    C_X = (a[0] + adag[0]) @ (a[1] + adag[1]) @ (a[2] + adag[2])
    x_p = [1, 2, 4, 7]
    x_ap, x_ap_s = [], []
    for x in x_p:
        v = C_X[:, x]
        idx = int(np.argmax(np.abs(v)))
        x_ap.append(idx)
        x_ap_s.append(np.real(v[idx]))

    # Verify exact hypercharge Y = (1/2) N_Y - (1/3) N_X and B-L = 1 - (2/3) N_X + anomaly traces
    N_X = sum(adag[i] @ a[i] for i in (0, 1, 2))
    N_Y = sum(adag[i] @ a[i] for i in (3, 4))
    Y_op = 0.5 * N_Y - (1.0 / 3.0) * N_X
    BL_op = np.eye(32) - (2.0 / 3.0) * N_X
    P_even = 0.5 * (np.eye(32) + gamma)
    assert abs(np.trace(P_even @ Y_op)) < 1e-14
    assert abs(np.trace(P_even @ Y_op @ Y_op @ Y_op)) < 1e-14
    assert np.linalg.norm(C_plus @ Y_op.conj() @ np.linalg.inv(C_plus) + Y_op) < 1e-14
    assert np.linalg.norm(C_plus @ BL_op.conj() @ np.linalg.inv(C_plus) + BL_op) < 1e-14

    def ps_rep(qL, qR, m4):
        M = np.zeros((32, 32), dtype=complex)
        for x in x_p:
            for r in range(2):
                for c in range(2):
                    M[x + ([1, 2][r] << 3), x + ([1, 2][c] << 3)] = qL[r, c]
                    M[x + ([3, 0][r] << 3), x + ([3, 0][c] << 3)] = qR[r, c]
        for y in range(4):
            for r in range(4):
                for c in range(4):
                    M[x_ap[r] + (y << 3), x_ap[c] + (y << 3)] = x_ap_s[r] * x_ap_s[c] * m4[r, c]
        return M

    def rand_q():
        al, be = rng.normal() + 1j * rng.normal(), rng.normal() + 1j * rng.normal()
        return np.array([[al, be], [-np.conj(be), np.conj(al)]])

    def rand_sm():
        lam = rng.normal() + 1j * rng.normal()
        m4 = np.zeros((4, 4), dtype=complex)
        m4[:3, :3] = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        m4[3, 3] = lam
        return ps_rep(rand_q(), np.diag([lam, np.conj(lam)]), m4)

    def Jconj(M):
        return C_plus @ M.conj() @ np.linalg.inv(C_plus)

    A1, A2 = rand_sm(), rand_sm()
    JA2 = Jconj(A2)
    assert np.linalg.norm(A1 @ JA2 - JA2 @ A1) < 1e-14  # order zero
    assert np.linalg.norm(A1 @ gamma - gamma @ A1) < 1e-14  # even algebra

    # Weak Higgs Phi(phi_Y) passes order-one and J-reality; color triplet Phi(phi_X) FAILS order-one!
    phi_Y = rng.normal(size=2) + 1j * rng.normal(size=2)
    Phi_Y = phi_Y[0] * adag[3] + np.conj(phi_Y[0]) * a[3] + phi_Y[1] * adag[4] + np.conj(phi_Y[1]) * a[4]
    assert np.linalg.norm(Jconj(Phi_Y) - Phi_Y) < 1e-14
    cY = Phi_Y @ A1 - A1 @ Phi_Y
    assert np.linalg.norm(cY @ JA2 - JA2 @ cY) < 1e-14

    phi_X = rng.normal(size=3) + 1j * rng.normal(size=3)
    Phi_X = sum(phi_X[j] * adag[j] + np.conj(phi_X[j]) * a[j] for j in range(3))
    cX = Phi_X @ A1 - A1 @ Phi_X
    assert np.linalg.norm(cX @ JA2 - JA2 @ cX) > 1.0  # algebraically forbidden!

    # Majorana empty <-> full 5-clique operator M_R passes order-one on SM and breaks Pati-Salam -> SM!
    M_R = np.zeros((32, 32), dtype=complex)
    M_R[0, 31] = M_R[31, 0] = 1.0
    assert np.linalg.norm(Jconj(M_R) - M_R) < 1e-14
    assert np.linalg.norm(M_R @ gamma + gamma @ M_R) < 1e-14
    cM = M_R @ A1 - A1 @ M_R
    assert np.linalg.norm(cM @ JA2 - JA2 @ cM) < 1e-14

    # Check all three Pati-Salam extensions violate self-order-one with M_R:
    lam = rng.normal() + 1j * rng.normal()
    m4_base = np.zeros((4, 4), dtype=complex)
    m4_base[3, 3] = lam
    # (1) off-diagonal q_R
    S_b1 = ps_rep(np.eye(2), np.array([[lam, 1.0], [-1.0, np.conj(lam)]]), m4_base)
    assert np.linalg.norm((M_R @ S_b1 - S_b1 @ M_R) @ Jconj(S_b1) - Jconj(S_b1) @ (M_R @ S_b1 - S_b1 @ M_R)) > 1.0
    # (2) Hermitian leptoquark mixing
    m4_lq = m4_base.copy()
    m4_lq[0, 3] = m4_lq[3, 0] = 1.0
    S_b2 = ps_rep(np.eye(2), np.diag([lam, np.conj(lam)]), m4_lq)
    assert np.linalg.norm((M_R @ S_b2 - S_b2 @ M_R) @ Jconj(S_b2) - Jconj(S_b2) @ (M_R @ S_b2 - S_b2 @ M_R)) > 1.0
    # (3) unaligned lepton C vs q_R diagonal
    m4_un = m4_base.copy()
    m4_un[3, 3] = lam + 1.0
    S_b3 = ps_rep(np.eye(2), np.diag([lam, np.conj(lam)]), m4_un)
    assert np.linalg.norm((M_R @ S_b3 - S_b3 @ M_R) @ Jconj(S_b3) - Jconj(S_b3) @ (M_R @ S_b3 - S_b3 @ M_R)) > 1.0

    print("48.2 5-clique KO-dim 6, Phi(phi_X) exclusion, and Pati-Salam -> SM via M_R verified!")


def verify_anomaly_and_ngen3_pinch():
    """Verify unique SM hypercharge quantization and induced-gravity Kabat-contact N_gen >= 3 threshold."""
    YQ, Yu, Yd, YL, Ye = sp.symbols("Y_Q Y_u Y_d Y_L Y_e")
    eqs = [
        2 * YQ + Yu + Yd,                          # [SU(3)]^2 U(1)_Y
        3 * YQ + YL,                               # [SU(2)]^2 U(1)_Y
        6 * YQ + 3 * Yu + 3 * Yd + 2 * YL + Ye,    # [grav]^2 U(1)_Y
        6 * YQ**3 + 3 * Yu**3 + 3 * Yd**3 + 2 * YL**3 + Ye**3,  # [U(1)_Y]^3
    ]
    sols = sp.solve(eqs, [Yu, Yd, YL, Ye], dict=True)
    chiral_sols = [{k: v.subs(YQ, sp.Rational(1, 6)) for k, v in s.items()} for s in sols]
    assert {
        (s[Yu], s[Yd], s[YL], s[Ye]) for s in chiral_sols
    } == {
        (sp.Rational(-2, 3), sp.Rational(1, 3), sp.Rational(-1, 2), sp.Integer(1)),
        (sp.Rational(1, 3), sp.Rational(-2, 3), sp.Rational(-1, 2), sp.Integer(1)),
    }

    # Induced gravity Seeley-DeWitt A_1 and Kabat contact decomposition
    N = sp.Symbol("N_gen", integer=True, positive=True)
    A1_with_nuR = 12 * sp.Rational(-2, 3) + 4 * sp.Rational(1, 6) + 16 * N * sp.Rational(1, 6)
    A1_no_nuR = 12 * sp.Rational(-2, 3) + 4 * sp.Rational(1, 6) + 15 * N * sp.Rational(1, 6)
    A1_conf_Higgs = 12 * sp.Rational(-2, 3) + 16 * N * sp.Rational(1, 6)
    assert sp.simplify(A1_with_nuR - (8 * N - 22) / 3) == 0
    assert sp.simplify(A1_no_nuR - (15 * N - 44) / 6) == 0
    assert sp.simplify(A1_conf_Higgs - 8 * (N - 3) / 3) == 0

    for expr in (A1_with_nuR, A1_no_nuR):
        assert expr.subs(N, 1) < 0 and expr.subs(N, 2) < 0 and expr.subs(N, 3) > 0
    assert A1_conf_Higgs.subs(N, 3) == 0

    # Asymptotic freedom upper bounds
    b0_su3 = sp.Integer(11) - sp.Rational(4, 3) * N
    b0_su2 = sp.Rational(43, 6) - sp.Rational(4, 3) * N
    assert b0_su3.subs(N, 8) > 0 and b0_su3.subs(N, 9) < 0
    assert b0_su2.subs(N, 5) > 0 and b0_su2.subs(N, 6) < 0
    print("48.3 Unique hypercharges and 3 <= N_gen <= 5 induced-gravity / AF pinch verified!")


if __name__ == "__main__":
    verify_gisin_polchinski()
    verify_5clique_ko6_and_connes()
    verify_anomaly_and_ngen3_pinch()
    print("ALL §48 ALGEBRAIC CHECKS PASSED!")
