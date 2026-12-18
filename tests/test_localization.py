"""The localization method: U_ell identities and Smoot's proof for d_2(n) mod 3^a.

Reproduces the computational content of N. A. Smoot, "A congruence family for
2-elongated plane partitions: an application of the localization method",
J. Number Theory (2022), arXiv:2111.07131: if 8n = 1 mod 3^a, then
d_2(n) = 0 mod 3^(2 floor(a/2) + 1), where
sum d_2(n) q^n = (q^2; q^2)^2 / (q; q)^7. The curve is X_0(6), with Hauptmodul
x (an eta quotient), z = 1 + 9x, and the operators U^(1) = U_3 and
U^(0) = U_3(A * .), A = q D_2(q) / D_2(q^9) on Gamma_0(18).

One misprint was found: Corollary 3.8 states h_1(m, 3n+1, 1) = 0 mod 9, but the
proof of Theorem 4.2 uses h_1(m, 3n+1, 1) = 1 mod 9, which is what holds.
"""

import math

import pytest

from cue_series import (
    EtaQuotient,
    GenusZeroLocalization,
    QSeries,
    prove_eta_identity,
    prove_U_identity,
    u_operator_order_bound,
    u_polynomial,
)
from cue_series.products import eta_quotient

# -- U_ell identities -----------------------------------------------------------


def test_ramanujan_p_5n_plus_4():
    # sum p(5n+4) q^n = 5 (q^5; q^5)^5 / (q; q)^6, as U_5 of eta(25 tau)/eta(tau)
    f = EtaQuotient({1: -1, 25: 1})
    rhs = EtaQuotient({1: -6, 5: 6})
    assert u_operator_order_bound(f, 5, 0, 5) == -1
    assert prove_U_identity(f, 5, [(5, rhs)], 5).holds
    result = prove_U_identity(f, 5, [(4, rhs)], 5)
    assert not result.holds and result.order == 1


def test_prove_U_identity_rejects_non_modular_input():
    with pytest.raises(ValueError):
        prove_U_identity(EtaQuotient({1: -1, 5: 1}), 5, [], 5)
    with pytest.raises(ValueError):
        prove_U_identity(EtaQuotient({1: -1, 25: 1}), 5, [], 7)


# -- Smoot's d_2(n) mod powers of 3 -------------------------------------------

x = EtaQuotient({1: -5, 2: 1, 3: -1, 6: 5})
z = EtaQuotient({1: -9, 2: 9, 3: 3, 6: -3})
A = EtaQuotient({1: -7, 2: 2, 9: 7, 18: -2})

# x^3 + sum_j a_j(x(3 tau)) x^j = 0 (Smoot, Theorem 2.14)
MODULAR_EQUATION = [
    [0, -1, -18, -81],
    [0, -15, -279, -1296],
    [0, -57, -1080, -5184],
]

# Appendix II: U^(1)(x^l) and z * U^(0)(x^l), l = 0, 1, 2
U1 = [
    [1],
    [0, 19, 360, 1728],
    [0, 10, 1269, 41904, 585792, 3732480, 8957952],
]
ZU0 = [
    [0, 33, 1392, 21120, 138240, 331776],
    [0, 12, 2325, 121080, 2915136, 37988352, 277696512, 1074954240, 1719926784],
    [
        0,
        1,
        1213,
        176005,
        10225152,
        318757248,
        6012278784,
        72239910912,
        558546223104,
        2698565124096,
        7430083706880,
        8916100448256,
    ],
]


def dilate(f, k):
    return EtaQuotient({d * k: r for d, r in f.exponents.items()})


def expansion(f, prec):
    lead = int(f.order_at_cusp(math.inf))
    return QSeries([1], lead) * eta_quotient(f.exponents, prec=max(prec - lead, 1))


def as_list(coefficients):
    return [coefficients.get(k, 0) for k in range(max(coefficients) + 1)]


@pytest.fixture(scope="module")
def G():
    return GenusZeroLocalization(
        9,
        MODULAR_EQUATION,
        {1: [(P, 0) for P in U1], 0: [(P, 1) for P in ZU0]},
    )


def test_z_and_modular_equation():
    assert prove_eta_identity([(1, z), (-1, EtaQuotient()), (-9, x)]).holds
    x3 = dilate(x, 3)
    terms = [(1, x**3)]
    for j, a in enumerate(MODULAR_EQUATION):
        terms += [(c, x3**k * x**j) for k, c in enumerate(a) if c]
    assert prove_eta_identity(terms).holds


@pytest.mark.parametrize("power", range(3))
def test_fundamental_relations(power):
    assert as_list(u_polynomial(x**power, 3, x, 6)) == U1[power]
    # z * U_3(A x^power) = U_3(A x^power z(3 tau))
    assert as_list(u_polynomial(A * x**power * dilate(z, 3), 3, x, 6)) == ZU0[power]


@pytest.mark.parametrize(
    "i, m, n", [(i, m, n) for i in (0, 1) for m, n in [(0, 2), (1, 1), (2, 3), (5, 4)]]
)
def test_operators_match_q_series(G, i, m, n):
    prec = 40
    xs, zs, As = (expansion(f, 3 * prec + 10) for f in (x, z, A))
    lhs = (xs**m * zs.inverse() ** n * (As if i == 0 else 1)).sift(3).O(prec)
    P, k = G.apply(i, [0] * m + [1], n)
    xq, zq = expansion(x, prec), expansion(z, prec)
    rhs = sum((c * xq**r for r, c in enumerate(P) if c), QSeries((), 0, prec))
    assert (lhs - rhs * zq.inverse() ** k).O(prec).is_zero()


def v3(n):
    n, v = abs(n), 0
    while n and n % 3 == 0:
        n, v = n // 3, v + 1
    return v if n else math.inf


def pi0(m, r):
    return max(0, (3 * r - m) // 4 - 1)


def pi1(m, r):
    if 1 <= m <= 3:
        return 0 if r == 1 else (3 * r + 1) // 4
    return (3 * r - m + 1) // 4


def theta(m):
    return 0 if m <= 3 else 2 if m <= 6 else (3 * m - 3) // 4 - 1


@pytest.fixture(scope="module")
def h(G):
    """h_i(m, n, r) of Theorem 3.4 for 1 <= m, n <= 9, checking the theorem."""
    table = {}
    for i, pi, kappa, delta in ((1, pi1, 0, 0), (0, pi0, 1, 1)):
        for m in range(1, 10):
            for n in range(1, 10):
                P, _ = G.apply(i, [0] * m + [1], n, denominator=3 * n + kappa)
                for r, c in enumerate(P):
                    assert isinstance(c, int)
                    if r < math.ceil((m + delta) / 3):
                        assert c == 0
                    else:
                        assert v3(c) >= pi(m, r), (i, m, n, r)
                        table[i, m, n, r] = c // 3 ** pi(m, r)
    return table


def test_theorem_3_4(h):
    assert len(h) > 1000


def test_corollaries_3_7_and_3_8(h):
    def H(i, m, n, r):
        return h.get((i, m, n, r), 0)

    assert all(
        (c - H(i, m, n - 3, r)) % 3 == 0 for (i, m, n, r), c in h.items() if n > 3
    )
    assert all(H(1, m, 1, 2) % 3 == 0 and H(0, m, 3, 4) % 3 == 0 for m in (1, 2, 3))
    assert all(H(1, m, 1, 4) % 3 == 0 for m in range(1, 7))
    assert all(
        (H(1, m, 3 * n + 1, r) - H(1, m, 1, r)) % 9 == 0
        for r in range(1, 6)
        for m in range(1, min(3 * r, 9) + 1)
        for n in (1, 2)
    )
    assert all(
        (H(0, m, 3 * n, r) - H(0, m, 3, r)) % 9 == 0
        for m in range(1, 10)
        for r in range(1, 9)
        for n in (2, 3)
    )
    # The paper prints "= 0 mod 9"; its proof of Theorem 4.2 needs, and uses, 1.
    assert all(H(1, m, 3 * n + 1, 1) % 9 == 1 for m in (1, 2, 3) for n in (0, 1, 2))


def L_series(alpha, terms):
    """L_alpha as a q-series, from the values of d_2."""
    lam = next(t for t in range(1, 3**alpha + 1) if (8 * t - 1) % 3**alpha == 0)
    d2 = eta_quotient({2: 2, 1: -7}, prec=3**alpha * terms + lam + 1)
    s = QSeries([d2[3**alpha * n + lam] for n in range(terms)], 1, terms + 1)
    prefactor = eta_quotient(
        {3: 7, 6: -2} if alpha % 2 else {1: 7, 2: -2}, prec=terms + 1
    )
    return (prefactor * s).O(terms + 1)


def L_alpha(G, alpha_max):
    """(alpha, numerator over z^psi(alpha)) for 1 <= alpha <= alpha_max."""
    P, k = ZU0[0], 1  # L_1 = U^(0)(1)
    for alpha in range(1, alpha_max + 1):
        if alpha > 1:
            P, k = G.apply((alpha - 1) % 2, P, k)
        yield alpha, G.over(P, k, 3 ** (alpha + 1) // 8)


def test_theorem_1_3(G):
    """(1 + 9x)^psi L_alpha / 3^beta is in Z[x], and the power of 3 is exact."""
    for alpha, P in L_alpha(G, 4):
        psi, beta = 3 ** (alpha + 1) // 8, 2 * (alpha // 2) + 1
        assert all(isinstance(c, int) for c in P)
        assert v3(math.gcd(*P)) == beta
        terms = 30
        xq, zq = expansion(x, terms + 1), expansion(z, terms + 1)
        value = sum(
            (c * xq**r for r, c in enumerate(P) if c), QSeries((), 0, terms + 1)
        )
        assert (
            (value * zq.inverse() ** psi - L_series(alpha, terms))
            .O(terms + 1)
            .is_zero()
        )


@pytest.mark.slow
def test_induction_spaces(G):
    """L_alpha / 3^beta lies in V^(1) for odd alpha and V^(0) for even alpha."""
    for alpha, P in L_alpha(G, 6):
        beta = 2 * (alpha // 2) + 1
        assert all(isinstance(c, int) and c % 3**beta == 0 for c in P)
        s = [c // 3**beta for c in P]
        assert s[0] == 0
        assert all(v3(s[m]) >= theta(m) for m in range(1, len(s)))
        if alpha % 2:
            assert sum(s[1:4]) % 9 == 0
