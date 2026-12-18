"""A congruence family for d_1(n) modulo powers of 5, by the localization method.

Claim: if 12n = 1 mod 5^a, then d_1(n) = 0 mod 5^floor(a/2), where
sum d_1(n) q^n = (q^2; q^2) / (q; q)^4. LOCALIZATION_CONGRUENCES.md gives the
argument; this file carries out every computation in it. Each test is named after
the step of the argument it checks. Everything here is computed from proved
identities: the modular equation and the fundamental relations are proved below
by the valence formula, and the rest is exact algebra on top of them.
"""

import math
from fractions import Fraction

import pytest
from flint import fmpq_poly

from cue_series import (
    EtaQuotient,
    GenusZeroLocalization,
    QSeries,
    gamma0_cusps,
    prove_eta_identity,
    u_operator_order_bound,
    u_polynomial,
)
from cue_series.products import eta_quotient

x = EtaQuotient({1: -3, 2: 1, 5: -1, 10: 3})  # Hauptmodul of Gamma_0(10)
z = EtaQuotient({1: -5, 2: 5, 5: 1, 10: -1})  # z = 1 + 5x
A = EtaQuotient({1: -4, 2: 1, 25: 4, 50: -1})  # q^2 D_1(q) / D_1(q^25)

# x^5 + sum_j a_j(x(5 tau)) x^j = 0
MODULAR_EQUATION = [
    [0, -1, -20, -150, -500, -625],
    [0, -15, -305, -2325, -7875, -10000],
    [0, -85, -1750, -13525, -46500, -60000],
    [0, -215, -4475, -35000, -122000, -160000],
    [0, -205, -4300, -34000, -120000, -160000],
]
KAPPA = {0: 2, 1: 0}  # U^(i)(x^m / z^n) has denominator z^(5n + kappa_i)


def dilate(f, k):
    return EtaQuotient({d * k: r for d, r in f.exponents.items()})


def v5(c):
    c = Fraction(c)
    if c == 0:
        return math.inf
    v, num, den = 0, c.numerator, c.denominator
    while num % 5 == 0:
        num, v = num // 5, v + 1
    while den % 5 == 0:
        den, v = den // 5, v - 1
    return v


def pi(i, m, r):
    """Lower bounds for the 5-adic valuations in Theorem A."""
    if i == 1:
        return max(0, (5 * r + 4) // 6) if m == 0 else max(0, (5 * r - m - 1) // 6)
    return max(0, (5 * r - m - 10) // 6)


def low(i, m):
    """The least power of x in U^(i)(x^m / z^n)."""
    return math.ceil(m / 5) if i == 1 else math.ceil((m + 2) / 5)


def theta(i, m):
    """The spaces V^(i): theta^(1) for odd alpha, theta^(0) for even alpha."""
    return max(0, (5 * m - 13) // 6) if i == 1 else max(0, (5 * m - 10) // 6)


def psi(alpha):
    return 5 ** (alpha + 1) // 12


# -- Setup: identities proved by the valence formula ---------------------------


def test_setup_identities():
    assert prove_eta_identity([(1, z), (-1, EtaQuotient()), (-5, x)]).holds
    assert A.is_modular(50) and A.character() == 1
    for f, poles in ((x, {0: -1}), (z, {0: -1})):
        orders = {c: f.order_at_cusp(c, 10) for c in gamma0_cusps(10)}
        assert {c: o for c, o in orders.items() if o < 0} == poles
    x5 = dilate(x, 5)
    terms = [(1, x**5)]
    for j, a in enumerate(MODULAR_EQUATION):
        terms += [(c, x5**k * x**j) for k, c in enumerate(a) if c]
    assert prove_eta_identity(terms).holds


def fundamental_relation(i, j):
    """U^(i)(x^j) = P(x) / z^k, proved by u_polynomial (the valence formula)."""
    f = (A if i == 0 else EtaQuotient()) * x**j
    k = KAPPA[i]
    g = f * dilate(z, 5) ** k
    for c in gamma0_cusps(10):
        if c != 0:
            assert u_operator_order_bound(g, 5, c, 10) >= 0
    P = u_polynomial(g, 5, x, 10)
    return [P.get(r, 0) for r in range(max(P) + 1)], k


@pytest.fixture(scope="module")
def G():
    relations = {i: [fundamental_relation(i, j) for j in range(5)] for i in (0, 1)}
    return GenusZeroLocalization(5, MODULAR_EQUATION, relations)


def test_setup_z_equation(G):
    # sum_k B_k(z(5 tau)) z^k = 0 with B_0 = -z(5 tau)^5
    assert (G.b0_sign, G.e) == (-1, 5)


# -- Step 0: L_alpha, and the first cases --------------------------------------


def L_series(alpha, terms):
    lam = 3
    for a in range(2, alpha + 1):
        lam += 4 * 5 ** (a - 1) if a % 2 == 0 else 2 * 5 ** (a - 1)
    assert (12 * lam - 1) % 5**alpha == 0
    d1 = eta_quotient({2: 1, 1: -4}, prec=5**alpha * terms + lam + 1)
    s = QSeries([d1[5**alpha * n + lam] for n in range(terms)], 1, terms + 1)
    prefactor = eta_quotient(
        {5: 4, 10: -1} if alpha % 2 else {1: 4, 2: -1}, prec=terms + 1
    )
    return (prefactor * s).O(terms + 1)


def expansion(f, prec):
    lead = int(f.order_at_cusp(math.inf))
    return QSeries([1], lead) * eta_quotient(f.exponents, prec=max(prec - lead, 1))


def test_step0_lambda():
    # 12 lambda_a - 1 = 7 * 5^a (a odd), 11 * 5^a (a even), so 0 < lambda_a < 5^a
    lam = 3
    for a in range(1, 40):
        if a > 1:
            lam += 4 * 5 ** (a - 1) if a % 2 == 0 else 2 * 5 ** (a - 1)
        assert 12 * lam - 1 == (7 if a % 2 else 11) * 5**a and 0 < lam < 5**a


def test_step0_L_alpha_matches_d1(G):
    P, k = G.apply(0, [1], 0)  # L_1 = U^(0)(1)
    xq, zq = expansion(x, 31), expansion(z, 31)
    for alpha in range(1, 4):
        if alpha > 1:
            P, k = G.apply((alpha - 1) % 2, P, k)
        numerator = G.over(P, k, psi(alpha))
        value = sum(
            (c * xq**r for r, c in enumerate(numerator) if c), QSeries((), 0, 31)
        )
        assert (
            (value * zq.inverse() ** psi(alpha) - L_series(alpha, 30)).O(31).is_zero()
        )


# -- Step 1: Theorem A for all m, n ---------------------------------------------


def check_relation(G, i, m, n):
    P, _ = G.apply(i, [0] * m + [1], n, denominator=5 * n + KAPPA[i])
    assert all(isinstance(c, int) for c in P)
    for r, c in enumerate(P):
        if r < low(i, m):
            assert c == 0
        else:
            assert v5(c) >= pi(i, m, r), (i, m, n, r)
    return P


def test_step1_base_cases(G):
    for i in (0, 1):
        for m in range(5):
            for n in range(1, 6):
                check_relation(G, i, m, n)


def test_step1_modular_equation_valuations():
    # induction on m: needs v(a_(j,l)) >= floor((5l + j)/6), and a_j(0) = 0
    for j, a in enumerate(MODULAR_EQUATION):
        assert a[0] == 0
        for t, c in enumerate(a):
            assert v5(c) >= (5 * t + j) // 6


def w_hat(G, k):
    return G.B[k] * fmpq_poly([1, 5]) ** (5 * (k - 1))


def test_step1_z_equation_valuations(G):
    # induction on n: needs v(w(k)_l) >= floor((5l + 5)/6), w(k) = B_k(x) z^(5(k-1))
    for k in range(1, 6):
        w = w_hat(G, k)
        for t in range(w.degree() + 1):
            assert w[t].q == 1 and v5(int(w[t].p)) >= (5 * t + 5) // 6


def test_step1_spot_checks(G):
    # Theorem A away from the base cases, as consequences of the induction
    for i in (0, 1):
        for m, n in [(7, 3), (12, 9), (20, 15), (3, 11)]:
            check_relation(G, i, m, n)


# -- Step 2: the induction inequalities ---------------------------------------


def test_step2_inequalities():
    """Proved by hand in LOCALIZATION_CONGRUENCES.md; checked here on a range."""
    deviant = []
    for m in range(1, 60):
        for r in range(low(1, m), 80):
            if theta(1, m) + pi(1, m, r) - theta(0, r) < 1:
                deviant.append((m, r))
        for r in range(low(0, m), 80):
            assert theta(0, m) + pi(0, m, r) - theta(1, r) >= 0
    assert deviant == [(1, 1), (2, 1), (3, 1)]


# -- Step 3: periodicity in n ---------------------------------------------------


def test_step3_recurrences_mod_5_and_25(G):
    # w(1..4) = 0 mod 5, w(5) = 1 mod 5: coefficients repeat with period 5 mod 5.
    for k in range(1, 5):
        assert all(int(c.p) % 5 == 0 for c in w_hat(G, k).coeffs())
    assert [int(c.p) % 5 for c in w_hat(G, 5).coeffs()][0] == 1
    assert all(int(c.p) % 5 == 0 for c in w_hat(G, 5).coeffs()[1:])
    # Mod 25 only the constant terms survive: 5, -10, 10, -5, 1, from 1 - (1 - X)^5.
    for k in range(1, 6):
        w = w_hat(G, k)
        assert int(w[0].p) == (-1) ** (k + 1) * math.comb(5, k)
        assert all(v5(int(w[t].p)) >= 2 for t in range(1, w.degree() + 1))


def test_step3_period_25():
    # the scalar recurrence c(n) = 5c(n-1) - 10c(n-2) + 10c(n-3) - 5c(n-4) + c(n-5)
    # has period dividing 25 modulo 25, from any initial values
    for start in (
        [1, 0, 0, 0, 0],
        [0, 1, 0, 0, 0],
        [0, 0, 1, 0, 0],
        [0, 0, 0, 1, 0],
        [0, 0, 0, 0, 1],
    ):
        seq = list(start)
        for n in range(5, 5 + 25 + 5):
            seq.append(
                (
                    5 * seq[n - 1]
                    - 10 * seq[n - 2]
                    + 10 * seq[n - 3]
                    - 5 * seq[n - 4]
                    + seq[n - 5]
                )
                % 25
            )
        assert seq[25:30] == [s % 25 for s in start]


REPRESENTATIVES = [2, 7, 12, 17, 22]  # n = 2 mod 5, one period modulo 25


def test_step3_deviant_coefficients(G):
    # h_1(m, n, 1) = 1 mod 5 for m <= 3 and n = 2 mod 5 (period 5 mod 5)
    for m in (1, 2, 3):
        P, _ = G.apply(1, [0] * m + [1], 2, denominator=10)
        assert P[1] % 5 == 1


# -- Step 4: the kernel of Omega is stable ------------------------------------


def omega_form(G, n):
    """Omega(f') mod 5, for f in V^(1)_n with Omega(f) = 0 and
    f' = U^(0)(U^(1)(f)) / 5, as a linear form over Z/5 in the parameters
    (u, s(2), s(3), s(4), ..., s(15)), where s(1) = 5u - s(2) - s(3).
    Only m <= 15 can contribute (see the write-up)."""
    c1 = {}
    for m in range(1, 16):
        P, _ = G.apply(1, [0] * m + [1], n, denominator=5 * n)
        c1[m] = P
    c0 = {}
    for r in (1, 2, 3):
        P, _ = G.apply(0, [0] * r + [1], 5 * n, denominator=25 * n + 2)
        c0[r] = P

    def coeff(P, r):
        return P[r] if r < len(P) else 0

    # t(r) = sum_m s(m) c1(m, n, r) 5^theta1(m) / 5 for r = 1, 2, 3 (theta0(r) = 0),
    # as a form in the parameters; s(1) = 5u - s(2) - s(3).
    params = ["u"] + list(range(2, 16))

    def t_form(r):
        form = {p: Fraction(0) for p in params}
        for m in range(1, 16):
            c = Fraction(coeff(c1[m], r) * 5 ** theta(1, m), 5)
            if m == 1:
                form["u"] += 5 * c
                form[2] -= c
                form[3] -= c
            else:
                form[m] += c
        return form

    total = {p: Fraction(0) for p in params}
    for r in (1, 2, 3):
        t = t_form(r)
        assert all(c.denominator % 5 != 0 for c in t.values()), (n, r)  # t(r) integral
        weight = sum(coeff(c0[r], w) for w in (1, 2, 3))  # theta1(w) = 0, w <= 3
        for p in params:
            total[p] += t[p] * weight
    for p, c in total.items():
        assert c.denominator % 5 != 0, (n, p, c)  # every t(r) is 5-integral
    return {p: (c.numerator * pow(c.denominator, -1, 5)) % 5 for p, c in total.items()}


@pytest.mark.parametrize("n", REPRESENTATIVES)
def test_step4_kernel_is_stable(G, n):
    form = omega_form(G, n)
    assert all(c == 0 for c in form.values()), form


def test_step4_base_case(G):
    # L_1 is in V^(1)_2 with Omega(L_1) = 0 mod 5
    numerator = G.over(*G.apply(0, [1], 0), psi(1))
    assert numerator[0] == 0
    assert all(v5(c) >= theta(1, m) for m, c in enumerate(numerator) if m)
    assert sum(numerator[1:4]) % 5 == 0


# -- The conclusion, directly, for small alpha -------------------------------


def test_conclusion_small_alpha(G):
    """L_alpha / 5^floor(alpha/2) in V^(alpha mod 2)_psi(alpha), with Omega = 0 for
    odd alpha, and the exact power of 5, for alpha <= 4."""
    P, k = G.apply(0, [1], 0)
    exact = []
    for alpha in range(1, 5):
        if alpha > 1:
            P, k = G.apply((alpha - 1) % 2, P, k)
        numerator = G.over(P, k, psi(alpha))
        beta = alpha // 2
        assert all(c % 5**beta == 0 for c in numerator)
        s = [c // 5**beta for c in numerator]
        i = alpha % 2
        assert all(v5(c) >= theta(i, m) for m, c in enumerate(s) if m)
        if i == 1:
            assert sum(s[1:4]) % 5 == 0
        exact.append(v5(math.gcd(*numerator)))
    assert exact == [0, 1, 1, 2]
