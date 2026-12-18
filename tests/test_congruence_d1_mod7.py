"""A congruence family for d_1(n) modulo powers of 7, by the localization method.

Claim: if 12n = 1 mod 7^a, then d_1(n) = 0 mod 7^floor(a/2), where
sum d_1(n) q^n = (q^2; q^2) / (q; q)^4. LOCALIZATION_CONGRUENCES.md (section 2)
gives the argument; this file carries out every computation in it, from the
modular equation and fundamental relations proved by the valence formula. The
curve is X_0(14), of genus 1, with the functions x, y, z of Banerjee and Smoot
(tests/test_localization_genus1.py); only the operator U^(0) = U_7(A1 * .)
differs from theirs. The fundamental relations take about 30 seconds, so the
tests that need them are marked slow.
"""

import math
from fractions import Fraction

import pytest
from flint import fmpq_poly

from cue_series import EtaQuotient, Localization, QSeries
from cue_series.products import eta_quotient
from test_localization_genus1 import (
    A_COEFFICIENTS,
    fundamental_relation,
    trim,
    v7,
    y0,
    z,
)
from test_localization_genus1 import pi as pi_bs

A1 = EtaQuotient({1: -4, 2: 1, 49: 4, 98: -1})  # q^4 D_1(q) / D_1(q^49)
KAPPA = {0: 2, 1: 0}  # U^(alpha)(y^beta x^m / z^n) has denominator z^(7n + kappa)

# U^(0): pi^(0)_(beta gamma)(m, r) = max(0, floor((7r - m + eps)/9)), all m
EPS0 = {(0, 0): -14, (0, 1): 0, (1, 0): -18, (1, 1): -4}
# theta^(i)_beta(m) = max(0, floor((7m + c)/9))
THETA_C = {(1, 0): -18, (1, 1): -4, (0, 0): -12, (0, 1): 2}
# the five coordinates where U^(1) can fail to gain a power of 7, and Omega
DEVIANT = [(0, 1), (0, 2), (0, 3), (1, 0), (1, 1)]
OMEGA = [1, -1, 1, 1, -1]  # Omega(f) = s_0(1) - s_0(2) + s_0(3) + s_1(0) - s_1(1)
# the coordinates with theta^(1) <= 1, the only ones that matter modulo 7 in step 4
SMALL = [(0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (1, 0), (1, 1), (1, 2), (1, 3)]


def pi(alpha, beta, gamma, m, r):
    if alpha == 1:
        return pi_bs(1, beta, gamma, m, r)  # Banerjee-Smoot's Appendix
    return max(0, (7 * r - m + EPS0[beta, gamma]) // 9)


def theta(i, beta, m):
    return max(0, (7 * m + THETA_C[i, beta]) // 9)


def psi(alpha):
    return 7 ** (alpha + 1) // 24


def monomial(beta, m, coefficient=1):
    P = [0] * m + [coefficient]
    return [P, []] if beta == 0 else [[], P]


@pytest.fixture(scope="module")
def G():
    relations = {}
    for alpha in (0, 1):
        for beta in (0, 1):
            values = []
            for j in range(14):
                Q, k = fundamental_relation(alpha, beta, j, multiplier=A1)
                assert k == KAPPA[alpha]
                values.append(([trim(P) for P in Q], k))
            relations[alpha, beta] = values
    return Localization(7, A_COEFFICIENTS, relations, rank=2)


# -- Setup ----------------------------------------------------------------------


def test_setup_A1():
    assert A1.is_modular(98) and A1.character() == 1
    assert A1.order_at_cusp(math.inf) == 4


def lam(alpha):
    value = 3
    for a in range(2, alpha + 1):
        value += 6 * 7 ** (a - 1) if a % 2 == 0 else 2 * 7 ** (a - 1)
    return value


def test_step0_lambda():
    # 12 lambda_a - 1 = 5 * 7^a (a odd), 11 * 7^a (a even), so 0 < lambda_a < 7^a
    for a in range(1, 40):
        assert 12 * lam(a) - 1 == (5 if a % 2 else 11) * 7**a and 0 < lam(a) < 7**a


def expansion(f, prec):
    lead = int(f.order_at_cusp(math.inf))
    return QSeries([1], lead) * eta_quotient(f.exponents, prec=max(prec - lead, 1))


def L_series(alpha, terms):
    d1 = eta_quotient({2: 1, 1: -4}, prec=7**alpha * terms + lam(alpha) + 1)
    s = QSeries([d1[7**alpha * n + lam(alpha)] for n in range(terms)], 1, terms + 1)
    prefactor = eta_quotient(
        {7: 4, 14: -1} if alpha % 2 else {1: 4, 2: -1}, prec=terms + 1
    )
    return (prefactor * s).O(terms + 1)


@pytest.mark.slow
def test_step0_L_alpha_matches_d1(G):
    terms = 25
    zq = expansion(z, terms + 1)
    xq = (zq - 1) * Fraction(1, 7)
    yq = (expansion(y0, terms + 1) - 1) * Fraction(1, 8)
    comps, k = [[1], []], 0
    for alpha in range(1, 4):
        comps, k = G.apply((alpha - 1) % 2, comps, k)
        N = G.over(comps, k, psi(alpha))
        value = sum(
            (c * xq**r for r, c in enumerate(N[0]) if c), QSeries((), 0, terms + 1)
        )
        value += yq * sum(
            (c * xq**r for r, c in enumerate(N[1]) if c), QSeries((), 0, terms + 1)
        )
        diff = value * zq.inverse() ** psi(alpha) - L_series(alpha, terms)
        assert diff.O(terms + 1).is_zero()


# -- Step 1: Theorem A ----------------------------------------------------------


def test_step1_modular_equation_valuations():
    for j, row in enumerate(A_COEFFICIENTS):
        for t, c in enumerate(row):
            assert v7(c) >= (7 * t + j - 6) // 9
    assert A_COEFFICIENTS[0][0] == 0


def w(G, k):
    """w(k) = -B_k(z) z^(7k - 14), a polynomial in x (B_1 is divisible by z^7)."""
    zz = fmpq_poly([1, 7])
    if k >= 2:
        return -G.B[k] * zz ** (7 * k - 14)
    q, r = divmod(-G.B[k], zz**7)
    assert r == 0
    return q


@pytest.mark.slow
def test_step1_z_equation_valuations(G):
    assert (G.b0_sign, G.e) == (1, 14)
    for k in range(1, 15):
        c = [Fraction(int(a.p), int(a.q)) for a in w(G, k).coeffs()]
        assert all(x.denominator == 1 for x in c)
        for t in range(1, len(c)):
            assert v7(c[t]) >= (7 * t + 17) // 9
        assert v7(c[0]) >= (0 if k in (7, 14) else 1)


@pytest.mark.slow
def test_step1_base_cases(G):
    for alpha in (0, 1):
        for beta in (0, 1):
            for m in range(14):
                for n in range(1, 15):
                    Q, _ = G.apply(
                        alpha, monomial(beta, m), n, denominator=7 * n + KAPPA[alpha]
                    )
                    for gamma in (0, 1):
                        for r, c in enumerate(Q[gamma]):
                            assert isinstance(c, int)
                            if (alpha, beta, m, gamma, r) == (1, 0, 0, 0, 0):
                                continue  # constant term of U_7(1/z^n); used times a_0
                            if r < 1 - gamma:
                                assert c == 0
                            elif c:
                                assert v7(c) >= pi(alpha, beta, gamma, m, r)


def input_bound(alpha, beta, gamma, m, r):
    """The bound Theorem A' provides for an input of (R_m): pi, except for the
    constant term of U_7(1/z^n) (alpha, beta, m, gamma, r = 1, 0, 0, 0, 0), which
    is only known to be an integer."""
    if (alpha, beta, m, gamma, r) == (1, 0, 0, 0, 0):
        return 0
    return pi(alpha, beta, gamma, m, r)


def test_step1_m_induction_small_inputs():
    """The induction on m with the actual valuations of the a_j, for the targets
    m = 14..17, whose inputs m' = m - 14 + j include the m' <= 3 where
    Banerjee-Smoot's pi^(1) are not of the general form (for b = 1, m = 0 two of
    them are one smaller: pi^(1)_10(0, 8) = pi^(1)_11(0, 6) = 5). For m >= 18 every
    input has the general form and test_step1_modular_equation_valuations
    suffices. Each side is floor-linear in r with slope 7/9 once r - l >= 12 and
    l <= 14, so the slack is periodic in r with period 9 there and r < 60 covers
    it. Also checks the lowest terms: the integer-only input enters only with
    j = 0, and a_0(0) = 0."""
    for alpha in (0, 1):
        for beta in (0, 1):
            for gamma in (0, 1):
                for m in range(14, 18):
                    for r in range(0, 60):
                        target = pi(alpha, beta, gamma, m, r)
                        for j, row in enumerate(A_COEFFICIENTS):
                            mi = m - 14 + j  # >= 0; b = 0, m' = 0 included
                            for t, c in enumerate(row):
                                ri = r - t
                                aux = (alpha, beta, mi, gamma, ri) == (1, 0, 0, 0, 0)
                                if c == 0 or ri < 0 or (ri < 1 - gamma and not aux):
                                    continue
                                if ri < 1 - gamma:  # the integer-only input, times a_0
                                    assert aux and j == 0 and t == r >= 1
                                bound = input_bound(alpha, beta, gamma, mi, ri)
                                assert v7(c) + bound >= target, (m, r, j, t)


def test_step1_pi_differences():
    """The induction on n needs pi(m, r) - pi(m, r - l) <= floor((7l + 17)/9) for
    l >= 1 and <= 0 for l = 0. For bounds max(0, floor((7r + M)/9)) this is the
    floor estimate; Banerjee-Smoot's exceptional m <= 3 are piecewise of that
    form with breakpoints below r = 12, so for r - l >= 12 the estimate applies
    and for r - l = s < 12 the difference minus the bound is periodic in l with
    period 9 once s + l >= 12; r < 60 covers all of this."""
    for alpha in (0, 1):
        for beta in (0, 1):
            for gamma in (0, 1):
                for m in range(1 - beta, 6):
                    for r in range(0, 60):
                        for t in range(0, r + 1):
                            diff = pi(alpha, beta, gamma, m, r) - pi(
                                alpha, beta, gamma, m, r - t
                            )
                            assert diff <= ((7 * t + 17) // 9 if t else 0)


# -- Step 2: the inequalities ---------------------------------------------------


def deficit(step, beta, gamma, m, r):
    """theta(m) + pi(m, r) - theta'(r) - gain, for the two steps."""
    if step == 1:  # U^(1): V^(1) -> 7 V^(0)
        return theta(1, beta, m) + pi(1, beta, gamma, m, r) - theta(0, gamma, r) - 1
    return theta(0, beta, m) + pi(0, beta, gamma, m, r) - theta(1, gamma, r)


def test_step2_inequalities():
    """For m >= 11, floor(a/9) + floor(b/9) - floor(d/9) >= floor((a + b - d - 16)/9)
    gives every deficit >= floor((6m - 54)/9) - 1 >= 0, since the constants c, eps
    are >= -18 and c' <= 2 (and theta(m) >= 1 covers a clamped theta'). For
    m < 30, the deficit is periodic in r with period 9 once r >= 12 (all clamps
    and Banerjee-Smoot's exceptions are inactive), so r < 45 suffices."""
    assert min(THETA_C.values()) >= -18 and max(THETA_C.values()) <= 2
    assert min(EPS0.values()) >= -18
    deviant = []
    for step in (1, 0):
        for beta in (0, 1):
            for gamma in (0, 1):
                for m in range(1 - beta, 30):
                    for r in range(1 - gamma, 45):
                        if deficit(step, beta, gamma, m, r) < 0:
                            deviant.append((step, beta, gamma, m, r))
    assert deviant == [
        (1, 0, 0, 1, 1),
        (1, 0, 0, 2, 1),
        (1, 0, 0, 3, 1),
        (1, 1, 0, 0, 1),
        (1, 1, 0, 1, 1),
    ]
    # the deviant terms are short by exactly one power of 7
    assert all(deficit(*d) == -1 for d in deviant)


# -- Step 3: periodicity in n ---------------------------------------------------


def coefficient_tables(G, alpha, sources, targets, nmax):
    """c(n) = coefficient of y^gamma x^r in U^(alpha)(y^beta x^m / z^n), n <= nmax."""
    out = {}
    for n in range(1, nmax + 1):
        for beta, m in sources:
            Q, _ = G.apply(
                alpha, monomial(beta, m), n, denominator=7 * n + KAPPA[alpha]
            )
            for gamma, r in targets:
                out[beta, m, gamma, r, n] = Q[gamma][r] if r < len(Q[gamma]) else 0
    return out


def extend(G, values, modulus, nmax):
    """Extend c(1..14) to c(1..nmax) modulo 49 or 7 by the scalar recurrence
    c(n) = sum_k w(k)_0 c(n - k), valid since every other coefficient of w(k) is
    divisible by 49."""
    w0 = [int(w(G, k)[0].p) for k in range(1, 15)]
    seq = [v % modulus for v in values]
    while len(seq) < nmax:
        n = len(seq)
        seq.append(sum(w0[k - 1] * seq[n - k] for k in range(1, 15)) % modulus)
    return seq


@pytest.mark.slow
def test_step3_scalar_recurrence(G):
    for k in range(1, 15):
        c = w(G, k).coeffs()
        assert all(v7(int(a.p)) >= 2 for a in c[1:])
    # the companion matrix mod 49 has order dividing 343
    w0 = [int(w(G, k)[0].p) % 49 for k in range(1, 15)]
    for i in range(14):
        seq = [int(j == i) for j in range(14)]
        while len(seq) < 343 + 14:
            n = len(seq)
            seq.append(sum(w0[k - 1] * seq[n - k] for k in range(1, 15)) % 49)
        assert seq[343 : 343 + 14] == seq[:14]


# -- Step 4: Omega and its stability ------------------------------------------

PERIOD = 343


@pytest.fixture(scope="module")
def data(G):
    targets1 = [(0, 1), (0, 2), (1, 0)]
    c1 = coefficient_tables(G, 1, SMALL, targets1, 14)
    c0 = coefficient_tables(G, 0, [(0, 1), (0, 2), (1, 0)], DEVIANT, 14)
    ext1 = {
        key: extend(G, [c1[key + (n,)] for n in range(1, 15)], 49, PERIOD + 1)
        for key in {k[:4] for k in c1}
    }
    ext0 = {
        key: extend(G, [c0[key + (n,)] for n in range(1, 15)], 7, 7 * PERIOD + 1)
        for key in {k[:4] for k in c0}
    }
    return ext1, ext0


@pytest.mark.slow
def test_step4_deviant_coefficients(data):
    ext1, _ = data
    # for n = 2 mod 7 the x^1 coefficients of the five deviant terms are Omega mod 7
    for n in range(2, PERIOD + 1, 7):
        values = [ext1[b, m, 0, 1][n - 1] % 7 for b, m in DEVIANT]
        assert values == [c % 7 for c in OMEGA]


@pytest.mark.slow
def test_step4_base_case(G):
    comps, k = G.apply(0, [[1], []], 0)
    N = G.over(comps, k, psi(1))
    assert N[0][0] == 0
    for b in (0, 1):
        for m, c in enumerate(N[b]):
            if m >= 1 - b:
                assert v7(c) >= theta(1, b, m)
    assert sum(o * N[b][m] for o, (b, m) in zip(OMEGA, DEVIANT, strict=True)) % 7 == 0


@pytest.mark.slow
def test_step4_kernel_is_stable(data):
    """For each n = 2 mod 7 in one period, Omega(f') mod 7 vanishes on the kernel
    of Omega, f' = U^(0)(U^(1)(f)) / 7. Only the coordinates SMALL of f, and
    t_0(1), t_0(2), t_1(0) of U^(1)(f) / 7, matter modulo 7."""
    ext1, ext0 = data
    params = ["u", (0, 2), (0, 3), (0, 4), (0, 5), (1, 0), (1, 1), (1, 2), (1, 3)]

    def coordinate(b, m):
        # s_0(1) = 7u + s_0(2) - s_0(3) - s_1(0) + s_1(1), the kernel of Omega
        if (b, m) == (0, 1):
            return {"u": 7, (0, 2): 1, (0, 3): -1, (1, 0): -1, (1, 1): 1}
        return {(b, m): 1}

    for n in range(2, PERIOD + 1, 7):
        t = {}
        for gamma, r in [(0, 1), (0, 2), (1, 0)]:
            form = {p: Fraction(0) for p in params}
            for b, m in SMALL:
                c = Fraction(ext1[b, m, gamma, r][n - 1] * 7 ** theta(1, b, m), 7)
                for p, a in coordinate(b, m).items():
                    form[p] += a * c
            assert all(v.denominator % 7 for v in form.values())  # t is integral
            t[gamma, r] = form
        omega = {p: Fraction(0) for p in params}
        for o, (d, wv) in zip(OMEGA, DEVIANT, strict=True):
            for gamma, r in t:
                c0 = ext0[gamma, r, d, wv][7 * n - 1]
                for p in params:
                    omega[p] += o * c0 * t[gamma, r][p]
        assert all(
            (v.numerator * pow(v.denominator, -1, 7)) % 7 == 0 for v in omega.values()
        )


@pytest.mark.slow
def test_conclusion_small_alpha(G):
    comps, k = [[1], []], 0
    for alpha in range(1, 4):
        comps, k = G.apply((alpha - 1) % 2, comps, k)
        N = G.over(comps, k, psi(alpha))
        beta = alpha // 2
        i = alpha % 2
        s = [[Fraction(c) / 7**beta for c in P] for P in N]
        assert all(c.denominator == 1 for P in s for c in P)
        for b in (0, 1):
            for m, c in enumerate(s[b]):
                if m >= 1 - b:
                    assert v7(c) >= theta(i, b, m)
        if i == 1:
            assert (
                sum(o * s[b][m] for o, (b, m) in zip(OMEGA, DEVIANT, strict=True)) % 7
                == 0
            )
        assert v7(math.gcd(*[int(c) for P in N for c in P])) == beta
