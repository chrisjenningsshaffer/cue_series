"""Expansions of eta quotients at the cusps of Gamma_0(N)."""

import math
import random
from fractions import Fraction

import mpmath
import pytest
import sympy

from cue_series import (
    CyclotomicNumber,
    CyclotomicSeries,
    EtaQuotient,
    QSeries,
    eta_quotient,
    gamma0_cusp_map,
    gamma0_cusp_width,
    gamma0_cusps,
    gamma0_index,
    level_one_cusp_expansions,
    modular_polynomial,
    samba,
    zeta,
)
from cue_series.eta import _eta_multiplier, _jacobi
from cue_series.series import O, q

x, y = sympy.symbols("x y")

# Eta quotients with a simple pole at infinity and no other pole (Hauptmoduln),
# with their values at the other cusps in the order of gamma0_cusps.
HAUPTMODULN = {
    2: ({1: 24, 2: -24}, [0]),
    3: ({1: 12, 3: -12}, [0]),
    4: ({1: 8, 4: -8}, [0, -16]),
    5: ({1: 6, 5: -6}, [0]),
    6: ({1: 5, 2: -1, 3: 1, 6: -5}, [0, -9, -8]),
    7: ({1: 4, 7: -4}, [0]),
    8: ({1: 4, 2: -2, 4: 2, 8: -4}, [0, -8, -4]),
    10: ({1: -1, 2: 1, 5: 5, 10: -5}, [4, -1, 0]),
    12: ({2: -2, 4: 4, 6: 2, 12: -4}, [3, -3, -1, 0, 1]),
    13: ({1: 2, 13: -2}, [0]),
}


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def has_rational_expansions(cusp, level):
    c = math.gcd(cusp.denominator, level) if cusp != math.inf else level
    return math.gcd(c, level // c) <= 2


def eta_value(tau):
    nome = mpmath.exp(2j * mpmath.pi * tau)
    return mpmath.exp(mpmath.pi * 1j * tau / 12) * mpmath.qp(nome)


def numeric(c):
    """A rational or cyclotomic number as an mpmath number."""
    if isinstance(c, CyclotomicNumber):
        root = mpmath.exp(2j * mpmath.pi / c.modulus)
        return sum(numeric(a) * root**j for j, a in enumerate(c.coefficients))
    c = Fraction(c)
    return mpmath.mpf(c.numerator) / c.denominator


def j_series(prec):
    """The Klein invariant j, up to O(q^prec)."""
    t = q**-1 * eta_quotient({1: 24, 2: -24}, prec=prec + 2)
    return ((t + 256) ** 3 / t**2).O(prec)


def evaluate_at_infinity(p, F, G):
    """``p(F, G)`` for a polynomial with rational coefficients and two series."""
    total = QSeries()
    for (i, k), c in sympy.Poly(p, x, y).terms():
        total = total + Fraction(int(c.p), int(c.q)) * F**i * G**k
    return total


# -- the eta multiplier -------------------------------------------------------


def test_jacobi_symbol():
    assert [_jacobi(a, 7) for a in range(7)] == [0, 1, 1, -1, 1, -1, -1]
    assert _jacobi(2, 15) == 1
    assert _jacobi(-1, 3) == -1
    assert _jacobi(0, 1) == 1
    for a in range(-20, 20):
        for n in (1, 3, 5, 9, 15, 21, 35):
            assert _jacobi(a, n) == sympy.jacobi_symbol(a % n, n)


@pytest.mark.parametrize(
    "matrix",
    [
        (0, -1, 1, 0),
        (1, 0, 1, 1),
        (1, 3, 0, 1),
        (2, 1, 3, 2),
        (5, 2, 12, 5),
        (3, -1, 4, -1),
        (-7, -3, 12, 5),
        (7, -3, 12, -5),
        (2, -1, 3, -1),
        (4, 9, 7, 16),
    ],
)
def test_eta_multiplier(matrix):
    a, b, c, d = matrix
    assert a * d - b * c == 1
    with mpmath.workdps(30):
        tau = mpmath.mpc(0.21, 0.83)
        image = (a * tau + b) / (c * tau + d)
        phase = _eta_multiplier(matrix)
        expected = (
            mpmath.exp(2j * mpmath.pi * mpmath.mpf(phase.numerator) / phase.denominator)
            * mpmath.sqrt(c * tau + d)
            * eta_value(tau)
        )
        assert abs(eta_value(image) / expected - 1) < 1e-25


# -- the map used at a cusp ---------------------------------------------------


@pytest.mark.parametrize("level", [1, 2, 4, 6, 8, 9, 12, 16, 18, 30, 36, 72])
def test_cusp_map(level):
    for cusp in gamma0_cusps(level):
        a, b, c, d = gamma0_cusp_map(cusp, level)
        assert a * d - b * c == 1
        assert c >= 0
        if cusp == math.inf:
            assert (a, b, c, d) == (1, 0, 0, 1)
        else:
            assert a / c == cusp
        # A matrix of SL_2(Z), then a shift of tau by a half integer.
        assert a.denominator == 1 and c.denominator == 1
        assert (2 * b).denominator == 1 and (2 * d).denominator == 1


def test_cusp_map_of_any_cusp():
    assert gamma0_cusp_map((3, 7), 6)[::2] == (3, 7)
    assert gamma0_cusp_map(5, 6)[::2] == (5, 1)
    assert gamma0_cusp_map(sympy.oo, 6) == (1, 0, 0, 1)


# -- at_cusp ------------------------------------------------------------------


def test_at_infinity_nothing_changes():
    f = EtaQuotient({1: 3, 2: -5, 6: 1})
    assert f.at_cusp(math.inf, 6) == (1, f)
    assert f.at_cusp(math.inf, 12) == (1, f)


@pytest.mark.parametrize("level", [1, 2, 6, 8, 9, 12, 36])
def test_at_zero_is_the_fricke_involution(level):
    # eta(-1/z) = (-i z)^(1/2) eta(z), as in Lemke Oliver (2.1).
    rng = random.Random(level)
    for _ in range(10):
        exponents = {d: rng.randint(-5, 5) for d in divisors(level)}
        f = EtaQuotient(exponents)
        constant, g = f.at_cusp(0, level)
        assert g == EtaQuotient({level // d: r for d, r in exponents.items()})
        expected = sympy.exp(-sympy.I * sympy.pi * f.weight.numerator / 4) ** (
            2 // f.weight.denominator
        )
        for d, r in exponents.items():
            expected *= sympy.Integer(d) ** sympy.Rational(-r, 2)
        assert sympy.simplify(constant / expected) == 1


@pytest.mark.parametrize("level", [1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 20, 24, 30, 56])
def test_at_cusp_agrees_with_the_eta_function(level):
    """Evaluate both sides of the equation in the docstring of at_cusp."""
    rng = random.Random(level)
    with mpmath.workdps(30):
        for _ in range(4):
            f = EtaQuotient({d: rng.randint(-4, 4) for d in divisors(level)})
            for cusp in gamma0_cusps(level):
                width = gamma0_cusp_width(cusp, level)
                constant, g = f.at_cusp(cusp, level)
                a, b, c, d = (
                    mpmath.mpf(v.numerator) / v.denominator
                    for v in (gamma0_cusp_map(cusp, level))
                )
                tau = mpmath.mpc(0.13, 1.1) * width
                image = (a * tau + b) / (c * tau + d)
                left = mpmath.mpf(1)
                for k, r in f.exponents.items():
                    left *= eta_value(k * image) ** r
                right = mpmath.mpmathify(sympy.N(constant, 30))
                right *= mpmath.sqrt(c * tau + d) ** int(2 * f.weight)
                for k, r in g.exponents.items():
                    right *= eta_value(k * tau / width) ** r
                assert abs(left / right - 1) < 1e-20, (f, cusp)


@pytest.mark.parametrize("level", range(1, 73))
def test_which_cusps_have_rational_expansions(level):
    f = EtaQuotient({level: 1})
    for cusp in gamma0_cusps(level):
        if has_rational_expansions(cusp, level):
            f.at_cusp(cusp, level)
        else:
            with pytest.raises(ValueError, match="not an eta quotient"):
                f.at_cusp(cusp, level)


def test_at_cusp_needs_a_level_for_every_factor():
    with pytest.raises(ValueError, match="not a multiple of every d"):
        EtaQuotient({1: 1, 4: -1}).at_cusp(0, 6)
    with pytest.raises(ValueError, match="positive integer"):
        EtaQuotient({1: 1}).at_cusp(0, 0)


# -- expansion_at_cusp --------------------------------------------------------


def test_expansion_at_infinity():
    f = EtaQuotient({1: 24, 2: -24})
    expected = q**-1 * eta_quotient({1: 24, 2: -24}, prec=11)
    assert f.expansion_at_cusp(math.inf, 2, prec=10) == expected
    assert f.expansion_at_cusp(math.inf, 2, prec=10).prec == 10
    delta = EtaQuotient({1: 24})
    assert delta.expansion_at_cusp(math.inf, 1, prec=4) == (
        q - 24 * q**2 + 252 * q**3 + O(q**4)
    )


def test_expansion_at_zero():
    f = EtaQuotient({1: 24, 2: -24})
    expected = 4096 * q * eta_quotient({1: -24, 2: 24}, prec=9)
    assert f.expansion_at_cusp(0, 2, prec=10) == expected
    # Delta has weight 12, and Delta(-1/tau) = tau^12 * Delta(tau).
    delta = EtaQuotient({1: 24})
    assert delta.expansion_at_cusp(0, 1, prec=4) == q - 24 * q**2 + 252 * q**3 + O(q**4)


def test_expansion_precision():
    f = EtaQuotient({1: 24, 2: -24})
    for prec in (-3, -1, 0, 1, 5):
        series = f.expansion_at_cusp(math.inf, 2, prec=prec)
        assert series.prec == prec
        assert series.is_zero() == (prec <= -1)
    assert f.expansion_at_cusp(0, 2, prec=1).is_zero()
    assert f.expansion_at_cusp(0, 2, prec=2) == 4096 * q + O(q**2)


@pytest.mark.parametrize("level", [1, 2, 3, 6, 8, 10, 12, 24, 30, 56])
def test_order_at_a_cusp(level):
    rng = random.Random(level)
    for _ in range(20):
        f = EtaQuotient({d: rng.randint(-6, 6) for d in divisors(level)})
        for cusp in gamma0_cusps(level):
            _, g = f.at_cusp(cusp, level)
            assert g.order_at_cusp(math.inf) == f.order_at_cusp(cusp, level=level)
            assert g.weight == f.weight


@pytest.mark.parametrize("level", sorted(HAUPTMODULN))
def test_order_of_the_expansion(level):
    t = EtaQuotient(HAUPTMODULN[level][0])
    cusps = gamma0_cusps(level)
    for power in (-3, -1, 2):
        f = t**power
        for cusp, series in zip(cusps, f.cusp_expansions(level, prec=9), strict=True):
            assert series.valuation == f.order_at_cusp(cusp, level=level)
            assert series.prec == 9


@pytest.mark.parametrize("level", sorted(HAUPTMODULN))
def test_hauptmodul_values_at_the_cusps(level):
    exponents, values = HAUPTMODULN[level]
    t = EtaQuotient(exponents)
    expansions = t.cusp_expansions(level, prec=5)
    assert expansions[-1].valuation == -1
    assert [series[0] for series in expansions[:-1]] == values
    assert all(series.valuation >= 0 for series in expansions[:-1])


def test_expansion_that_is_not_rational():
    # A nontrivial character gives a square root in the constant.
    f = EtaQuotient({1: 2, 2: -3, 4: -5, 8: 6})
    assert f.is_modular(8) and f.character() == 2
    assert f.at_cusp(0, 8)[0] == sympy.sqrt(2) / 8
    series = f.expansion_at_cusp(0, 8, prec=5)
    assert isinstance(series, CyclotomicSeries)
    lead = series[series.valuation]
    assert lead**2 == Fraction(1, 32)
    assert abs(complex(lead) - 2**0.5 / 8) < 1e-15
    # The rest is the rational expansion of the eta quotient of at_cusp.
    _, g = f.at_cusp(0, 8)
    rest = (series / lead).to_qseries()
    assert rest == eta_quotient(g.exponents, prec=5) * QSeries([1], series.valuation)
    with pytest.raises(ValueError, match="not an integer"):
        EtaQuotient({1: 1, 2: 1}).expansion_at_cusp(0, 2, prec=5)


def test_expansion_with_fractional_powers():
    f = EtaQuotient({1: 2, 2: -2})
    assert f.at_cusp(0, 2) == (2, EtaQuotient({1: -2, 2: 2}))
    with pytest.raises(ValueError, match="not an integer"):
        f.expansion_at_cusp(0, 2, prec=5)


def test_expansion_at_a_cyclotomic_cusp():
    h = EtaQuotient({1: 3, 9: -3})
    with pytest.raises(ValueError, match="not an eta quotient"):
        h.at_cusp(Fraction(1, 3), 9)
    expansions = h.cusp_expansions(9, prec=6)
    assert [type(s) for s in expansions] == [
        QSeries,
        CyclotomicSeries,
        CyclotomicSeries,
        QSeries,
    ]
    w = zeta(3)
    assert expansions[1] == -6 - 3 * w + 27 * q + 81 * w * q**2 + O(q**3)
    assert all(s.modulus == 3 for s in expansions[1:3])
    # The cusps 1/3 and 2/3 are conjugate, and so are the expansions.
    assert expansions[2] == expansions[1].conjugate(2)


@pytest.mark.parametrize(
    "level, field",
    [(9, 3), (16, 4), (18, 3), (25, 5), (27, 9), (32, 8), (36, 3), (49, 7)],
)
def test_field_of_the_roots_of_unity(level, field):
    """The largest field the chart needs, over all cusps of the level."""
    from cue_series.gamma0 import _cusp_chart

    moduli = [_cusp_chart(cusp, level)[2] for cusp in gamma0_cusps(level)]
    assert max(moduli) == field
    for cusp, modulus in zip(gamma0_cusps(level), moduli, strict=True):
        assert (modulus == 1) == has_rational_expansions(cusp, level)


@pytest.mark.parametrize("level", [9, 16, 18, 25, 27, 32, 36, 49, 50, 64])
def test_cyclotomic_expansions_agree_with_the_eta_function(level):
    """Evaluate the expansion and the eta quotient at a point, at every cusp."""
    rng = random.Random(level)
    cusps = gamma0_cusps(level)
    found = 0
    with mpmath.workdps(40):
        while found < 3:
            support = rng.sample(divisors(level), 3)
            f = EtaQuotient({d: rng.randint(-4, 4) for d in support})
            if any(f.order_at_cusp(c, level).denominator != 1 for c in cusps):
                continue
            found += 1
            for cusp in cusps:
                series = f.expansion_at_cusp(cusp, level, prec=30)
                width = gamma0_cusp_width(cusp, level)
                a, b, c, d = (
                    mpmath.mpf(v.numerator) / v.denominator
                    for v in gamma0_cusp_map(cusp, level)
                )
                tau = mpmath.mpc(0.13, 1.1) * width
                image = (a * tau + b) / (c * tau + d)
                left = mpmath.mpf(1)
                for k, r in f.exponents.items():
                    left *= eta_value(k * image) ** r
                nome = mpmath.exp(2j * mpmath.pi * tau / width)
                right = sum(numeric(v) * nome**n for n, v in series.terms().items())
                right *= mpmath.sqrt(c * tau + d) ** int(2 * f.weight)
                assert abs(left / right - 1) < 1e-30, (f, cusp)


def test_hauptmodul_values_at_cyclotomic_cusps():
    """On Gamma_0(9), the values of h at 1/3 and 2/3 are the roots of y^2 + 9y + 27."""
    h = EtaQuotient({1: 3, 9: -3}).cusp_expansions(9, prec=5)
    v1, v2 = h[1][0], h[2][0]
    assert v1 + v2 == -9 and v1 * v2 == 27
    assert v1**2 + 9 * v1 + 27 == 0


def test_level_one_cusp_expansions():
    j = j_series(10)
    expansions = level_one_cusp_expansions(j, 8)
    assert expansions[0] == j.dilate(8)
    # The map at 1/2 shifts tau by 1/2, which turns q into -q.
    assert expansions[1] == -(q**-2) + 744 - 196884 * q**2 + O(q**4)
    assert expansions[-1] == j
    with pytest.raises(TypeError):
        level_one_cusp_expansions(1, 8)


# -- relations from the expansions --------------------------------------------


@pytest.mark.parametrize("level", sorted(HAUPTMODULN))
def test_relation_with_a_pole_at_every_cusp(level):
    """F = t + sum of 1/(t - t(cusp)) has a simple pole at every cusp."""
    exponents, values = HAUPTMODULN[level]
    t = EtaQuotient(exponents).cusp_expansions(level, prec=30)
    F = t
    for value in values:
        F = tuple(f + 1 / (s - value) for f, s in zip(F, t, strict=True))
    assert [f.valuation for f in F] == [-1] * len(t)

    product = sympy.Integer(1)
    for value in values:
        product *= y - value
    expected = (y - x) * product + sum(
        sympy.cancel(product / (y - value)) for value in values
    )
    assert sympy.expand(modular_polynomial(F, t) - expected) == 0
    assert len(samba(F, t)) == len(t)


def test_paper_example_on_gamma0_4():
    """Section 5.1 of Hemmecke, Paule and Radu, with tau replaced by 2*tau."""
    lam = EtaQuotient({1: 8, 2: -24, 4: 16}).cusp_expansions(4, prec=40)
    lam = tuple(16 * s for s in lam)
    t = EtaQuotient({2: 24, 4: -24}).cusp_expansions(4, prec=40)
    j = tuple((s + 256) ** 3 / s**2 for s in t)
    assert [s.valuation for s in j] == [-2, -2, -2]
    assert lam[0] == 1 - 16 * q + 128 * q**2 - 704 * q**3 + O(q**4)
    assert lam[2] == 16 * q - 128 * q**2 + 704 * q**3 + O(q**4)
    expected = (
        y**6
        - 3 * y**5
        + (6 - x / 256) * y**4
        + (x / 128 - 7) * y**3
        + (6 - x / 256) * y**2
        - 3 * y
        + 1
    )
    assert sympy.expand(modular_polynomial(j, lam) - expected) == 0


@pytest.mark.parametrize(
    "level, exponents",
    [
        (9, {1: 3, 9: -3}),
        (16, {1: 2, 2: -1, 8: 1, 16: -2}),
        (25, {1: 1, 25: -1}),
    ],
)
def test_j_in_terms_of_a_hauptmodul_with_cyclotomic_cusps(level, exponents):
    """The relation between j and a Hauptmodul, from all cusps of Gamma_0(N)."""
    h = EtaQuotient(exponents)
    assert any(
        isinstance(s, CyclotomicSeries) for s in h.cusp_expansions(level, prec=3)
    )
    G = h.cusp_expansions(level, prec=80)
    F = level_one_cusp_expansions(j_series(80), level)
    p = modular_polynomial(F, G)
    poly = sympy.Poly(p, x, y)
    assert all(c.is_Rational for c in poly.coeffs())
    # j is a rational function of degree [SL_2(Z) : Gamma_0(N)] in h.
    assert poly.degree(y) == gamma0_index(level)
    assert poly.degree(x) == 1
    # Check at infinity with series made without cusp expansions.
    order = int(h.order_at_cusp(math.inf))
    h_inf = q**order * eta_quotient(exponents, prec=200)
    total = evaluate_at_infinity(p, j_series(200), h_inf)
    assert total.is_zero() and total.prec > 50


def test_relation_with_irrational_coefficients():
    """A function with irrational coefficients gives an irrational relation."""
    h = EtaQuotient({1: 3, 9: -3}).cusp_expansions(9, prec=40)
    v1, v2 = h[1][0], h[2][0]
    F = tuple(s + 1 / s + 1 / (s - v1) + 2 / (s - v2) for s in h)
    assert [f.valuation for f in F] == [-1] * 4
    p = modular_polynomial(F, h)
    V1, V2 = v1.to_sympy(), v2.to_sympy()
    product = y * (y - V1) * (y - V2)
    expected = (y - x) * product + sympy.cancel(
        product / y + product / (y - V1) + 2 * product / (y - V2)
    )
    difference = sympy.expand(p - expected)
    for point in [(1.3, 0.7), (-2, 3.1), (0.5, -1.25)]:
        value = sympy.N(difference.subs(dict(zip((x, y), point, strict=True))), 30)
        assert abs(complex(value)) < 1e-20
    assert not all(c.is_Rational for c in sympy.Poly(p, x, y).coeffs())


def test_samba_at_cyclotomic_cusps():
    h = EtaQuotient({1: 3, 9: -3}).cusp_expansions(9, prec=40)
    v1, v2 = h[1][0], h[2][0]
    F = tuple(s + 1 / s + 1 / (s - v1) + 1 / (s - v2) for s in h)
    basis = samba(F, h)
    assert len(basis) == 4
    assert basis.express(tuple(s**3 for s in h)) == y**3
    # As in test_relation_with_a_pole_at_every_cusp, with the values 0, v1, v2.
    product = y * (y**2 + 9 * y + 27)
    expected = (y - x) * product + 3 * y**2 + 18 * y + 27
    assert sympy.expand(modular_polynomial(F, h) - expected) == 0


def test_relation_between_hauptmoduln_of_different_levels():
    """t_2 = (eta(tau)/eta(2*tau))^24 in terms of the Hauptmodul of level 6."""
    t2 = EtaQuotient({1: 24, 2: -24}).cusp_expansions(6, prec=60)
    t6 = EtaQuotient(HAUPTMODULN[6][0]).cusp_expansions(6, prec=60)
    # t_2 has poles at the cusps 1/3 and infinity only, so add 1/t_2.
    F = tuple(s + 4096 / s for s in t2)
    assert all(s.valuation < 0 for s in F)
    p = modular_polynomial(F, t6)
    # Check the relation at infinity with series made without cusp expansions.
    t2_inf = q**-1 * eta_quotient({1: 24, 2: -24}, prec=80)
    t6_inf = q**-1 * eta_quotient(HAUPTMODULN[6][0], prec=80)
    total = QSeries()
    for (i, k), c in sympy.Poly(p, x, y).terms():
        coefficient = Fraction(int(c.p), int(c.q))
        total = total + coefficient * (t2_inf + 4096 / t2_inf) ** i * t6_inf**k
    assert total.is_zero() and total.prec > 20
