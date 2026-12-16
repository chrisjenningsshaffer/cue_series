"""Generalized eta quotients on Gamma_1(N)."""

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
    GeneralizedEtaQuotient,
    QSeries,
    eta_quotient,
    gamma1_cusp_map,
    gamma1_cusp_width,
    gamma1_cusps,
    gamma1_index,
    level_one_cusp_expansions,
    modular_polynomial,
    prove_gamma1_identity,
    qpochhammer_series,
)
from cue_series.gamma0 import _xgcd
from cue_series.generalized_eta import _p2
from cue_series.series import O, q

x, y = sympy.symbols("x y")

# The Ramanujan-Goellnitz-Gordon continued fraction R(q) and R(q^2).
R = GeneralizedEtaQuotient({(8, 1): 1, (8, 3): -1})
R2 = GeneralizedEtaQuotient({(16, 2): 1, (16, 6): -1})


def fr(t):
    t = Fraction(t)
    return mpmath.mpf(t.numerator) / t.denominator


def e(t):
    return mpmath.exp(2j * mpmath.pi * t)


def numeric(c):
    if isinstance(c, CyclotomicNumber):
        root = e(fr(Fraction(1, c.modulus)))
        return sum(numeric(a) * root**j for j, a in enumerate(c.coefficients))
    return fr(c)


def value(f, tau):
    """The quotient at a point, from its definition as a product."""
    nome = e(tau)
    out = mpmath.mpc(1)
    for (delta, g), r in f.exponents.items():
        if g == 0:
            v = e(tau * delta / 24) * mpmath.qp(nome**delta)
        else:
            power = fr(delta * _p2(Fraction(g, delta)) / 2)
            v = (
                e(tau * power)
                * mpmath.qp(nome**g, nome**delta)
                * mpmath.qp(nome ** (delta - g), nome**delta)
            )
        out *= v**r
    return out


def random_quotient(rng, level, size=4, ordinary=True):
    keys = [
        (d, g)
        for d in range(1, level + 1)
        if level % d == 0
        for g in range(0 if ordinary else 1, d // 2 + 1)
        if d > 1 or g == 0
    ]
    chosen = rng.sample(keys, min(size, len(keys)))
    return GeneralizedEtaQuotient({k: rng.randint(-4, 4) for k in chosen})


def robins(f, level):
    """Robins' sufficient conditions, with eta(d*tau) = eta_{d,0}^(1/2)."""
    first = second = Fraction(0)
    for (delta, g), r in f.exponents.items():
        r = Fraction(r, 2) if g == 0 else Fraction(r)
        first += delta * _p2(Fraction(g, delta)) * r
        second += Fraction(level, delta) * _p2(0) * r
    return first % 2 == 0 and second % 2 == 0


def poch(a, b, c=1, prec=200):
    """(c * q^a; q^b)_oo"""
    return qpochhammer_series(a, b, c=c, prec=prec)


def substitute(f, k, sign=1):
    """f(sign * q^k)."""
    terms = {n * k: (sign ** (n % 2)) * c for n, c in f.terms().items()}
    return QSeries.from_dict(terms, prec=f.prec * k)


def goellnitz_gordon(prec):
    G = 1 / (poch(1, 8, prec=prec) * poch(4, 8, prec=prec) * poch(7, 8, prec=prec))
    H = 1 / (poch(3, 8, prec=prec) * poch(4, 8, prec=prec) * poch(5, 8, prec=prec))
    return G, H


def j_series(prec):
    t = q**-1 * eta_quotient({1: 24, 2: -24}, prec=prec + 2)
    return ((t + 256) ** 3 / t**2).O(prec)


# -- construction ---------------------------------------------------------------


def test_keys_are_normalized():
    f = GeneralizedEtaQuotient({(8, 7): 1, 4: 2, (6, 6): -1, (6, 0): 1})
    assert f.exponents == {(4, 0): 2, (8, 1): 1}
    assert GeneralizedEtaQuotient(EtaQuotient({1: 2, 4: -1})).exponents == {
        (1, 0): 2,
        (4, 0): -1,
    }
    with pytest.raises(ValueError):
        GeneralizedEtaQuotient({(0, 1): 1})
    with pytest.raises(ValueError):
        GeneralizedEtaQuotient({(8, 1): Fraction(1, 2)})


def test_weight_and_algebra():
    f = GeneralizedEtaQuotient({(8, 1): 2, 4: 3})
    assert f.weight == Fraction(3, 2)
    assert (f * R).exponents == {(4, 0): 3, (8, 1): 3, (8, 3): -1}
    assert f / f == GeneralizedEtaQuotient()
    assert (R**3).exponents == {(8, 1): 3, (8, 3): -3}
    assert (R * EtaQuotient({1: 1})).weight == Fraction(1, 2)
    assert str(R) == "eta_{8,1}(tau) / eta_{8,3}(tau)"


def test_equality_of_functions():
    # prod over odd m of (1 - q^m)^2 = (q; q)^2 / (q^2; q^2)^2, with q^(-1/12).
    assert GeneralizedEtaQuotient({(2, 1): 1}) == GeneralizedEtaQuotient({1: 2, 2: -2})
    # eta_{4,1} * eta_{4,2} has all exponents of m prime to 2 and 2 mod 4 ...
    f = GeneralizedEtaQuotient({(4, 1): 1})
    g = GeneralizedEtaQuotient({(8, 1): 1, (8, 3): 1})
    assert f == g and hash(f) == hash(g)
    assert R != R2
    assert len({f, g, GeneralizedEtaQuotient({(2, 1): 1})}) == 2


@pytest.mark.parametrize("delta", [2, 3, 5, 8, 12])
def test_series_at_infinity(delta):
    r = 12 * delta  # makes the leading power of q an integer
    for g in range(1, delta // 2 + 1):
        f = GeneralizedEtaQuotient({(delta, g): r})
        product = poch(g, delta, prec=60) * poch(delta - g, delta, prec=60)
        leading = Fraction(r * delta, 2) * _p2(Fraction(g, delta))
        assert f.order_at_cusp(math.inf) == leading
        assert f.series(60) == (product**r * QSeries([1], int(leading))).O(60)
    with pytest.raises(ValueError, match="not an integer power"):
        R.series(5)


# -- the transformation formula -------------------------------------------------


def test_transformation_agrees_with_the_definition():
    """Evaluate both sides of the formula of _transform for random matrices."""
    rng = random.Random(1)
    checked = 0
    with mpmath.workdps(40):
        while checked < 120:
            a, c = rng.randint(-30, 30), rng.randint(0, 6)
            if math.gcd(a, c) != 1 or (c == 0 and a != 1):
                continue
            _, s, t = _xgcd(a, c)
            k = rng.randint(-3, 3)
            matrix = (a, -t + k * a, c, s + k * c)
            level = rng.choice([4, 5, 6, 8, 9, 12])
            f = random_quotient(rng, level, size=3)
            width = level * (c or 1)
            square, phase, order, factors = f._transform(matrix, width)
            tau = mpmath.mpc(0.13, mpmath.sqrt(width) / max(c, 1))
            right = mpmath.sqrt(fr(square)) * e(fr(phase)) * e(tau * fr(order) / width)
            for key, r in factors.items():
                u, beta = key[1], key[-1]
                nome = e(fr(beta)) * e(tau * u / width)
                if key[0] == "eta":
                    right *= mpmath.qp(nome) ** r
                else:
                    a1, a2 = key[2], key[3]
                    z = e(fr(a2)) * e(fr(beta * a1)) * e(tau * u * fr(a1) / width)
                    right *= (mpmath.qp(z, nome) * mpmath.qp(nome / z, nome)) ** r
            aa, bb, cc, dd = (mpmath.mpf(v) for v in matrix)
            right *= mpmath.sqrt(cc * tau + dd) ** int(2 * f.weight)
            left = value(f, (aa * tau + bb) / (cc * tau + dd))
            assert abs(left / right - 1) < 1e-30, (matrix, f)
            checked += 1


# -- modularity -----------------------------------------------------------------


@pytest.mark.parametrize("level", [5, 6, 7, 8, 9, 10, 12, 16])
def test_modularity_agrees_with_robins(level):
    rng = random.Random(level)
    for _ in range(150):
        f = random_quotient(rng, level, size=3, ordinary=False)
        assert f.is_modular(level) == robins(f, level), f
    # Quotients that Robins' conditions accept, ordinary factors included.
    accepted = 0
    while accepted < 20:
        f = random_quotient(rng, level, size=4)
        if f.weight == 0 and robins(f, level):
            assert f.is_modular(level), f
            accepted += 1


def test_modularity_examples():
    assert not R.is_modular(8)
    assert (R**2).is_modular(8) and (R**2).minimal_level() == 8
    assert R2.is_modular(16) and not R2.is_modular(8)
    assert EtaQuotient({1: 24, 2: -24}).is_modular(2)
    assert GeneralizedEtaQuotient({1: 24, 2: -24}).is_modular(2)
    assert not (R**2).is_modular(12)  # 12 is not a multiple of 8
    # Delta is a modular form of weight 12 on every Gamma_1(N).
    assert GeneralizedEtaQuotient({1: 24}).is_modular(1)


# -- orders and expansions ------------------------------------------------------


@pytest.mark.parametrize("level", [4, 5, 8, 9, 12, 16])
def test_orders_agree_with_the_expansions(level):
    rng = random.Random(10 + level)
    for _ in range(30):
        f = random_quotient(rng, level)
        for cusp in gamma1_cusps(level):
            c = 0 if cusp == math.inf else cusp.denominator
            regular = level // math.gcd(c, level)
            order = f._transform(gamma1_cusp_map(cusp, level), regular)[2]
            width = gamma1_cusp_width(cusp, level)
            assert order * width / regular == f.order_at_cusp(cusp, level)


@pytest.mark.parametrize("level", [4, 5, 8, 9, 12, 16, 32])
def test_expansions_agree_with_the_definition(level):
    rng = random.Random(7 * level)
    found = 0
    with mpmath.workdps(40):
        while found < 2:
            f = random_quotient(rng, level)
            if f.weight != 0 or not f.is_modular(level):
                continue
            found += 1
            for cusp in gamma1_cusps(level):
                a, b, c, d = (mpmath.mpf(v) for v in gamma1_cusp_map(cusp, level))
                if c > 6:
                    continue  # too slow to evaluate there to full precision
                width = gamma1_cusp_width(cusp, level)
                series = f.expansion_at_cusp(cusp, level, prec=20 + 8 * width)
                assert series.valuation >= f.order_at_cusp(cusp, level)
                # |exp(2*pi*i*tau/width)| at most about 0.35, so the terms decay.
                height = max(mpmath.sqrt(width) / max(int(c), 1) + 0.6, width / 6)
                tau = mpmath.mpc(0.13, height)
                left = value(f, (a * tau + b) / (c * tau + d))
                nome = e(tau / width)
                right = sum(numeric(v) * nome**n for n, v in series.terms().items())
                assert abs(left / right - 1) < 1e-15, (f, cusp)


def test_expansions_are_cyclotomic():
    expansions = (R**2).cusp_expansions(8, prec=5)
    moduli = [getattr(s, "modulus", 1) for s in expansions]
    assert moduli == [8, 4, 8, 1, 1, 1]
    assert isinstance(expansions[0], CyclotomicSeries)
    assert expansions[-1] == (R**2).series(5)
    assert [s.valuation for s in expansions] == [0, 0, 0, 0, -1, 1]


def test_level_one_cusp_expansions_on_gamma1():
    j = j_series(10)
    expansions = level_one_cusp_expansions(j, 8, group="Gamma1")
    widths = [gamma1_cusp_width(c, 8) for c in gamma1_cusps(8)]
    assert expansions == tuple(j.dilate(w) for w in widths)
    with pytest.raises(ValueError, match="group"):
        level_one_cusp_expansions(j, 8, group="Gamma2")


# -- from_series ----------------------------------------------------------------


def test_from_series():
    G, H = goellnitz_gordon(40)
    c, power, quotient = GeneralizedEtaQuotient.from_series(G, 8)
    assert c == 1 and power == Fraction(1, 16)
    assert quotient == GeneralizedEtaQuotient({(8, 1): -1, 4: -1, 8: 1})
    # f = c * q^power * quotient, where the q-power of quotient is -power.
    assert quotient.order_at_cusp(math.inf) == -power
    c, power, quotient = GeneralizedEtaQuotient.from_series(3 * q**2 * H, 8)
    assert c == 3 and quotient == GeneralizedEtaQuotient({(8, 3): -1, 4: -1, 8: 1})
    with pytest.raises(ValueError, match="differ|periodic"):
        GeneralizedEtaQuotient.from_series(1 / (1 - q - q**2 + O(q**40)), 8)
    with pytest.raises(ValueError, match="periodic"):
        GeneralizedEtaQuotient.from_series(poch(9, 9, prec=40), 8)  # (q^9; q^9)
    with pytest.raises(ValueError, match="terms are needed"):
        GeneralizedEtaQuotient.from_series(G.O(5), 8)


# -- identities -----------------------------------------------------------------


def quotients_over(level, series_list):
    """Each series as a generalized eta quotient; all must share one q-power."""
    out = []
    powers = set()
    for f in series_list:
        c, power, quotient = GeneralizedEtaQuotient.from_series(f, level)
        out.append((c, quotient))
        powers.add(power)
    assert len(powers) == 1
    return out


def test_alladi_identity():
    """(3) of Hemmecke, Paule and Radu: G(-q^2) - q H(-q^2) = (q; q^2) / (-q^2; q^2)."""
    G, H = goellnitz_gordon(200)
    G2, H2 = substitute(G, 2, -1).O(200), substitute(H, 2, -1).O(200)
    rhs = poch(1, 2) / poch(2, 2, c=-1)
    (cg, g), (ch, h), (cr, r) = quotients_over(32, [G2, q * H2, rhs])
    assert r == GeneralizedEtaQuotient({1: 1, 4: -1})  # (q; q)/(q^4; q^4)
    result = prove_gamma1_identity(
        [(cg, g / r), (-ch, h / r), (-cr, GeneralizedEtaQuotient())]
    )
    assert result.holds and result.level == 32
    assert result.bound == 8


def test_identities_4_and_6():
    G, H = goellnitz_gordon(200)
    G2, H2 = substitute(G, 2, -1).O(200), substitute(H, 2, -1).O(200)
    # (4): 1/H(-q^2) - q/G(-q^2) = (q;q)(q^4;q^4)(q^8;q^8) / ((q^2;q^2)(q^16;q^16)^2)
    rhs = EtaQuotient({1: 1, 4: 1, 8: 1, 2: -1, 16: -2})
    (ca, a), (cb, b) = quotients_over(32, [1 / H2, q / G2])
    assert prove_gamma1_identity(
        [(ca, a / rhs), (-cb, b / rhs), (-1, GeneralizedEtaQuotient())]
    ).holds
    # (6): G(-q^2) + q H(-q^2) = (q^2;q^2)^3 / ((q;q)(q^4;q^4)^2)
    rhs = EtaQuotient({2: 3, 1: -1, 4: -2})
    (ca, a), (cb, b) = quotients_over(32, [G2, q * H2])
    assert prove_gamma1_identity(
        [(ca, a / rhs), (cb, b / rhs), (-1, GeneralizedEtaQuotient())]
    ).holds


def test_chan_huang_identity():
    """(7): R(q)^2 (1 + R(q^2)) = R(q^2) (1 - R(q^2))."""
    result = prove_gamma1_identity([(1, R**2), (1, R**2 * R2), (-1, R2), (1, R2**2)])
    assert result.holds and result.level == 16
    wrong = prove_gamma1_identity([(1, R**2), (1, R**2 * R2), (-1, R2), (2, R2**2)])
    assert not wrong.holds and wrong.order is not None


def test_identity_needs_modular_functions():
    with pytest.raises(ValueError, match="weight"):
        prove_gamma1_identity([(1, GeneralizedEtaQuotient({1: 1}))])
    with pytest.raises(ValueError, match="not a modular function"):
        prove_gamma1_identity([(1, R)], level=8)
    with pytest.raises(ValueError, match="no terms"):
        prove_gamma1_identity([(0, R**2)])


# -- relations from the expansions ----------------------------------------------


def test_j_in_terms_of_the_hauptmodul_of_gamma1_8():
    """R^2 has one simple pole on Gamma_1(8), so j is a rational function of it."""
    T = R**2
    assert [T.order_at_cusp(c, 8) for c in gamma1_cusps(8)] == [0, 0, 0, 0, -1, 1]
    G = T.cusp_expansions(8, prec=40)
    F = level_one_cusp_expansions(j_series(40), 8, group="Gamma1")
    p = modular_polynomial(F, G)
    poly = sympy.Poly(p, x, y)
    assert all(c.is_Rational for c in poly.coeffs())
    assert poly.degree(y) == gamma1_index(8) and poly.degree(x) == 1
    total = QSeries()
    T_inf, j_inf = T.series(150), j_series(150)
    for (i, k), c in poly.terms():
        total = total + Fraction(int(c.p), int(c.q)) * j_inf**i * T_inf**k
    assert total.is_zero() and total.prec > 50


# -- a modular equation found by search -------------------------------------------


def dilate(f, k):
    """f(k*tau) as a generalized eta quotient."""
    return GeneralizedEtaQuotient(
        {(k * d, k * g): r for (d, g), r in f.exponents.items()}
    )


def test_degree_two_modular_equation_at_level_9():
    """A modular equation for the Hauptmodul t = eta_{9,4}^2/(eta_{9,1} eta_{9,2}).

    t = q^-1 (q^4, q^5; q^9)^2 / ((q, q^8; q^9)(q^2, q^7; q^9)) has one simple
    pole on Gamma_1(9). In the notation of Cooper, Ramanujan's Theta Functions,
    Chapter 9, Exercise 2, t = alpha * beta^2. The relation between t(tau) and
    t(2*tau) is not in that book.
    """
    from flint import fmpz_mat

    t = GeneralizedEtaQuotient({(9, 4): 2, (9, 1): -1, (9, 2): -1})
    assert [t.order_at_cusp(c, 9) for c in gamma1_cusps(9)].count(-1) == 1
    t2 = dilate(t, 2)
    assert t2.is_modular(18)

    # Discovery: the relations of bidegree at most (3, 3) between the q-expansions.
    prec = 200
    u, v = t.series(prec), t2.series(prec)
    monomials = [(i, j) for i in range(4) for j in range(4)]
    columns = [u**i * v**j for i, j in monomials]
    rows = range(-9, 150)
    matrix = fmpz_mat(
        len(rows), len(columns), [int(c[n]) for n in rows for c in columns]
    )
    kernel, nullity = matrix.nullspace()
    assert nullity == 1
    found = {m: int(kernel[k, 0]) for k, m in enumerate(monomials) if kernel[k, 0] != 0}
    unit = found[(3, 2)]
    found = {m: Fraction(c, unit) for m, c in found.items()}

    # u^3 v^2 - u^2 (v^2 + 4v + 1) - u v (v + 2)^2 - v (v + 1)^2 = 0
    P = (
        x**3 * y**2
        - x**2 * (y**2 + 4 * y + 1)
        - x * y * (y + 2) ** 2
        - y * (y + 1) ** 2
    )
    expected = {m: Fraction(int(c)) for m, c in sympy.Poly(P, x, y).terms()}
    assert found == expected

    # Proof: every monomial is a modular function on Gamma_1(18).
    terms = [(c, t**i * t2**j) for (i, j), c in expected.items()]
    result = prove_gamma1_identity(terms)
    assert result.holds and result.level == 18 and result.bound == 5


# Hauptmoduln of Gamma_1(7) and Gamma_1(9) with their pole at infinity.
T7 = GeneralizedEtaQuotient({(7, 2): 2, (7, 3): 1, (7, 1): -3})
T9 = GeneralizedEtaQuotient({(9, 2): 1, (9, 4): 1, (9, 1): -2})
# A Hauptmodul of Gamma_H(13), H = {+-1, +-5}, which has index 3 in Gamma_0(13).
T13 = GeneralizedEtaQuotient({(13, 4): 1, (13, 6): 1, (13, 1): -1, (13, 5): -1})
# A function of degree 2 on Gamma_1(11), which has genus 1.
F11 = GeneralizedEtaQuotient({(11, 2): 1, (11, 3): 1, (11, 1): -2})

# For each level: the function t, its degree on Gamma_1(N), and its degree on
# the largest group it belongs to, which sets the bidegree of the equations.
FUNCTIONS = {7: (T7, 1, 1), 9: (T9, 1, 1), 11: (F11, 2, 2), 13: (T13, 2, 1)}

# Modular equations P(t(tau), t(p*tau)) = 0, in u = t(tau) and v = t(p*tau).
MODULAR_EQUATIONS = {
    (7, 2): "u**3*(v - 1)**2 - u**2*(6*v**2 - 6*v + 1) - u*v*(v**2 - 6*v + 3) - v",
    (7, 3): "u**4*v**3 + u**3*(-10*v**3 + 6*v + 1) + 3*u**2*v**2*(8*v - 7)"
    " - u*v*(v**3 + 12*v**2 - 18*v + 6) + v*(v - 1)**3",
    (
        7,
        5,
    ): "u**6*(v - 1)**5 + u**5*(-15*v**5 + 110*v**4 - 185*v**3 + 115*v**2 - 25*v + 1)"
    " + 5*u**4*v*(14*v**4 - 132*v**3 + 201*v**2 - 83*v - 1)"
    " - 5*u**3*v*(21*v**4 - 187*v**3 + 269*v**2 - 96*v - 9)"
    " + 5*u**2*v*(7*v**4 - 62*v**3 + 82*v**2 - 27*v - 2)"
    " - u*v*(v**5 - 15*v**4 + 70*v**3 - 105*v**2 + 35*v + 9) - v",
    (9, 2): "u**3*(v - 1)**2 - u**2*(2*v - 1)**2 - u*v*(v**2 - 4*v + 1) - v",
    (9, 3): "(u**3 - v)*(v**2 - v + 1) - 3*u*v*(u - 1)*(2*v - 1)",
    (9, 5): "u**6*v**5 + u**5*(-11*v**5 + 10*v**4 - 10*v**3 + 5*v + 1)"
    " + 5*u**4*v*(8*v**4 - 15*v**3 + 16*v**2 - 5*v - 2)"
    " - 10*u**3*v*(6*v**4 - 12*v**3 + 11*v**2 - 3*v - 1)"
    " + 5*u**2*v**2*(9*v**3 - 17*v**2 + 14*v - 5)"
    " - u*v*(v**5 + 10*v**4 - 20*v**3 + 20*v**2 - 15*v + 5) + v*(v - 1)**5",
    (11, 2): "u**6*v**2 - u**5*(v + 1)*(v**3 - v**2 + 3*v - 1)"
    " + u**4*(4*v**4 + 2*v**3 - 5*v**2 + 6*v - 1) + 2*u**3*v*(v**3 - 6*v**2 + 5*v - 2)"
    " + u**2*v**2*(v - 2)*(4*v**2 - 7*v + 2) + u*v**2*(v - 1)*(v**3 - 5*v**2 + 5*v + 1)"
    " + v**2*(v - 1)**2",
    (13, 2): "u**3*(v - 1)**2 - u**2*(2*v**2 - 2*v + 1) - u*v*(v**2 - 2*v - 1) - v",
}


def integer_relations(X, Y, dx, dy, extra=60):
    """The integer relations sum c_ij X^i Y^j = 0 between q-expansions."""
    from flint import fmpz_mat

    monomials = [(i, j) for i in range(dx + 1) for j in range(dy + 1)]
    lowest = int(X.order_at_cusp(math.inf)) * dx + int(Y.order_at_cusp(math.inf)) * dy
    prec = len(monomials) + extra - lowest
    sx, sy = X.series(prec), Y.series(prec)
    columns = [sx**i * sy**j for i, j in monomials]
    rows = range(lowest, min(c.prec for c in columns if c.prec is not None))
    matrix = fmpz_mat(
        len(rows), len(columns), [int(c[n]) for n in rows for c in columns]
    )
    kernel, nullity = matrix.nullspace()
    return [
        {m: int(kernel[i, k]) for i, m in enumerate(monomials) if kernel[i, k] != 0}
        for k in range(nullity)
    ]


@pytest.mark.parametrize("level, degree", sorted(MODULAR_EQUATIONS))
def test_modular_equations(level, degree):
    """Found by linear algebra on q-expansions and proved on Gamma_1(N*p).

    The equations at levels 7 and 9 are not in Cooper, Ramanujan's Theta
    Functions, Berndt, Ramanujan's Notebooks III, Evans (JMAA 1990), Duke
    (BAMS 2005) or Liu (JNT 2000), which have these functions only at one
    argument. The literature for levels 11 and 13 has not been checked.
    """
    t, gamma1_degree, own_degree = FUNCTIONS[level]
    orders = [t.order_at_cusp(c, level) for c in gamma1_cusps(level)]
    assert -sum(o for o in orders if o < 0) == gamma1_degree
    T = dilate(t, degree)
    d = own_degree * (degree if level % degree == 0 else degree + 1)
    (found,) = integer_relations(t, T, d, d)
    u, v = sympy.symbols("u v")
    poly = sympy.Poly(sympy.sympify(MODULAR_EQUATIONS[level, degree]), u, v)
    expected = {m: int(c) for m, c in poly.terms()}
    scale = Fraction(expected[max(expected)], found[max(expected)])
    assert {m: c * scale for m, c in found.items()} == expected
    terms = [(c, t**i * T**j) for (i, j), c in expected.items()]
    result = prove_gamma1_identity(terms, level=level * degree)
    assert result.holds


# The cyclic triple covers of X_0(N) of genus 0, for N = 7, 9, 13: the
# Hauptmodul t, and r with x_N = (eta(N tau) / eta(tau))^r a Hauptmodul of
# Gamma_0(N). Set a = 2r - 2.
TRIPLE_COVERS = {7: (T7, 4), 9: (T9, 3), 13: (T13, 2)}


@pytest.mark.parametrize("level", sorted(TRIPLE_COVERS))
def test_triple_covers_of_x0(level):
    """x_N = t (t - 1) / (t^3 - (a + 2) t^2 + (a - 1) t + 1) at N = 7, 9, 13.

    The denominator is Shanks' simplest cubic (with t replaced by -t), and
    the cover is cyclic: t -> 1/(1 - t) fixes x_N. The degree 2 modular
    equations of the three Hauptmoduln are one family in a:
    u^3 (v-1)^2 - u^2 (a v^2 - a v + 1) - u v (v^2 - a v + a - 3) - v = 0.
    """
    t, r = TRIPLE_COVERS[level]
    a = 2 * r - 2
    assert t.series(1)[0] == a // 2
    x = GeneralizedEtaQuotient({level: r, 1: -r})
    terms = [(1, t**3 * x), (-(a + 2), t**2 * x), (a - 1, t * x), (1, x)]
    terms += [(-1, t**2), (1, t)]
    assert prove_gamma1_identity(terms, level=level).holds

    u, v, s = sympy.symbols("u v s")
    family = (
        u**3 * (v - 1) ** 2
        - u**2 * (a * v**2 - a * v + 1)
        - u * v * (v**2 - a * v + a - 3)
        - v
    )
    assert sympy.expand(family - sympy.sympify(MODULAR_EQUATIONS[level, 2])) == 0
    X = s * (s - 1) / (s**3 - (a + 2) * s**2 + (a - 1) * s + 1)
    assert sympy.simplify(X.subs(s, 1 / (1 - s)) - X) == 0
