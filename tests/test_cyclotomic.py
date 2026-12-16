"""Numbers and series over cyclotomic fields."""

import cmath
import math
import random
from fractions import Fraction

import pytest

from cue_series import (
    CyclotomicNumber,
    CyclotomicSeries,
    QSeries,
    sqrt_rational,
    twist,
    zeta,
)
from cue_series.series import O, q

MODULI = [1, 3, 4, 5, 7, 8, 9, 12, 15, 20]


def random_number(rng, m, size=3):
    degree = len(zeta(m).coefficients) if m > 1 else 1
    return CyclotomicNumber(
        [Fraction(rng.randint(-size, size), rng.randint(1, 3)) for _ in range(degree)],
        m,
    )


def random_series(rng, m, val, prec):
    """A series over Q(zeta_m) with terms q^val, ..., up to O(q^prec)."""
    total = CyclotomicSeries((), m) + O(q**prec)
    for n in range(val, prec):
        total = total + random_number(rng, m) * QSeries([1], n)
    return total


def close(a, b, tol=1e-12):
    return abs(complex(a) - complex(b)) < tol


# -- numbers ------------------------------------------------------------------


def test_modulus_is_normalized():
    assert zeta(6) == 1 + zeta(3)
    assert zeta(6).modulus == 3
    assert CyclotomicNumber([0, 1], 10).modulus == 5
    assert zeta(2) == -1 and zeta(2).modulus == 1
    assert zeta(4).modulus == 4


@pytest.mark.parametrize("m", MODULI)
def test_field_arithmetic(m):
    rng = random.Random(m)
    for _ in range(10):
        a, b = random_number(rng, m), random_number(rng, m)
        assert close(a + b, complex(a) + complex(b))
        assert close(a - b, complex(a) - complex(b))
        assert close(a * b, complex(a) * complex(b))
        if b:
            assert close(a / b, complex(a) / complex(b), 1e-9)
            assert (a * b) / b == a
            assert b * b.inverse() == 1
        assert a**3 == a * a * a
        if a:
            assert a**-2 * a**2 == 1


@pytest.mark.parametrize("m", MODULI)
def test_roots_of_unity(m):
    assert zeta(m) ** m == 1
    assert close(zeta(m), cmath.exp(2j * cmath.pi / m))
    # The primitive m-th roots of unity sum to the Moebius function of m.
    total = sum((zeta(m, k) for k in range(1, m + 1) if math.gcd(k, m) == 1), start=0)
    mobius = {1: 1, 3: -1, 4: 0, 5: -1, 7: -1, 8: 0, 9: 0, 12: 0, 15: 1, 20: 0}
    assert total == mobius[m]


def test_mixed_fields():
    a = zeta(3) + zeta(4)
    assert a.modulus == 12
    assert close(a, cmath.exp(2j * cmath.pi / 3) + 1j)
    assert zeta(12) ** 4 == zeta(3)
    assert zeta(3) == zeta(12) ** 4
    assert Fraction(1, 2) + zeta(3) == zeta(3) + Fraction(1, 2)
    assert 2 * zeta(5) == zeta(5) + zeta(5)
    assert 1 / zeta(7) == zeta(7, 6)


def test_shrink_and_embed():
    assert (zeta(12) ** 4).shrink().modulus == 3
    assert (zeta(20) ** 5).shrink() == zeta(4)
    assert (zeta(8) + zeta(8, 7)).shrink().modulus == 8  # sqrt(2)
    assert (zeta(8) ** 2 + zeta(8) ** 6).shrink().modulus == 1
    a = 1 + 2 * zeta(5)
    assert a.embed(15).modulus == 15
    assert a.embed(15) == a
    assert a.embed(15).shrink().coefficients == a.coefficients
    with pytest.raises(ValueError):
        a.embed(7)


def test_conjugates():
    a = 1 + 2 * zeta(7) - zeta(7, 3)
    assert close(a.conjugate(-1), complex(a).conjugate())
    norm = 1
    for k in range(1, 7):
        norm = norm * a.conjugate(k)
    assert norm.is_rational
    with pytest.raises(ValueError):
        a.conjugate(7)


def test_hash_and_equality():
    assert hash(zeta(3)) == hash(zeta(12) ** 4)
    assert hash(CyclotomicNumber([5])) == hash(5)
    assert hash(CyclotomicNumber([Fraction(1, 2)], 9)) == hash(Fraction(1, 2))
    assert CyclotomicNumber([3]) == 3
    assert zeta(3) != zeta(3, 2)
    assert len({zeta(3), zeta(6) - 1, zeta(12) ** 4}) == 1


@pytest.mark.parametrize(
    "r", [0, 1, 2, 3, 5, 6, 7, 10, 12, -1, -2, -3, -7, Fraction(9, 4), Fraction(3, 8)]
)
def test_square_roots(r):
    root = sqrt_rational(r)
    assert root**2 == r
    assert close(root, cmath.sqrt(complex(r)))


def test_rational_parts():
    assert CyclotomicNumber([Fraction(3, 4)], 5).is_rational
    assert CyclotomicNumber([Fraction(3, 4)], 5).to_rational() == Fraction(3, 4)
    with pytest.raises(ValueError, match="not rational"):
        zeta(5).to_rational()
    assert not CyclotomicNumber()
    with pytest.raises(ZeroDivisionError):
        CyclotomicNumber([0], 5).inverse()


def test_number_output():
    assert str(zeta(3)) == "zeta3"
    assert str(-zeta(3)) == "-zeta3"
    assert str(Fraction(1, 2) - 3 * zeta(5) ** 2) == "1/2 - 3*zeta5^2"
    assert str(CyclotomicNumber()) == "0"


# -- series -------------------------------------------------------------------


def reference_product(a, b, prec):
    """Coefficients of a*b below q^prec, by convolution of the coefficients."""
    out = {}
    ta, tb = a.terms(), b.terms()
    for i, c in ta.items():
        for k, d in tb.items():
            if i + k < prec:
                out[i + k] = out.get(i + k, 0) + c * d
    return out


@pytest.mark.parametrize("m", [3, 4, 5, 8, 9, 12])
def test_series_product(m):
    rng = random.Random(m)
    for va, vb in [(0, 0), (-2, 1), (3, -1)]:
        a = random_series(rng, m, va, va + 8)
        b = random_series(rng, m, vb, vb + 6)
        product = a * b
        assert product.prec == min(a.prec + vb, b.prec + va)
        expected = reference_product(a, b, product.prec)
        for n in range(product.valuation, product.prec):
            assert product[n] == expected.get(n, 0)


@pytest.mark.parametrize("m", [3, 4, 5, 8, 9, 12])
def test_series_inverse(m):
    rng = random.Random(100 + m)
    for val in (0, -2, 3):
        f = random_series(rng, m, val, val + 10)
        while not f[val]:
            f = random_series(rng, m, val, val + 10)
        g = f.inverse()
        assert g.valuation == -val and g.prec == 10 - val
        assert f * g == 1 + O(q**10)
        assert (1 / f) == g
        assert f / f == 1 + O(q**10)


def test_exact_series():
    w = zeta(3)
    f = 1 + w * q
    assert f.is_exact and f.prec is None
    assert f * (1 + w**2 * q) == 1 - q + q**2
    assert (w * q**3).inverse() == w**2 * q**-3
    with pytest.raises(ValueError, match="exact series"):
        f.inverse()
    g = f.inverse(prec=5)
    assert g.prec == 5 and f * g == 1 + O(q**5)


def test_powers():
    w = zeta(5)
    f = 1 + w * q + O(q**8)
    assert f**3 == f * f * f
    assert f**-2 * f**2 == 1 + O(q**8)
    assert f**0 == 1


@pytest.mark.parametrize("prec_a, prec_b", [(None, None), (6, None), (None, 4), (5, 7)])
def test_rational_series_agree_with_qseries(prec_a, prec_b):
    a = q**-1 + 2 - 3 * q**2 + Fraction(1, 2) * q**3
    b = 1 - q + 5 * q**4
    if prec_a is not None:
        a = a + O(q**prec_a)
    if prec_b is not None:
        b = b + O(q**prec_b)
    ca, cb = CyclotomicSeries.from_qseries(a, 5), CyclotomicSeries.from_qseries(b, 5)
    for op in (lambda s, t: s + t, lambda s, t: s - t, lambda s, t: s * t):
        result = op(ca, cb)
        assert result.prec == op(a, b).prec
        assert result.to_qseries() == op(a, b)
    if prec_b is not None:
        assert (ca / cb).to_qseries() == a / b
        assert (ca / cb).prec == (a / b).prec


def test_mixing_with_rationals():
    w = zeta(3)
    f = CyclotomicSeries([1, q], 3) + O(q**5)  # 1 + zeta3*q
    assert f == 1 + w * q + O(q**5)
    assert (1 + q) + f == 2 + (1 + w) * q + O(q**5)
    assert f + (1 + q) == (1 + q) + f
    assert (1 - q) - f == -(f - (1 - q))
    assert Fraction(1, 2) * f == f * Fraction(1, 2)
    assert w * (1 + q) == w + w * q
    assert (1 + q) * w == w * (1 + q)
    assert (2 * q) / w == 2 * w**2 * q
    assert isinstance(q * w, CyclotomicSeries)
    assert QSeries([1, 2]) == CyclotomicSeries([QSeries([1, 2])], 7)


def test_inspection():
    w = zeta(4)
    f = 3 * q**-1 + w * q**2 + O(q**6)
    assert f.valuation == -1 and f.degree() == 2 and f.prec == 6
    assert f[2] == w and f[0] == 0 and f[-1] == 3
    with pytest.raises(IndexError):
        f[6]
    assert f.terms() == {-1: 3, 2: w}
    assert f.coefficients(-1, 3) == [3, 0, 0, w]
    assert f.modulus == 4 and not f.is_rational
    with pytest.raises(ValueError, match="not rational"):
        f.to_qseries()
    zero = CyclotomicSeries((), 4) + O(q**3)
    assert zero.is_zero() and zero.valuation == 3
    assert CyclotomicSeries((), 4).valuation == math.inf


def test_series_fields():
    w = zeta(12) ** 4  # zeta3, written in Q(zeta12)
    f = 1 + w * q + O(q**4)
    assert f.modulus == 12
    assert f.shrink().modulus == 3
    assert f.shrink() == f
    assert CyclotomicSeries.from_qseries(1 + q + O(q**4), 12).shrink().modulus == 1
    assert f.embed(36).modulus == 36 and f.embed(36) == f
    g = zeta(4) * q + O(q**4)
    assert (f + g).modulus == 12


def test_series_conjugate_and_dilate():
    w = zeta(5)
    f = 1 + w * q - w**2 * q**3 + O(q**6)
    assert f.conjugate(2) == 1 + w**2 * q - w**4 * q**3 + O(q**6)
    assert f.dilate(2) == 1 + w * q**2 - w**2 * q**6 + O(q**12)
    assert f.theta() == w * q - 3 * w**2 * q**3 + O(q**6)


def test_twist():
    f = QSeries.from_dict({n: n + 1 for n in range(-2, 9)}, prec=9)
    for root in (Fraction(1, 3), Fraction(3, 8), Fraction(-1, 5), Fraction(7, 12)):
        g = twist(f, root)
        assert g.prec == 9
        for n in range(-2, 9):
            expected = (n + 1) * zeta(root.denominator, root.numerator * n)
            assert g[n] == expected
    assert twist(f, Fraction(1, 2)).to_qseries() == QSeries.from_dict(
        {n: (n + 1) * (-1) ** (n % 2) for n in range(-2, 9)}, prec=9
    )
    assert twist(f, 2).to_qseries() == f
    assert twist(1 + q, Fraction(1, 4)).is_exact


def test_series_output():
    w = zeta(3)
    assert str(1 + w * q + O(q**3)) == "1 + zeta3*q + O(q^3)"
    assert str(-w * q + O(q**3)) == "-zeta3*q + O(q^3)"
    assert str((1 + w) * q**2) == "(1 + zeta3)*q^2"
    assert str(CyclotomicSeries((), 3) + O(q**2)) == "O(q^2)"
    assert str(CyclotomicSeries((), 3)) == "0"


def test_numeric_evaluation():
    w = zeta(8)
    f = 1 + w * q + w**3 * q**2
    x = 0.3 + 0.1j
    root = cmath.exp(2j * cmath.pi / 8)
    assert abs(f(x) - (1 + root * x + root**3 * x**2)) < 1e-12
