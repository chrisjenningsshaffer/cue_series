import math
from fractions import Fraction

import pytest

from cue_series.series import O, QSeries, q


def test_str():
    assert str(1 - q - q**2 + O(q**5)) == "1 - q - q^2 + O(q^5)"
    assert str(QSeries([Fraction(-3, 4), 0, 2], val=-1)) == "-3/4*q^-1 + 2*q"
    assert str(O(q**7)) == "O(q^7)"
    assert str(QSeries()) == "0"


def test_no_hidden_truncation():
    # Exact arithmetic stays exact, however long the result.
    f = (1 + q) ** 40
    assert f.is_exact
    assert f[20] == math.comb(40, 20)
    assert f.degree() == 40


def test_addition_takes_the_smaller_precision():
    f = 1 + q + O(q**3)
    g = q**2 + q**5 + O(q**8)
    assert (f + g).prec == 3
    assert str(f + g) == "1 + q + q^2 + O(q^3)"
    assert str(f - f) == "O(q^3)"


def test_multiplication_precision_uses_valuations():
    f = q**2 + O(q**5)
    g = q**-1 + 1 + O(q**3)
    # Errors: q^2 * O(q^3) = O(q^5) and q^-1 * O(q^5) = O(q^4).
    assert (f * g).prec == 4
    assert str(f * g) == "q + q^2 + O(q^4)"
    assert (O(q**10) * g).prec == 9
    assert (QSeries() * g).is_exact


def test_inverse():
    fib = 1 / (1 - q - q**2 + O(q**10))
    assert fib.coefficients() == [1, 1, 2, 3, 5, 8, 13, 21, 34, 55]
    assert fib.is_integral
    half = 1 / (2 - q + O(q**4))
    assert half.coefficients() == [Fraction(1, 2**k) for k in range(1, 5)]
    laurent = 1 / (q**2 - q**3 + O(q**6))
    assert str(laurent) == "q^-2 + q^-1 + 1 + q + O(q^2)"


def test_inverse_of_exact_series():
    assert str(1 / (2 * q**3)) == "1/2*q^-3"
    with pytest.raises(ValueError, match="precision"):
        1 / (1 - q)
    assert (1 - q).inverse(prec=4) == 1 + q + q**2 + q**3
    with pytest.raises(ZeroDivisionError):
        1 / O(q**5)


def test_inverse_is_exact_to_its_precision():
    f = QSeries([3, 1, -4, 1, 5, -9, 2, 6], prec=200)
    assert f * (1 / f) == 1
    assert (f * (1 / f)).prec == 200


def test_power():
    f = q + q**2 + O(q**4)
    assert str(f**3) == "q^3 + 3*q^4 + 3*q^5 + O(q^6)"
    assert f**0 == 1
    assert f**-2 * f**2 == 1
    assert (O(q**3) ** 2).prec == 6


def test_coefficient_access():
    f = 1 + 2 * q + O(q**3)
    assert (f[-1], f[0], f[1], f[2]) == (0, 1, 2, 0)
    with pytest.raises(IndexError):
        f[3]
    with pytest.raises(TypeError):
        iter(f)
    assert f.terms() == {0: 1, 1: 2}


def test_valuation_and_zero():
    assert (q**3 + q**5).valuation == 3
    assert O(q**4).valuation == 4
    assert QSeries().valuation == math.inf
    assert O(q**4).is_zero()


def test_equality_is_up_to_common_precision():
    assert 1 + q + O(q**2) == 1 + q + 5 * q**2 + O(q**3)
    assert 1 + q + O(q**3) != 1 + q + 5 * q**2 + O(q**3)
    assert 1 + q != 1 + q + q**2
    assert q**0 == 1


def test_dilate_and_sift():
    f = QSeries(range(1, 13), prec=12)  # sum (n+1) q^n
    assert f.dilate(3).terms() == {3 * n: n + 1 for n in range(12)}
    assert f.dilate(3).prec == 36
    g = f.sift(5, 2)
    assert g.coefficients() == [3, 8]
    assert g.prec == 2
    assert f.dilate(4).sift(4, 0) == f
    assert f.dilate(4).sift(4, 1).is_zero()


def test_sift_with_negative_exponents():
    f = QSeries([1, 2, 3, 4, 5, 6, 7], val=-3)  # q^-3 .. q^3
    assert f.sift(2, 1).terms() == {-2: 1, -1: 3, 0: 5, 1: 7}


def test_theta_operator():
    f = 5 + 3 * q**2 - q**7 + O(q**9)
    assert str(f.theta()) == "6*q^2 - 7*q^7 + O(q^9)"


def test_mod():
    f = 7 - 3 * q + 10 * q**2 + O(q**4)
    assert str(f % 5) == "2 + 2*q + O(q^4)"


def test_evaluation():
    f = QSeries([1, 1, 1], val=-1)
    assert f(Fraction(1, 2)) == Fraction(7, 2)
    assert f(2.0) == 3.5


def test_from_dict():
    assert str(QSeries.from_dict({-2: 1, 3: -1}, prec=5)) == "q^-2 - q^3 + O(q^5)"


def test_to_sympy():
    sympy = pytest.importorskip("sympy")
    x = sympy.Symbol("q")
    f = 1 - q / 2 + O(q**3)
    assert f.to_sympy() == 1 - x / 2 + sympy.O(x**3)
