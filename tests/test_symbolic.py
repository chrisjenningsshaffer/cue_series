import pytest
import sympy

from cue_series import (
    eta_quotient,
    partition_series,
    prodmake,
    q,
    qpochhammer,
    series,
)


def test_expression_keeps_its_algebraic_form():
    f = 1 / (1 - q)
    assert str(f) == "1/(1 - q)"
    assert sympy.simplify(f * (1 - q)) == 1
    assert str(series(f, 10)) == (
        "1 + q + q^2 + q^3 + q^4 + q^5 + q^6 + q^7 + q^8 + q^9 + q^10 + O(q^11)"
    )


def test_result_is_known_through_q_to_the_n():
    for n in (0, 1, 7):
        expansion = series(1 / (1 - q), n)
        assert expansion.prec == n + 1
        assert expansion[n] == 1


def test_polynomials_get_an_order_term_too():
    assert str(series((1 + q) ** 3, 5)) == "1 + 3*q + 3*q^2 + q^3 + O(q^6)"
    assert str(series((1 + q) ** 3, 1)) == "1 + 3*q + O(q^2)"
    assert str(series(sympy.Rational(3, 4), 2)) == "3/4 + O(q^3)"


def test_precision_survives_negative_powers_and_cancellation():
    # Each of these loses precision at a fixed working precision.
    assert series(q**-3 / (1 - q), 2).coefficients(-3, 3) == [1] * 6
    cancelling = series(q / (q - q**2), 5)
    assert cancelling == series(1 / (1 - q), 5)
    assert cancelling.prec == 6
    # The denominator starts at q^2, visible only from working precision 3 on.
    deep = series(1 / (qpochhammer(q, q) - 1 + q), 0)
    assert str(deep) == "-q^-2 + O(q^1)"


def test_rational_coefficients():
    assert str(series(1 / (2 - q), 2)) == "1/2 + 1/4*q + 1/8*q^2 + O(q^3)"
    with pytest.raises(ValueError, match="inexact"):
        series(0.5 * q, 3)


def test_qpochhammer():
    assert series(1 / qpochhammer(q, q), 50) == partition_series(51)
    assert qpochhammer(q, q, 0) == 1
    finite = series(qpochhammer(q, q, 3), 10)
    assert str(finite) == "1 - q - q^2 + q^4 + q^5 - q^6 + O(q^11)"
    half = series(qpochhammer(q / 2, q, 2), 5)
    assert str(half) == "1 - 1/2*q - 1/2*q^2 + 1/4*q^3 + O(q^6)"


def test_eta_quotient_from_symbolic_products():
    theta3 = qpochhammer(q**2, q**2) ** 5 / (
        qpochhammer(q, q) ** 2 * qpochhammer(q**4, q**4) ** 2
    )
    assert series(theta3, 99) == eta_quotient({1: -2, 2: 5, 4: -2}, prec=100)


def test_rogers_ramanujan():
    lhs = sum(q ** (n * n) / qpochhammer(q, q, n) for n in range(8))
    rhs = 1 / (qpochhammer(q, q**5) * qpochhammer(q**4, q**5))
    assert series(lhs, 60) == series(rhs, 60)
    assert set(prodmake(series(lhs, 60))) == {
        k for k in range(1, 61) if k % 5 in (1, 4)
    }


def test_substitution_before_expanding():
    f = 1 / qpochhammer(q, q)
    assert series(f.subs(q, q**3), 30) == partition_series(11).dilate(3).O(31)


def test_latex():
    assert sympy.latex(qpochhammer(-q, q**2)) == r"\left(- q; q^{2}\right)_{\infty}"


def test_unsupported_expressions_say_why():
    z = sympy.Symbol("z")
    with pytest.raises(NotImplementedError, match="extra variable z"):
        series(1 / (1 - z * q), 3)
    with pytest.raises(NotImplementedError, match="integer powers"):
        series(sympy.sqrt(1 - q), 3)
    with pytest.raises(NotImplementedError, match="rational multiples"):
        series(qpochhammer(z, q), 3)
    with pytest.raises(NotImplementedError, match="exp"):
        series(sympy.exp(q), 3)


def test_division_by_zero():
    with pytest.raises(ZeroDivisionError):
        series(1 / sympy.S.Zero, 3)
    # (q^2; q)_oo (1 - q) = (q; q)_oo, which SymPy does not know.
    hidden_zero = qpochhammer(q**2, q) * (1 - q) - qpochhammer(q, q)
    with pytest.raises(ZeroDivisionError, match="vanish"):
        series(1 / hidden_zero, 3)
    assert str(series(hidden_zero, 20)) == "O(q^21)"
