"""MultiSamba, checked against Hemmecke, Paule and Radu, RISC Report 25-09."""

from fractions import Fraction

import pytest
import sympy

from cue_series import (
    PrecisionError,
    QSeries,
    eta_quotient,
    modular_polynomial,
    samba,
)
from cue_series.samba import _power_basis, _Reduction
from cue_series.series import O, q

x, y = sympy.symbols("x y")


def flip(s):
    """The series with q replaced by -q."""
    terms = {n: (-1) ** n * c for n, c in s.terms().items()}
    return QSeries.from_dict(terms, prec=s.prec)


def gamma2(prec=40):
    """j and lambda at the cusps oo, 0, 1 of Gamma(2), in q = exp(pi*i*tau)."""
    lam = 16 * q * eta_quotient({1: 8, 2: -24, 4: 16}, prec=prec)
    t = q**-2 * eta_quotient({2: 24, 4: -24}, prec=prec)
    j = (t + 256) ** 3 / t**2
    return (j, j, j), (lam, 1 - lam, 1 / flip(lam))


def gamma0_2(prec=30):
    """j and t = (eta(tau)/eta(2*tau))^24 at the cusps oo, 0 of Gamma_0(2)."""
    t = q**-1 * eta_quotient({1: 24, 2: -24}, prec=prec)
    j = (t + 256) ** 3 / t**2
    return (j, j.dilate(2)), (t, 4096 * q * eta_quotient({1: -24, 2: 24}, prec=prec))


def evaluate(expr, symbols, functions):
    """The polynomial ``expr`` at tuples of series, cusp by cusp."""
    poly = sympy.Poly(expr, *symbols)
    out = []
    for i in range(len(functions[0])):
        total = QSeries()
        for monomial, c in poly.terms():
            term = QSeries([Fraction(int(c.p), int(c.q))])
            for f, e in zip(functions, monomial, strict=True):
                term = term * f[i] ** e
            total = total + term
        out.append(total)
    return tuple(out)


def vanishes(series):
    """Whether a function has a zero at every cusp, as far as it is known."""
    return all(s.is_zero() and s.prec > 0 for s in series)


def pole_orders(series):
    return tuple(-s.valuation for s in series)


def times(a, b):
    return tuple(s * t for s, t in zip(a, b, strict=True))


# -- the modular polynomial -------------------------------------------------

# Section 5.1 of the paper.
PAPER_POLYNOMIAL = (
    y**6
    - 3 * y**5
    + (6 - x / 256) * y**4
    + (x / 128 - 7) * y**3
    + (6 - x / 256) * y**2
    - 3 * y
    + 1
)


def test_paper_expansions():
    j, lam = gamma2(10)
    assert j[0] == q**-2 + 744 + 196884 * q**2 + 21493760 * q**4 + O(q**5)
    assert lam[0] == 16 * q - 128 * q**2 + 704 * q**3 - 3072 * q**4 + O(q**5)
    assert lam[1] == 1 - 16 * q + 128 * q**2 - 704 * q**3 + O(q**4)
    expected = QSeries(
        [Fraction(-1, 16), Fraction(1, 2), Fraction(-5, 4), 0, Fraction(31, 8)],
        -1,
        4,
    )
    assert lam[2] == expected


def test_paper_modular_polynomial():
    j, lam = gamma2()
    p = modular_polynomial(j, lam)
    assert sympy.expand(p - PAPER_POLYNOMIAL) == 0
    assert vanishes(evaluate(p, (x, y), (j, lam)))


def test_paper_iterations():
    j, lam = gamma2()
    reduction = _Reduction(j, 1, None)
    elements, rep = _power_basis(reduction, lam)
    # The framed pole order vectors of b_0, ..., b_5 in Section 5.1.
    assert [pole_orders(b.series) for b in elements] == [
        (0, 0, 0),
        (-1, 0, 1),
        (2, 2, 1),
        (2, 1, 1),
        (1, 1, 0),
        (1, 0, 0),
    ]
    expected = [
        1,
        y,
        y**2 - x / 256,
        y**3 - 2 * y**2 - x * y / 256 + x / 256,
        y**4 - 2 * y**3 + (4 - x / 256) * y**2 + (x / 256 - 3) * y,
        y**5
        - 3 * y**4
        + (6 - x / 256) * y**3
        + (x / 128 - 7) * y**2
        + (6 - x / 256) * y,
    ]
    for b, polynomial in zip(elements, expected, strict=True):
        assert sympy.expand(reduction.to_sympy(b.rep) - polynomial) == 0
        assert evaluate(polynomial, (x, y), (j, lam)) == b.series
    assert sympy.expand(reduction.to_sympy(rep) - PAPER_POLYNOMIAL) == 0


def test_poles_of_different_orders():
    j, t = gamma0_2()
    p = modular_polynomial(j, t)
    assert sympy.expand(p - ((y + 256) ** 3 - x * y**2)) == 0
    assert vanishes(evaluate(p, (x, y), (j, t)))


def test_simple_pole_at_every_cusp():
    _, lam = gamma2()
    F = tuple(s + 1 / s + 1 / (1 - s) for s in lam)
    assert pole_orders(F) == (1, 1, 1)
    p = modular_polynomial(F, lam)
    assert sympy.expand(p - (y**3 - (1 + x) * y**2 + x * y - 1)) == 0


def test_one_cusp():
    j = gamma2()[0][0].sift(2, 0)  # j in q = exp(2*pi*i*tau)
    assert j == q**-1 + 744 + 196884 * q + O(q**2)
    assert modular_polynomial(j, j**2 + j) == y - x**2 - x
    p = modular_polynomial([j**3], [j**2 + 1])
    assert sympy.expand(p - ((y - 1) ** 3 - x**2)) == 0


def test_trivial_relations():
    j, t = gamma0_2()
    assert modular_polynomial(j, j) == y - x
    assert modular_polynomial(j, (3, 3)) == y - 3
    assert modular_polynomial(j, (0, 0)) == y


def test_symbols():
    j, t = gamma0_2()
    u, v = sympy.symbols("u v")
    p = modular_polynomial(j, t, symbols=(u, v))
    assert sympy.expand(p - ((v + 256) ** 3 - u * v**2)) == 0
    with pytest.raises(ValueError, match="expected 2 symbols"):
        modular_polynomial(j, t, symbols=(u,))


# -- what can go wrong ------------------------------------------------------


def test_too_few_terms():
    j, lam = gamma2(4)
    with pytest.raises(PrecisionError, match="give more terms"):
        modular_polynomial(j, lam)


def test_f_needs_a_pole_at_every_cusp():
    j, lam = gamma2()
    with pytest.raises(ValueError, match="pole at every cusp"):
        modular_polynomial(lam, j)
    with pytest.raises(ValueError, match="pole at every cusp"):
        modular_polynomial((j[0], O(q**5), j[2]), lam)


def test_one_expansion_for_each_cusp():
    j, lam = gamma2()
    with pytest.raises(ValueError, match="2 expansions but F has 3"):
        modular_polynomial(j, lam[:2])
    with pytest.raises(ValueError, match="no expansions"):
        modular_polynomial(j, ())
    with pytest.raises(TypeError, match="sequence of QSeries"):
        modular_polynomial(j, "lambda")
    with pytest.raises(TypeError, match="sequence of QSeries"):
        modular_polynomial(j, (1.5, 2, 3))


def test_series_that_are_not_modular_functions():
    F = (q**-1 + O(q**5), q**-1 + O(q**5))
    # A nonzero function with a zero at every cusp.
    with pytest.raises(ValueError, match="zero at every cusp"):
        modular_polynomial(F, (q + O(q**5), q**2 + O(q**5)))
    # Different constants at the two cusps: holomorphic but not constant.
    with pytest.raises(ValueError, match="no pole at any cusp"):
        modular_polynomial(F, (1 + O(q**5), 2 + O(q**5)))
    # A cusp is missing: lambda has no pole at the two cusps given.
    j, lam = gamma2()
    with pytest.raises(ValueError, match="not expansions of modular functions"):
        modular_polynomial(j[:2], lam[:2])


# -- module bases -----------------------------------------------------------


def test_samba_basis_of_gamma2():
    j, lam = gamma2()
    basis = samba(j, lam)
    assert len(basis) == 6
    assert basis.symbols == (x, y)
    assert basis.polynomials[0] == 1
    assert basis.elements[0] == (1, 1, 1)
    # One element in each class of pole behaviour, as in the paper.
    assert sorted(pole_orders(b) for b in basis.elements) == sorted(
        [(0, 0, 0), (-1, 0, 1), (2, 2, 1), (2, 1, 1), (1, 1, 0), (1, 0, 0)]
    )
    for series, polynomial in zip(basis.elements, basis.polynomials, strict=True):
        assert evaluate(polynomial, (x, y), (j, lam)) == series


def test_samba_products_reduce_to_zero():
    j, lam = gamma2()
    basis = samba(j, lam)
    for a in basis.elements:
        for b in basis.elements:
            assert basis.reduce(times(a, b))[0] is None


def test_samba_express():
    j, lam = gamma2()
    basis = samba(j, lam)
    one = (1, 1, 1)
    inverse = tuple(1 / s for s in lam)
    for H in (
        tuple(s**7 for s in lam),
        times(j, lam),
        inverse,
        tuple(1 / (1 - s) for s in lam),
        one,
    ):
        p = basis.express(H)
        assert p is not None
        assert evaluate(p, (x, y), (j, lam)) == H
    assert basis.express(one) == 1
    assert basis.express((0, 0, 0)) == 0


def test_samba_reduce():
    j, t = gamma0_2()
    basis = samba(j, t)
    assert len(basis) == 3
    H = tuple(s**4 + 5 * s for s in t)
    remainder, coefficients = basis.reduce(H)
    assert remainder is None
    assert len(coefficients) == 3
    total = (QSeries(), QSeries())
    for c, b in zip(coefficients, basis.elements, strict=True):
        value = evaluate(c, (x,), (j,))
        total = tuple(s + v * e for s, v, e in zip(total, value, b, strict=True))
    assert total == H


def test_samba_membership():
    j, t = gamma0_2()
    basis = samba(j, tuple(s**2 for s in j))
    assert len(basis) == 1
    assert basis.express(tuple(s**3 + 2 for s in j)) == x**3 + 2
    # t has no pole at the cusp 0, so it is not a polynomial in j.
    assert basis.express(t) is None
    remainder, coefficients = basis.reduce(t)
    assert remainder == t
    assert coefficients == (0,)


def test_samba_several_generators():
    j, t = gamma0_2()
    inverse = tuple(1 / s for s in t)
    basis = samba(j, t, inverse)
    assert basis.symbols == tuple(sympy.symbols("x y1 y2"))
    # 1/t is already a polynomial in j and t, so the module is the same.
    assert len(basis) == 3
    H = tuple(a**2 - 3 * b for a, b in zip(t, inverse, strict=True))
    p = basis.express(H)
    assert evaluate(p, basis.symbols, (j, t, inverse)) == H


def test_samba_replaces_an_equivalent_element():
    j, t = gamma0_2()
    square = tuple(s**2 for s in t)
    # t is equivalent to t^2 and of lower degree, so it takes its place.
    basis = samba(j, square, t)
    assert len(basis) == 3
    y1, y2 = basis.symbols[1:]
    assert y2 in basis.polynomials
    assert y1 not in basis.polynomials
    p = basis.express(square)
    assert evaluate(p, basis.symbols, (j, square, t)) == square
    assert sorted(pole_orders(b) for b in basis.elements) == sorted(
        pole_orders(b) for b in samba(j, t).elements
    )


def test_samba_without_generators():
    j, _ = gamma0_2()
    basis = samba(j)
    assert len(basis) == 1
    assert basis.express(tuple(s**2 for s in j)) == x**2


def test_samba_too_few_terms():
    j, lam = gamma2(6)
    with pytest.raises(PrecisionError):
        samba(j, lam)
