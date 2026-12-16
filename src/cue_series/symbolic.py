"""Symbolic q-series: SymPy expressions in q, expanded on demand.

``q`` is a SymPy symbol, so ``1 / (1 - q)`` or ``1 / qpochhammer(q, q)`` keeps
its algebraic form and can be manipulated like any SymPy expression.
:func:`series` expands an expression to a :class:`~cue_series.series.QSeries`.

>>> from cue_series import q, series
>>> f = 1 / (1 - q)
>>> f
1/(1 - q)
>>> series(f, 4)
1 + q + q^2 + q^3 + q^4 + O(q^5)
"""

from __future__ import annotations

from fractions import Fraction

import sympy

from .products import qpochhammer_series
from .series import QSeries

__all__ = ["q", "qpochhammer", "series"]

#: The variable q.
q = sympy.Symbol("q")

_Q = QSeries([0, 1])


class qpochhammer(sympy.Function):
    """The q-Pochhammer symbol ``(a; q)_n``, unevaluated.

    ``qpochhammer(a, base)`` is the infinite product
    ``prod_{j>=0} (1 - a * base^j)`` and ``qpochhammer(a, base, n)`` its first
    n factors.

    >>> from cue_series import q, series
    >>> qpochhammer(q, q)
    qpochhammer(q, q, oo)
    >>> series(qpochhammer(q, q), 7)
    1 - q - q^2 + q^5 + q^7 + O(q^8)
    >>> series(qpochhammer(-q, q**2) / qpochhammer(q, q, 2), 4)
    1 + 2*q + 3*q^2 + 5*q^3 + 7*q^4 + O(q^5)
    """

    nargs = 3

    def __new__(cls, a, base, n=sympy.oo, **options):
        return super().__new__(cls, a, base, n, **options)

    @classmethod
    def eval(cls, a, base, n):
        if n.is_zero:
            return sympy.S.One

    def _latex(self, printer):
        a, base, n = (printer._print(arg) for arg in self.args)
        return rf"\left({a}; {base}\right)_{{{n}}}"


class _NeedPrecision(Exception):
    """The working precision is too low to see a leading term."""


def _monomial(expr) -> tuple[Fraction, int] | None:
    """``(c, k)`` if ``expr == c * q**k`` with c rational and k an integer."""
    c, k = expr.as_coeff_exponent(q)
    if c.is_Rational and k.is_Integer:
        return Fraction(int(c.p), int(c.q)), int(k)
    return None


def _invert(value: QSeries, work: int) -> QSeries:
    if value.is_zero():
        if value.is_exact:
            raise ZeroDivisionError("division by zero")
        raise _NeedPrecision
    if value.is_exact:
        return value.inverse(prec=work)
    return value.inverse()


def _expand_qpochhammer(expr, work: int) -> QSeries:
    a, base, n = expr.args
    a_monomial = _monomial(a)
    base_monomial = _monomial(base)
    if a_monomial is None or base_monomial is None:
        raise NotImplementedError(
            f"cannot expand {expr}: both arguments must be rational multiples "
            "of powers of q"
        )
    c, k = a_monomial
    base_coefficient, b = base_monomial
    if base_coefficient != 1 or b < 1 or k < 0:
        raise NotImplementedError(
            f"cannot expand {expr}: need (c*q^k; q^b)_n with k >= 0 and b >= 1"
        )
    if n == sympy.oo:
        count = None
    elif n.is_Integer and n >= 0:
        count = int(n)
    else:
        raise NotImplementedError(
            f"cannot expand {expr}: n must be a nonnegative integer or oo"
        )
    if c.denominator == 1:
        c = int(c)
    return qpochhammer_series(k, b, count, c=c, prec=work)


def _expand(expr, work: int) -> QSeries:
    """Expand with infinite objects computed to ``O(q^work)``."""
    if expr == q:
        return _Q
    if expr.is_Rational:
        return QSeries([Fraction(int(expr.p), int(expr.q))])
    if expr.is_Add:
        total = QSeries()
        for arg in expr.args:
            total = total + _expand(arg, work)
        return total
    if expr.is_Mul:
        product = QSeries([1])
        for arg in expr.args:
            product = product * _expand(arg, work)
        return product
    if expr.is_Pow:
        base, exponent = expr.args
        if not exponent.is_Integer:
            raise NotImplementedError(
                f"cannot expand {expr}: only integer powers are supported"
            )
        value = _expand(base, work)
        if exponent < 0:
            value = _invert(value, work)
        return value ** abs(int(exponent))
    if isinstance(expr, qpochhammer):
        return _expand_qpochhammer(expr, work)
    if expr in (sympy.zoo, sympy.nan, sympy.oo, -sympy.oo):
        raise ZeroDivisionError(f"expression contains {expr}")
    if expr.is_Float:
        raise ValueError(
            f"inexact coefficient {expr}: write fractions as q/2 or "
            "sympy.Rational(1, 2), not 0.5"
        )
    if expr.is_Symbol:
        raise NotImplementedError(
            f"cannot expand in the extra variable {expr}: only q is supported"
        )
    raise NotImplementedError(f"cannot expand {expr.func.__name__}: {expr}")


def series(expr, n: int) -> QSeries:
    """Expand an expression in q through the ``q^n`` term.

    The result is a :class:`~cue_series.series.QSeries` with every coefficient
    up to ``q^n`` exact, followed by ``O(q^(n+1))``.

    >>> from cue_series import q
    >>> series(1 / (1 - q - q**2), 6)
    1 + q + 2*q^2 + 3*q^3 + 5*q^4 + 8*q^5 + 13*q^6 + O(q^7)
    >>> series(q**-1 / (1 - q) ** 2, 2)
    q^-1 + 2 + 3*q + 4*q^2 + O(q^3)

    Supported: rational numbers, ``q``, sums, products, integer powers and
    :class:`qpochhammer`.
    """
    expr = sympy.sympify(expr)
    target = int(n) + 1
    # Negative powers of q and cancelled leading terms cost precision, so the
    # working precision is raised until the result reaches the target.
    work = max(target, 1)
    limit = 64 * max(target, 1) + 1024
    reached = None
    while work <= limit:
        try:
            result = _expand(expr, work)
        except _NeedPrecision:
            work *= 2
            continue
        if result.prec is None or result.prec >= target:
            return result.O(target)
        if reached is not None and result.prec <= reached:
            break
        reached = result.prec
        work += target - result.prec
    raise ZeroDivisionError(
        f"could not expand {expr} to O(q^{target}): a denominator appears to "
        f"vanish (checked to working precision {work})"
    )
