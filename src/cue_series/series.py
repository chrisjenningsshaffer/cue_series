"""Truncated Laurent series in q with exact integer or rational coefficients.

A :class:`QSeries` is ``q^v * P(q) + O(q^prec)``, where ``P`` is a FLINT
polynomial and ``prec`` is the absolute precision: every coefficient of
``q^n`` with ``n < prec`` is known exactly. A series with ``prec is None`` is
exact (a Laurent polynomial).

Precision is carried by each series. There is no global default, so nothing is
truncated unless a series says so.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping
from fractions import Fraction
from numbers import Integral, Rational

from flint import fmpq, fmpq_poly, fmpz, fmpz_poly

__all__ = ["QSeries", "O", "q"]


def _to_flint_poly(coeffs: Iterable) -> fmpz_poly | fmpq_poly:
    coeffs = list(coeffs)
    if all(isinstance(c, (Integral, fmpz)) for c in coeffs):
        return fmpz_poly([int(c) for c in coeffs])
    return fmpq_poly([_to_fmpq(c) for c in coeffs])


def _to_fmpq(c) -> fmpq:
    if isinstance(c, (fmpq, fmpz)):
        return fmpq(c)
    if isinstance(c, Rational):
        return fmpq(int(c.numerator), int(c.denominator))
    raise TypeError(f"expected an integer or rational coefficient, got {c!r}")


def _to_python(c):
    """An ``int`` for integral values, a ``Fraction`` otherwise."""
    if isinstance(c, fmpz):
        return int(c)
    num, den = int(c.p), int(c.q)
    return num if den == 1 else Fraction(num, den)


def _common(a, b):
    """Promote two polynomials to a common coefficient ring."""
    if type(a) is type(b):
        return a, b
    return fmpq_poly(a), fmpq_poly(b)


def _min_prec(a: int | None, b: int | None) -> int | None:
    if a is None:
        return b
    if b is None:
        return a
    return min(a, b)


def _inverse_poly(a, n: int):
    """The inverse of ``a`` modulo ``q^n`` by Newton iteration; ``a(0) != 0``."""
    a0 = a[0]
    if isinstance(a, fmpz_poly) and a0 in (1, -1):
        g = fmpz_poly([int(a0)])
    else:
        a = fmpq_poly(a)
        g = fmpq_poly([1 / fmpq(a0)])
    k = 1
    while k < n:
        k = min(2 * k, n)
        g = g.mul_low(2 - a.truncate(k).mul_low(g, k), k)
    return g


class QSeries:
    """A Laurent series in q, exact or known up to ``O(q^prec)``.

    ``QSeries(coeffs, val, prec)`` is
    ``coeffs[0]*q^val + coeffs[1]*q^(val+1) + ... + O(q^prec)``.

    >>> from cue_series.series import q, O
    >>> f = 1 - q - q**2 + O(q**5)
    >>> 1 / f
    1 + q + 2*q^2 + 3*q^3 + 5*q^4 + O(q^5)
    """

    __slots__ = ("_poly", "_val", "_prec")

    # Without this, iteration would fall back to __getitem__ and never stop
    # on an exact series.
    __iter__ = None

    def __init__(self, coeffs: Iterable = (), val: int = 0, prec: int | None = None):
        self._set(_to_flint_poly(coeffs), int(val), prec)

    def _set(self, poly, val: int, prec: int | None) -> None:
        """Store ``q^val * poly + O(q^prec)`` in normal form.

        Normal form: the constant term of ``poly`` is nonzero; ``poly`` is an
        ``fmpz_poly`` whenever all coefficients are integers; a zero series has
        ``val == prec`` (or ``val == 0`` when exact).
        """
        if prec is not None:
            prec = int(prec)
            length = prec - val
            if length <= 0:
                poly = fmpz_poly()
            elif poly.length() > length:
                poly = poly.truncate(length)
        if isinstance(poly, fmpq_poly) and poly.denom() == 1:
            poly = poly.numer()
        if poly.is_zero():
            poly = fmpz_poly()
            val = prec if prec is not None else 0
        else:
            shift = 0
            while poly[shift] == 0:
                shift += 1
            if shift:
                poly = poly.right_shift(shift)
                val += shift
        self._poly = poly
        self._val = val
        self._prec = prec

    @classmethod
    def _make(cls, poly, val: int, prec: int | None) -> QSeries:
        self = object.__new__(cls)
        self._set(poly, val, prec)
        return self

    @classmethod
    def from_dict(cls, terms: Mapping[int, object], prec: int | None = None) -> QSeries:
        """Build a series from ``{exponent: coefficient}``."""
        if not terms:
            return cls((), 0, prec)
        lo, hi = min(terms), max(terms)
        coeffs = [0] * (hi - lo + 1)
        for n, c in terms.items():
            coeffs[n - lo] = c
        return cls(coeffs, lo, prec)

    @classmethod
    def _coerce(cls, x):
        if isinstance(x, QSeries):
            return x
        if isinstance(x, (Integral, Rational, fmpz, fmpq)):
            return cls([x])
        return NotImplemented

    # -- inspection ---------------------------------------------------------

    @property
    def prec(self) -> int | None:
        """Absolute precision, or ``None`` for an exact series."""
        return self._prec

    @property
    def is_exact(self) -> bool:
        return self._prec is None

    @property
    def is_integral(self) -> bool:
        """Whether every known coefficient is an integer."""
        return isinstance(self._poly, fmpz_poly)

    @property
    def valuation(self) -> int | float:
        """Exponent of the lowest nonzero term.

        For ``O(q^n)`` this is ``n``, the best lower bound; for the exact zero
        series it is ``math.inf``.
        """
        if self._poly.is_zero() and self._prec is None:
            return math.inf
        return self._val

    def is_zero(self) -> bool:
        """Whether every known coefficient is zero."""
        return self._poly.is_zero()

    def degree(self) -> int:
        """Exponent of the highest known nonzero term."""
        if self._poly.is_zero():
            raise ValueError("the zero series has no degree")
        return self._val + self._poly.degree()

    def __getitem__(self, n: int):
        """Coefficient of ``q^n`` as an ``int`` or ``Fraction``."""
        if not isinstance(n, Integral):
            raise TypeError("series coefficients are indexed by a single integer")
        if self._prec is not None and n >= self._prec:
            raise IndexError(
                f"coefficient of q^{n} is not known: precision is O(q^{self._prec})"
            )
        i = n - self._val
        if i < 0 or i >= self._poly.length():
            return 0
        return _to_python(self._poly[i])

    def coefficients(self, start: int | None = None, stop: int | None = None) -> list:
        """Coefficients of ``q^start, ..., q^(stop-1)``.

        ``start`` defaults to the valuation or 0, whichever is lower, and
        ``stop`` to the precision (one past the degree for an exact series).
        """
        if start is None:
            start = min(self._val, 0)
        if stop is None:
            if self._prec is not None:
                stop = self._prec
            else:
                stop = self._val + self._poly.length()
        return [self[n] for n in range(start, stop)]

    def terms(self) -> dict[int, object]:
        """The nonzero terms as ``{exponent: coefficient}``."""
        return {
            self._val + i: _to_python(c)
            for i, c in enumerate(self._poly.coeffs())
            if c != 0
        }

    # -- precision ----------------------------------------------------------

    def O(self, n: int) -> QSeries:
        """This series with precision lowered to ``O(q^n)``."""
        return QSeries._make(self._poly, self._val, _min_prec(self._prec, int(n)))

    def truncate(self, n: int | None = None) -> QSeries:
        """The exact Laurent polynomial of all known terms below ``q^n``."""
        if n is None:
            return QSeries._make(self._poly, self._val, None)
        length = max(int(n) - self._val, 0)
        return QSeries._make(self._poly.truncate(length), self._val, None)

    # -- arithmetic ---------------------------------------------------------

    def __neg__(self) -> QSeries:
        return QSeries._make(-self._poly, self._val, self._prec)

    def __pos__(self) -> QSeries:
        return self

    def __add__(self, other):
        other = QSeries._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        prec = _min_prec(self._prec, other._prec)
        val = min(self._val, other._val)
        if prec is not None and val >= prec:
            return QSeries._make(fmpz_poly(), prec, prec)
        a, b = _common(self._poly, other._poly)
        poly = a.left_shift(self._val - val) + b.left_shift(other._val - val)
        return QSeries._make(poly, val, prec)

    __radd__ = __add__

    def __sub__(self, other):
        other = QSeries._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        other = QSeries._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        a_exact_zero = self._prec is None and self._poly.is_zero()
        b_exact_zero = other._prec is None and other._poly.is_zero()
        if a_exact_zero or b_exact_zero:
            return QSeries()
        # The error of a*b is a*O(q^pb) + b*O(q^pa).
        prec = None
        if self._prec is not None:
            prec = self._prec + other._val
        if other._prec is not None:
            prec = _min_prec(prec, other._prec + self._val)
        val = self._val + other._val
        a, b = _common(self._poly, other._poly)
        if prec is None:
            return QSeries._make(a * b, val, None)
        if prec <= val or a.is_zero() or b.is_zero():
            return QSeries._make(fmpz_poly(), prec, prec)
        return QSeries._make(a.mul_low(b, prec - val), val, prec)

    __rmul__ = __mul__

    def inverse(self, prec: int | None = None) -> QSeries:
        """The multiplicative inverse.

        An exact series other than a monomial has no exact inverse, so ``prec``
        (the absolute precision wanted for the result) is then required.
        """
        if self._poly.is_zero():
            raise ZeroDivisionError("series is zero to its known precision")
        if self._prec is None:
            if self._poly.degree() == 0:
                c = 1 / fmpq(self._poly[0])
                return QSeries._make(fmpq_poly([c]), -self._val, None)
            if prec is None:
                raise ValueError(
                    "an exact series has no finite precision to invert to; "
                    "add a precision first, e.g. 1 / (f + O(q**20))"
                )
            length = int(prec) + self._val
        else:
            length = self._prec - self._val
            if prec is not None:
                length = min(length, int(prec) + self._val)
        if length <= 0:
            return QSeries._make(fmpz_poly(), 0, length - self._val)
        inv = _inverse_poly(self._poly, length)
        return QSeries._make(inv, -self._val, length - self._val)

    def __truediv__(self, other):
        other = QSeries._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        return self * other.inverse()

    def __rtruediv__(self, other):
        other = QSeries._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        return other * self.inverse()

    def __pow__(self, n):
        if not isinstance(n, Integral):
            return NotImplemented
        n = int(n)
        if n < 0:
            return self.inverse() ** (-n)
        if n == 0:
            return QSeries([1])
        if self._prec is None:
            return QSeries._make(self._poly**n, self._val * n, None)
        # (q^v u)^n with u known to relative precision p - v.
        prec = self._prec + (n - 1) * self._val
        if self._poly.is_zero():
            return QSeries._make(fmpz_poly(), prec, prec)
        poly = self._poly.pow_trunc(n, self._prec - self._val)
        return QSeries._make(poly, self._val * n, prec)

    def __mod__(self, m):
        """Reduce integer coefficients modulo ``m``, into ``0, ..., m-1``."""
        if not isinstance(m, Integral):
            return NotImplemented
        if not self.is_integral:
            raise ValueError("coefficients must be integers to reduce them")
        coeffs = [int(c) % int(m) for c in self._poly.coeffs()]
        return QSeries._make(fmpz_poly(coeffs), self._val, self._prec)

    # -- operators on q-series ------------------------------------------------

    def dilate(self, k: int) -> QSeries:
        """Substitute ``q -> q^k`` for an integer ``k >= 1``."""
        k = int(k)
        if k < 1:
            raise ValueError("dilation factor must be a positive integer")
        coeffs = self._poly.coeffs()
        prec = None if self._prec is None else self._prec * k
        if not coeffs:
            return QSeries._make(fmpz_poly(), 0, prec)
        spread = [0] * ((len(coeffs) - 1) * k + 1)
        spread[::k] = coeffs
        return QSeries._make(type(self._poly)(spread), self._val * k, prec)

    def sift(self, m: int, r: int = 0) -> QSeries:
        """The series ``sum a(m*n + r) q^n`` for ``self = sum a(n) q^n``."""
        m, r = int(m), int(r)
        if m < 1:
            raise ValueError("modulus must be a positive integer")
        n_min = -((r - self._val) // m)  # ceil((val - r) / m)
        prec = None if self._prec is None else -((r - self._prec) // m)
        first = m * n_min + r - self._val
        coeffs = self._poly.coeffs()[first::m]
        if not coeffs:
            return QSeries._make(fmpz_poly(), 0, prec)
        return QSeries._make(type(self._poly)(coeffs), n_min, prec)

    def theta(self) -> QSeries:
        """Apply ``q d/dq``, which sends ``sum a(n) q^n`` to ``sum n a(n) q^n``."""
        coeffs = [(self._val + i) * c for i, c in enumerate(self._poly.coeffs())]
        if not coeffs:
            return self
        return QSeries._make(type(self._poly)(coeffs), self._val, self._prec)

    def __call__(self, x):
        """Evaluate the known terms at a number ``x`` (the O-term is dropped)."""
        acc = 0
        for c in reversed(self._poly.coeffs()):
            acc = acc * x + _to_python(c)
        return acc * x**self._val if self._val else acc

    # -- comparison and output ----------------------------------------------

    def __eq__(self, other):
        """Equality up to the smaller of the two precisions.

        ``f == g`` says that f and g agree on every coefficient both know.
        Because of that, series are not hashable.
        """
        other = QSeries._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        prec = _min_prec(self._prec, other._prec)
        a, b = (self, other) if prec is None else (self.O(prec), other.O(prec))
        return (
            a._val == b._val and type(a._poly) is type(b._poly) and a._poly == b._poly
        )

    def __str__(self) -> str:
        parts: list[str] = []
        for n, c in self.terms().items():
            sign = "-" if c < 0 else "+"
            mag = abs(c)
            power = "" if n == 0 else "q" if n == 1 else f"q^{n}"
            if not power:
                body = str(mag)
            elif mag == 1:
                body = power
            else:
                body = f"{mag}*{power}"
            if parts:
                parts.append(f" {sign} {body}")
            else:
                parts.append(f"-{body}" if c < 0 else body)
        if self._prec is not None:
            order = f"O(q^{self._prec})"
            parts.append(f" + {order}" if parts else order)
        return "".join(parts) or "0"

    __repr__ = __str__

    def to_sympy(self, symbol=None):
        """Convert to a SymPy expression, with an ``O`` term if not exact."""
        import sympy

        x = sympy.Symbol("q") if symbol is None else symbol
        expr = sympy.Add(
            *[sympy.Rational(str(c)) * x**n for n, c in self.terms().items()]
        )
        if self._prec is not None:
            expr += sympy.O(x**self._prec)
        return expr


def O(x: QSeries) -> QSeries:
    """The zero series of precision n, written ``O(q**n)``.

    >>> from cue_series.series import q
    >>> 1 + q + O(q**3)
    1 + q + O(q^3)
    """
    is_monomial = (
        isinstance(x, QSeries)
        and x.is_exact
        and not x.is_zero()
        and x.degree() == x._val
    )
    if not is_monomial:
        raise ValueError("O() takes a power of q, as in O(q**10)")
    return QSeries._make(fmpz_poly(), x._val, x._val)


#: The variable q, as an exact series.
q = QSeries([0, 1])
