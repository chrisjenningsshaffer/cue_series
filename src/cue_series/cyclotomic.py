"""Numbers and q-series with coefficients in a cyclotomic field Q(zeta_m).

Here ``zeta_m = exp(2*pi*i/m)``. An element of Q(zeta_m) is written in the
basis ``1, zeta_m, ..., zeta_m^(d-1)`` with ``d = phi(m)``, the degree of the
cyclotomic polynomial. Since Q(zeta_m) is Q(zeta_(2m)) for odd m, a modulus
``m = 2 mod 4`` is always replaced by ``m / 2``.

A :class:`CyclotomicSeries` is ``f_0 + zeta f_1 + ... + zeta^(d-1) f_(d-1)``
with each part ``f_j`` a :class:`~cue_series.series.QSeries`, so the heavy
arithmetic still runs on rational polynomials in FLINT. Values in different
fields combine in the smallest field that contains both, and a rational
:class:`~cue_series.series.QSeries` or number mixes with either type.
"""

from __future__ import annotations

import cmath
import math
from collections.abc import Iterable
from fractions import Fraction
from functools import cache
from numbers import Integral, Rational

import sympy
from flint import fmpq, fmpq_mat, fmpq_poly, fmpz, fmpz_poly

from .series import QSeries, _min_prec, _to_fmpq, _to_python

__all__ = ["CyclotomicNumber", "CyclotomicSeries", "zeta", "sqrt_rational", "twist"]


# -- fields -------------------------------------------------------------------


def _check_modulus(m) -> int:
    if not isinstance(m, Integral) or m < 1:
        raise ValueError(
            f"the modulus of a cyclotomic field is a positive integer, got {m!r}"
        )
    return int(m)


def _normal_modulus(m: int) -> int:
    """The modulus Q(zeta_m) is stored with: ``m / 2`` when ``m = 2 mod 4``."""
    return m // 2 if m % 4 == 2 else m


@cache
def _cyclotomic(m: int) -> fmpz_poly:
    return fmpz_poly.cyclotomic(m)


@cache
def _power_vector(m: int, k: int) -> tuple[int, tuple[int, ...]]:
    """``zeta_m^k`` in the stored field: ``(modulus, coordinates)``.

    The coordinates are integers: ``zeta_m^k`` is a power of ``zeta_n`` for
    the stored modulus n, up to sign, and the powers reduce with the monic
    polynomial ``Phi_n``.
    """
    k %= m
    n = _normal_modulus(m)
    sign = 1
    if n != m:
        # zeta_(2n) = -zeta_n^((n + 1) / 2) for odd n.
        sign = -1 if k % 2 else 1
        k = k * (n + 1) // 2 % n
    phi = _cyclotomic(n)
    reduced = fmpz_poly([0] * k + [1]) % phi
    coords = [sign * int(c) for c in reduced.coeffs()]
    coords += [0] * (phi.degree() - len(coords))
    return n, tuple(coords)


def _degree(m: int) -> int:
    return _cyclotomic(m).degree()


def _linear(m: int, terms: Iterable[tuple[int, object]]):
    """``sum c * zeta_m^k`` over ``terms = [(k, c), ...]``, in the stored field.

    The values ``c`` are rational numbers or series; returns ``(n, parts)``
    with n the stored modulus and ``parts`` the coordinates.
    """
    n = _normal_modulus(m)
    parts: list = [0] * _degree(n)
    for k, c in terms:
        _, coords = _power_vector(m, k)
        for j, e in enumerate(coords):
            if e:
                parts[j] = parts[j] + e * c
    return n, parts


@cache
def _descent(m: int, k: int):
    """The data to write an element of Q(zeta_m) in the basis of Q(zeta_k).

    Returns ``(pivots, inverse, embedding)``: ``embedding`` has the
    coordinates of ``zeta_k^i`` in Q(zeta_m) as its columns, ``pivots`` are
    rows on which it is invertible and ``inverse`` is its inverse there.
    """
    columns = [_power_vector(m, i * (m // k))[1] for i in range(_degree(k))]
    rows = len(columns[0])
    embedding = fmpq_mat(
        rows, len(columns), [c[r] for r in range(rows) for c in columns]
    )
    reduced, _ = embedding.transpose().rref()
    pivots = []
    for i in range(reduced.nrows()):
        j = next(j for j in range(reduced.ncols()) if reduced[i, j] != 0)
        pivots.append(j)
    square = fmpq_mat(
        len(pivots),
        len(columns),
        [embedding[r, c] for r in pivots for c in range(len(columns))],
    )
    return tuple(pivots), square.inv(), embedding


def _smaller_moduli(m: int) -> list[int]:
    """The stored moduli of the maximal proper subfields Q(zeta_(m/p))."""
    out = []
    for p in sympy.primefactors(m):
        k = _normal_modulus(m // p)
        if k != m and k not in out:
            out.append(k)
    return out


# -- numbers ------------------------------------------------------------------


class CyclotomicNumber:
    """An element of Q(zeta_m), from its coordinates in ``1, zeta_m, zeta_m^2, ...``.

    ``CyclotomicNumber(coeffs, m)`` is ``sum coeffs[j] * zeta_m^j``; there may
    be more coefficients than the degree of the field.

    >>> w = zeta(3)
    >>> w**2 + w + 1
    0
    >>> (1 + 2 * w) ** 2
    -3
    >>> 1 / (1 - w)
    2/3 + 1/3*zeta3
    """

    __slots__ = ("_m", "_poly")

    def __init__(self, coeffs: Iterable = (), m: int = 1):
        m = _check_modulus(m)
        n, parts = _linear(m, ((k, _to_fmpq(c)) for k, c in enumerate(coeffs)))
        self._m = n
        self._poly = fmpq_poly(parts)

    @classmethod
    def _make(cls, m: int, poly: fmpq_poly) -> CyclotomicNumber:
        """From a polynomial in ``zeta_m`` for a stored modulus m."""
        self = object.__new__(cls)
        self._m = m
        self._poly = (
            poly % fmpq_poly(_cyclotomic(m)) if poly.degree() >= _degree(m) else poly
        )
        return self

    @classmethod
    def _coerce(cls, x):
        if isinstance(x, CyclotomicNumber):
            return x
        if isinstance(x, (Integral, Rational, fmpz, fmpq)):
            return cls._make(1, fmpq_poly([_to_fmpq(x)]))
        return NotImplemented

    # -- inspection -----------------------------------------------------------

    @property
    def modulus(self) -> int:
        """The m of the field Q(zeta_m) the number is written in."""
        return self._m

    @property
    def coefficients(self) -> list:
        """The coordinates in ``1, zeta_m, ..., zeta_m^(d-1)``."""
        coeffs = [_to_python(c) for c in self._poly.coeffs()]
        return coeffs + [0] * (_degree(self._m) - len(coeffs))

    @property
    def is_rational(self) -> bool:
        return self._poly.degree() <= 0

    def to_rational(self):
        """The value as an ``int`` or ``Fraction``; ``ValueError`` if irrational."""
        if not self.is_rational:
            raise ValueError(f"{self} is not rational")
        return _to_python(self._poly[0])

    def __bool__(self) -> bool:
        return not self._poly.is_zero()

    # -- fields ---------------------------------------------------------------

    def embed(self, m: int) -> CyclotomicNumber:
        """The same number written in Q(zeta_m); m must be a multiple of the modulus."""
        target = _normal_modulus(_check_modulus(m))
        if target % self._m:
            raise ValueError(f"Q(zeta_{self._m}) is not contained in Q(zeta_{m})")
        if target == self._m:
            return self
        step = target // self._m
        power = fmpq_poly([0] * step + [1])
        return CyclotomicNumber._make(target, self._poly(power))

    def conjugate(self, k: int) -> CyclotomicNumber:
        """The Galois conjugate that sends ``zeta_m`` to ``zeta_m^k``."""
        k = int(k)
        if math.gcd(k, self._m) != 1:
            raise ValueError(f"{k} is not prime to the modulus {self._m}")
        _, parts = _linear(
            self._m, ((j * k, c) for j, c in enumerate(self._poly.coeffs()))
        )
        return CyclotomicNumber._make(self._m, fmpq_poly(parts))

    def _descend(self, k: int) -> CyclotomicNumber | None:
        """This number in Q(zeta_k), or ``None`` if it is not in that field."""
        pivots, inverse, embedding = _descent(self._m, k)
        coords = [self._poly[j] for j in range(_degree(self._m))]
        column = fmpq_mat(len(pivots), 1, [coords[r] for r in pivots])
        solution = inverse * column
        if embedding * solution != fmpq_mat(len(coords), 1, coords):
            return None
        return CyclotomicNumber._make(
            k, fmpq_poly([solution[i, 0] for i in range(solution.nrows())])
        )

    def shrink(self) -> CyclotomicNumber:
        """The same number in the smallest cyclotomic field that contains it.

        >>> (zeta(12) ** 4).shrink()
        zeta3
        """
        current = self
        while current._m > 1:
            for k in _smaller_moduli(current._m):
                smaller = current._descend(k)
                if smaller is not None:
                    current = smaller
                    break
            else:
                break
        return current

    # -- arithmetic -----------------------------------------------------------

    @staticmethod
    def _align(a: CyclotomicNumber, b: CyclotomicNumber):
        if a._m == b._m:
            return a._m, a._poly, b._poly
        m = math.lcm(a._m, b._m)
        return m, a.embed(m)._poly, b.embed(m)._poly

    def _binary(self, other, op, reflected=False):
        from_series = _series_operand(other)
        if from_series is not None:
            mine = CyclotomicSeries._coerce(self)
            return op(from_series, mine) if reflected else op(mine, from_series)
        other = CyclotomicNumber._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        a, b = (other, self) if reflected else (self, other)
        m, p, r = CyclotomicNumber._align(a, b)
        return CyclotomicNumber._make(m, op(p, r))

    def __add__(self, other):
        return self._binary(other, lambda a, b: a + b)

    def __radd__(self, other):
        return self._binary(other, lambda a, b: a + b, reflected=True)

    def __sub__(self, other):
        return self._binary(other, lambda a, b: a - b)

    def __rsub__(self, other):
        return self._binary(other, lambda a, b: a - b, reflected=True)

    def __mul__(self, other):
        return self._binary(other, lambda a, b: a * b)

    def __rmul__(self, other):
        return self._binary(other, lambda a, b: a * b, reflected=True)

    def __truediv__(self, other):
        series = _series_operand(other)
        if series is not None:
            return CyclotomicSeries._coerce(self) / series
        other = CyclotomicNumber._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        return self * other.inverse()

    def __rtruediv__(self, other):
        series = _series_operand(other)
        if series is not None:
            return series / CyclotomicSeries._coerce(self)
        other = CyclotomicNumber._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        return other * self.inverse()

    def __neg__(self) -> CyclotomicNumber:
        return CyclotomicNumber._make(self._m, -self._poly)

    def __pos__(self) -> CyclotomicNumber:
        return self

    def inverse(self) -> CyclotomicNumber:
        if self._poly.is_zero():
            raise ZeroDivisionError("division by zero in a cyclotomic field")
        if self.is_rational:
            return CyclotomicNumber._make(self._m, fmpq_poly([1 / self._poly[0]]))
        g, s, _ = self._poly.xgcd(fmpq_poly(_cyclotomic(self._m)))
        return CyclotomicNumber._make(self._m, s * (1 / g[0]))

    def __pow__(self, n):
        if not isinstance(n, Integral):
            return NotImplemented
        n = int(n)
        base = self if n >= 0 else self.inverse()
        result = CyclotomicNumber._make(self._m, fmpq_poly([1]))
        n = abs(n)
        while n:
            if n & 1:
                result = result * base
            n >>= 1
            if n:
                base = base * base
        return result

    # -- comparison and output ------------------------------------------------

    def __eq__(self, other):
        other = CyclotomicNumber._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        _, p, r = CyclotomicNumber._align(self, other)
        return p == r

    def __hash__(self):
        smallest = self.shrink()
        if smallest.is_rational:
            return hash(Fraction(smallest.to_rational()))
        return hash((smallest._m, tuple(smallest.coefficients)))

    def __complex__(self) -> complex:
        root = cmath.exp(2j * cmath.pi / self._m)
        return sum(float(c) * root**j for j, c in enumerate(self.coefficients))

    def to_sympy(self) -> sympy.Expr:
        """The number as a SymPy expression in ``exp(2*pi*I/m)``."""
        root = sympy.exp(2 * sympy.pi * sympy.I / self._m)
        return sympy.Add(
            *[
                sympy.Rational(str(c)) * root**j
                for j, c in enumerate(self.coefficients)
                if c
            ]
        )

    def __str__(self) -> str:
        name = f"zeta{self._m}"
        parts: list[str] = []
        for j, c in enumerate(self.coefficients):
            if not c:
                continue
            power = "" if j == 0 else name if j == 1 else f"{name}^{j}"
            mag = abs(c)
            if not power:
                body = str(mag)
            elif mag == 1:
                body = power
            else:
                body = f"{mag}*{power}"
            if parts:
                parts.append(f" {'-' if c < 0 else '+'} {body}")
            else:
                parts.append(f"-{body}" if c < 0 else body)
        return "".join(parts) or "0"

    __repr__ = __str__


def zeta(m: int, k: int = 1) -> CyclotomicNumber:
    """The root of unity ``zeta_m^k = exp(2*pi*i*k/m)``.

    >>> zeta(4)
    zeta4
    >>> zeta(6)
    1 + zeta3
    >>> zeta(5) ** 5
    1
    """
    m = _check_modulus(m)
    n, coords = _power_vector(m, int(k))
    return CyclotomicNumber._make(n, fmpq_poly(list(coords)))


@cache
def _sqrt_prime(p: int) -> CyclotomicNumber:
    """The positive square root of a prime, from a Gauss sum."""
    if p == 2:
        return zeta(8) - zeta(8, 3)
    # The Gauss sum is sqrt(p) for p = 1 mod 4 and i * sqrt(p) for p = 3 mod 4.
    gauss = CyclotomicNumber([0] + [sympy.jacobi_symbol(a, p) for a in range(1, p)], p)
    return gauss if p % 4 == 1 else -zeta(4) * gauss


def sqrt_rational(r) -> CyclotomicNumber:
    """The principal square root of a rational number, in a cyclotomic field.

    >>> sqrt_rational(Fraction(9, 4))
    3/2
    >>> sqrt_rational(-3)
    1 + 2*zeta3
    >>> sqrt_rational(2) ** 2
    2
    """
    if not isinstance(r, (Integral, Rational)):
        raise TypeError(f"expected a rational number, got {r!r}")
    r = Fraction(r)
    if r == 0:
        return CyclotomicNumber()
    # sqrt(n / d) = sqrt(n * d) / d
    product = abs(r.numerator * r.denominator)
    root = CyclotomicNumber([Fraction(1, r.denominator)])
    for p, e in sympy.factorint(product).items():
        root = root * p ** (e // 2)
        if e % 2:
            root = root * _sqrt_prime(p)
    if r < 0:
        root = root * zeta(4)
    return root.shrink()


# -- series -------------------------------------------------------------------


def _series_operand(x):
    """``x`` as a CyclotomicSeries if it is a series of either kind, else None."""
    if isinstance(x, CyclotomicSeries):
        return x
    if isinstance(x, QSeries):
        return CyclotomicSeries.from_qseries(x)
    return None


def _zero_like(prec):
    return QSeries((), 0, prec)


class CyclotomicSeries:
    """A Laurent series in q with coefficients in Q(zeta_m).

    ``CyclotomicSeries(parts, m)`` is ``sum zeta_m^j * parts[j]``, where each
    part is a :class:`~cue_series.series.QSeries` or a rational number. The
    precision is the smallest precision of the parts.

    >>> from cue_series.series import q, O
    >>> w = zeta(3)
    >>> f = 1 + w * q + O(q**4)
    >>> f
    1 + zeta3*q + O(q^4)
    >>> f * (1 + w**2 * q)
    1 - q + q^2 + O(q^4)
    >>> 1 / f
    1 - zeta3*q + (-1 - zeta3)*q^2 - q^3 + O(q^4)
    """

    __slots__ = ("_m", "_parts", "_prec")

    __iter__ = None

    def __init__(self, parts: Iterable = (), m: int = 1):
        m = _check_modulus(m)
        series = []
        for p in parts:
            p = QSeries._coerce(p)
            if p is NotImplemented:
                raise TypeError(
                    "the parts of a CyclotomicSeries are QSeries or rationals"
                )
            series.append(p)
        n, combined = _linear(m, enumerate(series))
        self._set(n, combined)

    def _set(self, m: int, parts) -> None:
        """Store parts of the stored modulus m, all with one precision."""
        parts = [p if isinstance(p, QSeries) else QSeries([p]) for p in parts]
        prec = None
        for p in parts:
            prec = _min_prec(prec, p.prec)
        if prec is not None:
            parts = [p.O(prec) for p in parts]
        self._m = m
        self._parts = tuple(parts)
        self._prec = prec

    @classmethod
    def _make(cls, m: int, parts) -> CyclotomicSeries:
        self = object.__new__(cls)
        self._set(m, parts)
        return self

    @classmethod
    def from_qseries(cls, f: QSeries, m: int = 1) -> CyclotomicSeries:
        """A rational series as a series over Q(zeta_m)."""
        m = _normal_modulus(_check_modulus(m))
        zero = QSeries() if f.prec is None else _zero_like(f.prec)
        return cls._make(m, [f] + [zero] * (_degree(m) - 1))

    @classmethod
    def _coerce(cls, x):
        if isinstance(x, CyclotomicSeries):
            return x
        if isinstance(x, QSeries):
            return cls.from_qseries(x)
        if isinstance(x, (Integral, Rational, fmpz, fmpq)):
            return cls.from_qseries(QSeries([x]))
        if isinstance(x, CyclotomicNumber):
            return cls._make(x._m, [QSeries([c]) for c in x.coefficients])
        return NotImplemented

    # -- inspection -----------------------------------------------------------

    @property
    def modulus(self) -> int:
        """The m of the field Q(zeta_m) the coefficients are written in."""
        return self._m

    @property
    def parts(self) -> tuple[QSeries, ...]:
        """The rational series ``f_j`` with ``self = sum zeta_m^j * f_j``."""
        return self._parts

    @property
    def prec(self) -> int | None:
        """Absolute precision, or ``None`` for an exact series."""
        return self._prec

    @property
    def is_exact(self) -> bool:
        return self._prec is None

    @property
    def is_rational(self) -> bool:
        """Whether every known coefficient is rational."""
        return all(p.is_zero() for p in self._parts[1:])

    def to_qseries(self) -> QSeries:
        """The series as a :class:`QSeries`; ``ValueError`` if it is not rational."""
        if not self.is_rational:
            raise ValueError("the series has coefficients that are not rational")
        return self._parts[0]

    @property
    def valuation(self) -> int | float:
        """Exponent of the lowest nonzero term; see :attr:`QSeries.valuation`."""
        nonzero = [p.valuation for p in self._parts if not p.is_zero()]
        if nonzero:
            return min(nonzero)
        return math.inf if self._prec is None else self._prec

    def is_zero(self) -> bool:
        """Whether every known coefficient is zero."""
        return all(p.is_zero() for p in self._parts)

    def degree(self) -> int:
        """Exponent of the highest known nonzero term."""
        nonzero = [p.degree() for p in self._parts if not p.is_zero()]
        if not nonzero:
            raise ValueError("the zero series has no degree")
        return max(nonzero)

    def __getitem__(self, n: int) -> CyclotomicNumber:
        """Coefficient of ``q^n``, as a :class:`CyclotomicNumber`."""
        return CyclotomicNumber._make(
            self._m, fmpq_poly([_to_fmpq(p[n]) for p in self._parts])
        )

    def coefficients(self, start: int | None = None, stop: int | None = None) -> list:
        """Coefficients of ``q^start, ..., q^(stop-1)``.

        The defaults are those of :meth:`QSeries.coefficients`.
        """
        if start is None:
            start = min(self.valuation, 0) if not self.is_zero() else 0
        if stop is None:
            stop = self._prec if self._prec is not None else self.degree() + 1
        return [self[n] for n in range(start, stop)]

    def terms(self) -> dict[int, CyclotomicNumber]:
        """The nonzero terms as ``{exponent: coefficient}``."""
        exponents = sorted({n for p in self._parts for n in p.terms()})
        return {n: self[n] for n in exponents}

    # -- fields ---------------------------------------------------------------

    def embed(self, m: int) -> CyclotomicSeries:
        """The same series over Q(zeta_m); m must be a multiple of the modulus."""
        target = _normal_modulus(_check_modulus(m))
        if target % self._m:
            raise ValueError(f"Q(zeta_{self._m}) is not contained in Q(zeta_{m})")
        if target == self._m:
            return self
        step = target // self._m
        n, parts = _linear(target, ((j * step, p) for j, p in enumerate(self._parts)))
        return CyclotomicSeries._make(n, self._fill(parts))

    def _fill(self, parts):
        """Replace the integer 0 left by :func:`_linear` with a zero series."""
        zero = QSeries() if self._prec is None else _zero_like(self._prec)
        return [zero if isinstance(p, int) else p for p in parts]

    def conjugate(self, k: int) -> CyclotomicSeries:
        """Apply the automorphism ``zeta_m -> zeta_m^k`` to every coefficient."""
        k = int(k)
        if math.gcd(k, self._m) != 1:
            raise ValueError(f"{k} is not prime to the modulus {self._m}")
        _, parts = _linear(self._m, ((j * k, p) for j, p in enumerate(self._parts)))
        return CyclotomicSeries._make(self._m, self._fill(parts))

    def _descend(self, k: int) -> CyclotomicSeries | None:
        pivots, inverse, embedding = _descent(self._m, k)
        parts = []
        for i in range(inverse.nrows()):
            total = QSeries() if self._prec is None else _zero_like(self._prec)
            for col, r in enumerate(pivots):
                c = inverse[i, col]
                if c != 0:
                    total = total + _to_python(c) * self._parts[r]
            parts.append(total)
        for r, original in enumerate(self._parts):
            total = QSeries() if self._prec is None else _zero_like(self._prec)
            for i, p in enumerate(parts):
                c = embedding[r, i]
                if c != 0:
                    total = total + _to_python(c) * p
            if total != original:
                return None
        return CyclotomicSeries._make(k, parts)

    def shrink(self) -> CyclotomicSeries:
        """The same series over the smallest cyclotomic field that contains it.

        Only the known coefficients count: a field that contains them all is
        enough, whatever the unknown ones may be.
        """
        current = self
        while current._m > 1:
            for k in _smaller_moduli(current._m):
                smaller = current._descend(k)
                if smaller is not None:
                    current = smaller
                    break
            else:
                break
        return current

    # -- precision ------------------------------------------------------------

    def O(self, n: int) -> CyclotomicSeries:
        """This series with precision lowered to ``O(q^n)``."""
        return CyclotomicSeries._make(self._m, [p.O(n) for p in self._parts])

    def truncate(self, n: int | None = None) -> CyclotomicSeries:
        """The exact Laurent polynomial of all known terms below ``q^n``."""
        return CyclotomicSeries._make(self._m, [p.truncate(n) for p in self._parts])

    # -- arithmetic -----------------------------------------------------------

    @staticmethod
    def _align(a: CyclotomicSeries, b: CyclotomicSeries):
        if a._m == b._m:
            return a, b
        m = math.lcm(a._m, b._m)
        return a.embed(m), b.embed(m)

    def __neg__(self) -> CyclotomicSeries:
        return CyclotomicSeries._make(self._m, [-p for p in self._parts])

    def __pos__(self) -> CyclotomicSeries:
        return self

    def __add__(self, other):
        other = CyclotomicSeries._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        a, b = CyclotomicSeries._align(self, other)
        return CyclotomicSeries._make(
            a._m, [s + t for s, t in zip(a._parts, b._parts, strict=True)]
        )

    __radd__ = __add__

    def __sub__(self, other):
        other = CyclotomicSeries._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        other = CyclotomicSeries._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        a, b = CyclotomicSeries._align(self, other)
        a_exact_zero = a._prec is None and a.is_zero()
        b_exact_zero = b._prec is None and b.is_zero()
        if a_exact_zero or b_exact_zero:
            return CyclotomicSeries.from_qseries(QSeries(), a._m)
        # The same precision as for QSeries: a*O(q^pb) + b*O(q^pa).
        prec = None
        if a._prec is not None:
            prec = a._prec + b.valuation
        if b._prec is not None:
            prec = _min_prec(prec, b._prec + a.valuation)
        # Products of the parts, collected by the power of zeta.
        products: dict[int, QSeries] = {}
        for i, s in enumerate(a._parts):
            if s.is_zero():
                continue
            for j, t in enumerate(b._parts):
                if t.is_zero():
                    continue
                term = s * t
                products[i + j] = products[i + j] + term if i + j in products else term
        m, parts = _linear(a._m, products.items())
        zero = QSeries() if prec is None else _zero_like(prec)
        parts = [
            zero if isinstance(p, int) else (p if prec is None else p.O(prec))
            for p in parts
        ]
        return CyclotomicSeries._make(m, parts)

    __rmul__ = __mul__

    def _scale(self, c: CyclotomicNumber, shift: int = 0) -> CyclotomicSeries:
        """``c * q^shift * self``, exactly."""
        return CyclotomicSeries._coerce(c) * (self * QSeries([1], shift))

    def inverse(self, prec: int | None = None) -> CyclotomicSeries:
        """The multiplicative inverse; see :meth:`QSeries.inverse` for ``prec``."""
        if self.is_zero():
            raise ZeroDivisionError("series is zero to its known precision")
        if self.is_rational:
            return CyclotomicSeries.from_qseries(self._parts[0].inverse(prec), self._m)
        val = self.valuation
        lead = self[val]
        if self._prec is None:
            if self.degree() == val:
                return CyclotomicSeries._coerce(lead.inverse()) * QSeries([1], -val)
            if prec is None:
                raise ValueError(
                    "an exact series has no finite precision to invert to; "
                    "add a precision first, e.g. 1 / (f + O(q**20))"
                )
            length = int(prec) + val
        else:
            length = self._prec - val
            if prec is not None:
                length = min(length, int(prec) + val)
        if length <= 0:
            return CyclotomicSeries.from_qseries(_zero_like(length - val), self._m)
        # u = self / (lead * q^val) has constant term 1. Newton's step
        # g -> g*(2 - u*g) doubles the number of correct terms of g, which is
        # kept exact so that only u limits the precision.
        unit = self._scale(lead.inverse(), -val)
        g = CyclotomicSeries.from_qseries(QSeries([1]), self._m)
        k = 1
        while k < length:
            k = min(2 * k, length)
            g = (g * (2 - unit.O(k) * g)).truncate(k)
        return g.O(length)._scale(lead.inverse(), -val)

    def __truediv__(self, other):
        other = CyclotomicSeries._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        return self * other.inverse()

    def __rtruediv__(self, other):
        other = CyclotomicSeries._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        return other * self.inverse()

    def __pow__(self, n):
        if not isinstance(n, Integral):
            return NotImplemented
        n = int(n)
        if n < 0:
            return self.inverse() ** (-n)
        result = CyclotomicSeries.from_qseries(QSeries([1]), self._m)
        base = self
        while n:
            if n & 1:
                result = result * base
            n >>= 1
            if n:
                base = base * base
        return result

    # -- operators on q-series --------------------------------------------------

    def dilate(self, k: int) -> CyclotomicSeries:
        """Substitute ``q -> q^k`` for an integer ``k >= 1``."""
        return CyclotomicSeries._make(self._m, [p.dilate(k) for p in self._parts])

    def theta(self) -> CyclotomicSeries:
        """Apply ``q d/dq``."""
        return CyclotomicSeries._make(self._m, [p.theta() for p in self._parts])

    def __call__(self, x) -> complex:
        """Evaluate the known terms numerically at a complex number ``x``."""
        return sum(complex(c) * x**n for n, c in self.terms().items())

    # -- comparison and output ------------------------------------------------

    def __eq__(self, other):
        """Equality up to the smaller of the two precisions."""
        other = CyclotomicSeries._coerce(other)
        if other is NotImplemented:
            return NotImplemented
        a, b = CyclotomicSeries._align(self, other)
        return all(s == t for s, t in zip(a._parts, b._parts, strict=True))

    def __str__(self) -> str:
        parts: list[str] = []
        for n, c in self.terms().items():
            power = "" if n == 0 else "q" if n == 1 else f"q^{n}"
            if c.is_rational:
                value = c.to_rational()
                mag = abs(value)
                negative = value < 0
                body = (
                    str(mag) if not power else power if mag == 1 else f"{mag}*{power}"
                )
            else:
                text = str(c)
                # A single negative term, such as -zeta3, takes the sign outside.
                negative = text.startswith("-") and " " not in text
                if negative:
                    text = text[1:]
                if not power:
                    body = text
                elif " " not in text:
                    body = f"{text}*{power}"
                else:
                    body = f"({text})*{power}"
            if parts:
                parts.append(f" {'-' if negative else '+'} {body}")
            else:
                parts.append(f"-{body}" if negative else body)
        if self._prec is not None:
            order = f"O(q^{self._prec})"
            parts.append(f" + {order}" if parts else order)
        return "".join(parts) or "0"

    __repr__ = __str__

    def to_sympy(self, symbol=None):
        """Convert to a SymPy expression, with an ``O`` term if not exact."""
        x = sympy.Symbol("q") if symbol is None else symbol
        expr = sympy.Add(*[c.to_sympy() * x**n for n, c in self.terms().items()])
        if self._prec is not None:
            expr += sympy.O(x**self._prec)
        return expr


def twist(f: QSeries, root) -> CyclotomicSeries:
    """The series ``sum a(n) * exp(2*pi*i*root*n) * q^n`` for ``f = sum a(n) q^n``.

    ``root`` is a rational number; only its class modulo 1 matters. This is
    ``f(zeta * q)`` for the root of unity ``zeta = exp(2*pi*i*root)``.

    >>> from cue_series.series import q, O
    >>> twist(1 + q + q**2 + q**3 + O(q**4), Fraction(1, 3))
    1 + zeta3*q + (-1 - zeta3)*q^2 + q^3 + O(q^4)
    """
    root = Fraction(root) % 1
    n, k = root.denominator, root.numerator
    if n == 1:
        return CyclotomicSeries.from_qseries(f)
    terms = []
    for r in range(n):
        # The terms of f with exponent r modulo n.
        piece = f.sift(n, r).dilate(n) * QSeries([1], r)
        if f.prec is not None:
            piece = piece.O(f.prec)
        terms.append((k * r, piece))
    m, parts = _linear(n, terms)
    zero = QSeries() if f.prec is None else _zero_like(f.prec)
    return CyclotomicSeries._make(m, [zero if isinstance(p, int) else p for p in parts])
