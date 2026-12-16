"""Algebraic relations between modular functions, by the MultiSamba algorithm.

This follows R. Hemmecke, P. Paule and C.-S. Radu, "An algorithm to compute
algebraic relations between modular functions", RISC Report 25-09 (2025).

A modular function is given here by its expansions at the cusps: a tuple of
:class:`~cue_series.series.QSeries` or
:class:`~cue_series.cyclotomic.CyclotomicSeries`, one for each cusp of the
group, each in the local parameter of its cusp. The functions must be holomorphic on the
upper half plane, the tuple must cover every cusp, and all functions in one
call must list the cusps in the same order. Under those conditions a
combination with a zero at every cusp is identically zero, which is what
turns the computations below into proofs.

For an eta quotient on Gamma_0(N) the tuple is
:meth:`EtaQuotient.cusp_expansions <cue_series.EtaQuotient.cusp_expansions>`.
Sums, products and quotients of functions are taken cusp by cusp.

The series are truncated, so a computation can run out of known terms. It then
raises :class:`PrecisionError` instead of guessing; give more terms and run it
again.
"""

from __future__ import annotations

import math
from collections import deque
from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction

import sympy

from .cyclotomic import CyclotomicNumber, CyclotomicSeries
from .series import QSeries

__all__ = ["PrecisionError", "SambaBasis", "modular_polynomial", "samba"]

Series = tuple[QSeries | CyclotomicSeries, ...]
Coefficient = Fraction | CyclotomicNumber


class PrecisionError(ArithmeticError):
    """The series are known to too few terms to decide the next step."""


@dataclass(frozen=True, eq=False)
class _Element:
    """A nonzero function with its representation in F and the generators."""

    series: Series
    rep: _Poly
    degree: Fraction  # the F-degree, Definition 2.3 of the paper
    index: int  # the F-index (counted from 0)
    lead: Coefficient  # leading coefficient of series[index]


def _as_series(value, name: str) -> Series:
    """A tuple of series from a sequence of series, or from a single one."""
    if isinstance(value, (QSeries, CyclotomicSeries)):
        return (value,)
    if not isinstance(value, Sequence) or isinstance(value, str):
        raise TypeError(
            f"{name} must be a sequence of QSeries, one for each cusp, got {value!r}"
        )
    out = []
    for entry in value:
        if not isinstance(entry, CyclotomicSeries):
            entry = QSeries._coerce(entry)
        if entry is NotImplemented:
            raise TypeError(f"{name} must be a sequence of QSeries, one for each cusp")
        out.append(entry)
    if not out:
        raise ValueError(f"{name} has no expansions")
    return tuple(out)


def _coefficient(c) -> Coefficient:
    """A coefficient as a ``Fraction``, or a ``CyclotomicNumber`` if irrational."""
    if isinstance(c, CyclotomicNumber):
        return Fraction(c.to_rational()) if c.is_rational else c
    return Fraction(c)


def _lead(series) -> Coefficient:
    """The leading coefficient of a nonzero series."""
    return _coefficient(series[series.valuation])


class _Poly:
    """A polynomial with rational or cyclotomic coefficients.

    Stored as ``{exponents: coefficient}`` with the exponents a tuple, one for
    each variable, and no zero coefficients.
    """

    __slots__ = ("terms", "size")

    def __init__(self, terms: dict, size: int) -> None:
        self.terms = terms
        self.size = size

    @classmethod
    def monomial(cls, c, exponents: tuple[int, ...]) -> _Poly:
        c = _coefficient(c)
        return cls({exponents: c} if c else {}, len(exponents))

    def _combine(self, other: _Poly, sign: int) -> _Poly:
        terms = dict(self.terms)
        for e, c in other.terms.items():
            total = _coefficient(terms.get(e, 0) + sign * c)
            if total:
                terms[e] = total
            else:
                terms.pop(e, None)
        return _Poly(terms, self.size)

    def __add__(self, other: _Poly) -> _Poly:
        return self._combine(other, 1)

    def __sub__(self, other: _Poly) -> _Poly:
        return self._combine(other, -1)

    def __mul__(self, other: _Poly) -> _Poly:
        terms: dict = {}
        for e, c in self.terms.items():
            for f, d in other.terms.items():
                key = tuple(a + b for a, b in zip(e, f, strict=True))
                terms[key] = terms.get(key, 0) + c * d
        terms = {e: _coefficient(c) for e, c in terms.items()}
        return _Poly({e: c for e, c in terms.items() if c}, self.size)


def _times(a: Series, b: Series) -> Series:
    """The product of two functions: cusp by cusp."""
    return tuple(s * t for s, t in zip(a, b, strict=True))


class _Basis:
    """Basis elements, grouped by the equivalence class of Definition 3.8.

    Two elements are equivalent when they have the same F-index and their
    F-degrees differ by an integer.
    """

    def __init__(self) -> None:
        self._classes: dict[tuple[int, Fraction], list[_Element]] = {}

    def __iter__(self):
        for members in self._classes.values():
            yield from members

    def add(self, element: _Element) -> None:
        key = (element.index, element.degree % 1)
        self._classes.setdefault(key, []).append(element)

    def replace(self, element: _Element) -> list[_Element]:
        """Put ``element`` in place of its whole class; return the old members."""
        key = (element.index, element.degree % 1)
        old = self._classes.get(key, [])
        self._classes[key] = [element]
        return old

    def reducer(self, degree: Fraction, index: int) -> _Element | None:
        """An element that reduces a function of this F-degree and F-index."""
        best = None
        for b in self._classes.get((index, degree % 1), ()):
            if b.degree <= degree and (best is None or b.degree > best.degree):
                best = b
        return best


class _Reduction:
    """Reduction of tuples of series with respect to a fixed ``F``."""

    def __init__(self, F, count: int, symbols) -> None:
        self.F = _as_series(F, "F")
        self.size = len(self.F)
        self.orders = []
        self.leads = []
        for i, f in enumerate(self.F):
            if f.is_zero() or f.valuation >= 0:
                raise ValueError(
                    "F needs a pole at every cusp, but its expansion number "
                    f"{i} has none"
                )
            self.orders.append(f.valuation)
            self.leads.append(_lead(f))
        self._powers = [tuple(QSeries([1]) for _ in self.F), self.F]

        if symbols is None:
            names = ["y"] if count == 1 else [f"y{i + 1}" for i in range(count)]
            symbols = [sympy.Symbol(name) for name in ["x", *names]]
        elif isinstance(symbols, sympy.Basic):
            symbols = [symbols]
        self.symbols = tuple(symbols)
        if len(self.symbols) != count + 1:
            raise ValueError(
                f"expected {count + 1} symbols, one for F and one for each "
                f"other function, got {len(self.symbols)}"
            )
        self.nvars = count + 1
        self.one = self.element(self._powers[0], self.monomial(1))

    def monomial(self, c, variable: int | None = None, power: int = 1) -> _Poly:
        """``c * v^power`` for the variable number ``variable`` (0 is F)."""
        exponents = [0] * self.nvars
        if variable is not None:
            exponents[variable] = power
        return _Poly.monomial(c, tuple(exponents))

    def check(self, value, name: str) -> Series:
        series = _as_series(value, name)
        if len(series) != self.size:
            raise ValueError(
                f"{name} has {len(series)} expansions but F has {self.size}; "
                "each function needs one expansion for each cusp"
            )
        return series

    def power(self, k: int) -> Series:
        while len(self._powers) <= k:
            self._powers.append(_times(self._powers[-1], self.F))
        return self._powers[k]

    def grade(self, series: Series) -> tuple[Fraction, int] | None:
        """The F-degree and F-index of ``series``, or ``None`` if it is zero.

        A function is zero exactly when it has a zero at every cusp.
        """
        known = (-math.inf, -1)  # from the expansions with a known leading term
        bound = (-math.inf, -1)  # what the other expansions could still reach
        for i, (f, g) in enumerate(zip(self.orders, series, strict=True)):
            if not g.is_zero():
                known = max(known, (Fraction(g.valuation, f), i))
            elif g.prec is not None:
                bound = max(bound, (Fraction(g.prec, f), i))
        if max(known[0], bound[0]) < 0:
            if known[1] >= 0:
                raise ValueError(
                    "a nonzero combination of the functions has a zero at every "
                    "cusp, so these are not expansions of modular functions at "
                    "all cusps of one group"
                )
            return None
        if bound > known:
            i = bound[1]
            raise PrecisionError(
                f"expansion number {i} is only known up to O(q^{series[i].prec}), "
                "which is too few terms to continue; give more terms of the series"
            )
        if known[0] == 0 and known[1] != self.size - 1:
            raise ValueError(
                "a nonconstant combination of the functions has no pole at any "
                "cusp, so these are not expansions of modular functions at all "
                "cusps of one group"
            )
        return known

    def element(self, series: Series, rep: _Poly) -> _Element:
        degree, index = self.grade(series)
        return _Element(series, rep, degree, index, _lead(series[index]))

    def reduce(self, series: Series, basis: _Basis):
        """Reduce by ``F`` and ``basis`` until no step of Lemma 3.6 applies.

        Returns ``(remainder, steps)`` where ``remainder`` is ``None`` if the
        reduction reached zero, and ``steps`` lists ``(a, k, b)`` with::

            series = sum(a * F^k * b) + remainder
        """
        steps = []
        while True:
            grade = self.grade(series)
            if grade is None:
                return None, steps
            degree, index = grade
            b = basis.reducer(degree, index)
            if b is None:
                return series, steps
            k = int(degree - b.degree)
            a = _coefficient(_lead(series[index]) / (self.leads[index] ** k * b.lead))
            multiple = b.series
            if k:
                multiple = _times(self.power(k), multiple)
            series = tuple(z - a * m for z, m in zip(series, multiple, strict=True))
            steps.append((a, k, b))

    def reduced_element(self, series: Series, rep: _Poly, basis: _Basis):
        """Reduce a function together with its representation.

        Returns ``(element, rep)``; ``element`` is ``None`` if the function
        reduces to zero, and then ``rep`` is a polynomial that vanishes at the
        functions.
        """
        remainder, steps = self.reduce(series, basis)
        for a, k, b in steps:
            rep = rep - self.monomial(a, 0, k) * b.rep
        if remainder is None:
            return None, rep
        return self.element(remainder, rep), rep

    def to_sympy(self, poly: _Poly, symbols=None) -> sympy.Expr:
        symbols = self.symbols if symbols is None else symbols
        terms = []
        for exponents, c in poly.terms.items():
            if isinstance(c, CyclotomicNumber):
                value = c.shrink().to_sympy()
            else:
                value = sympy.Rational(c.numerator, c.denominator)
            terms.append(
                value
                * sympy.Mul(*[s**e for s, e in zip(symbols, exponents, strict=True)])
            )
        return sympy.Add(*terms)


def _power_basis(reduction: _Reduction, G: Series):
    """The elements ``b_0 = 1, b_1, ...`` and the polynomial that ends them.

    ``b_m`` is the reduction of ``G * b_(m-1)`` by ``F`` and the earlier
    elements. The representation of the first product that reduces to zero is
    a polynomial ``p`` with ``p(F, G) = 0``.
    """
    y = reduction.monomial(1, 1)
    basis = _Basis()
    basis.add(reduction.one)
    elements = [reduction.one]
    while True:
        last = elements[-1]
        product = _times(G, last.series)
        element, rep = reduction.reduced_element(product, y * last.rep, basis)
        if element is None:
            return elements, rep
        basis.add(element)
        elements.append(element)


def modular_polynomial(F, G, symbols=None) -> sympy.Expr:
    """A polynomial ``p(x, y)``, monic in ``y``, with ``p(F, G) = 0``.

    ``F`` and ``G`` are modular functions for the same group, each given as a
    sequence of its expansions at the cusps (see the module documentation),
    and ``F`` must have a pole at every cusp. The result is a SymPy expression
    in ``symbols``, by default ``x`` for ``F`` and ``y`` for ``G``.

    The relation is proved, not just checked to some order: the algorithm ends
    when ``p(F, G)`` has a zero at every cusp. The polynomial is not guaranteed
    to have the least possible degree in ``y``; the one that does divides it.

    On Gamma_0(2), with cusps infinity and 0, take the Klein invariant ``j``
    and ``t = (eta(tau) / eta(2*tau))^24``:

    >>> from cue_series import eta_quotient
    >>> from cue_series.series import q
    >>> t = q**-1 * eta_quotient({1: 24, 2: -24}, prec=20)
    >>> j = (t + 256) ** 3 / t**2
    >>> F = (j, j.dilate(2))
    >>> G = (t, 4096 * q * eta_quotient({1: -24, 2: 24}, prec=20))
    >>> p = modular_polynomial(F, G)
    >>> sympy.collect(p, sympy.Symbol("y"))
    y**3 + y**2*(768 - x) + 196608*y + 16777216

    This is the method called ``modularPolynomial`` in the paper.
    """
    reduction = _Reduction(F, 1, symbols)
    G = reduction.check(G, "G")
    _, rep = _power_basis(reduction, G)
    return reduction.to_sympy(rep)


class SambaBasis:
    """A module basis of the algebra ``C[F, G_1, ..., G_r]`` over ``C[F]``.

    Made by :func:`samba`. Every element of the algebra is a combination of
    the basis elements with coefficients that are polynomials in ``F``, and
    :meth:`reduce` finds that combination.
    """

    def __init__(self, reduction: _Reduction, basis: _Basis) -> None:
        self._reduction = reduction
        self._basis = basis
        self._elements = sorted(basis, key=lambda b: (b.degree, b.index))

    @property
    def symbols(self) -> tuple[sympy.Symbol, ...]:
        """The symbol for ``F``, then one for each generator."""
        return self._reduction.symbols

    @property
    def elements(self) -> tuple[Series, ...]:
        """The basis elements as tuples of expansions; the first is 1."""
        return tuple(b.series for b in self._elements)

    @property
    def polynomials(self) -> tuple[sympy.Expr, ...]:
        """Each basis element as a polynomial in ``F`` and the generators."""
        return tuple(self._reduction.to_sympy(b.rep) for b in self._elements)

    def __len__(self) -> int:
        return len(self._elements)

    def __repr__(self) -> str:
        return f"SambaBasis({list(self.polynomials)})"

    def reduce(self, H) -> tuple[Series | None, tuple[sympy.Expr, ...]]:
        """Reduce the modular function ``H`` by ``F`` and the basis.

        Returns ``(remainder, coefficients)`` with::

            H = sum(c(F) * b for c, b in zip(coefficients, elements)) + remainder

        where each coefficient is a polynomial in the symbol for ``F``. The
        remainder is ``None`` exactly when ``H`` lies in the algebra.
        """
        reduction = self._reduction
        remainder, steps = reduction.reduce(reduction.check(H, "H"), self._basis)
        totals = {id(b): reduction.monomial(0) for b in self._elements}
        for a, k, b in steps:
            totals[id(b)] += reduction.monomial(a, 0, k)
        coefficients = tuple(reduction.to_sympy(totals[id(b)]) for b in self._elements)
        return remainder, coefficients

    def express(self, H) -> sympy.Expr | None:
        """``H`` as a polynomial in ``F`` and the generators, if it is one.

        Returns ``None`` when ``H`` is not in the algebra.
        """
        reduction = self._reduction
        remainder, steps = reduction.reduce(reduction.check(H, "H"), self._basis)
        if remainder is not None:
            return None
        rep = reduction.monomial(0)
        for a, k, b in steps:
            rep += reduction.monomial(a, 0, k) * b.rep
        return reduction.to_sympy(rep)


def samba(F, *generators, symbols=None) -> SambaBasis:
    """A basis of ``C[F, G_1, ..., G_r]`` as a module over ``C[F]``.

    ``F`` and the generators ``G_1, ..., G_r`` are modular functions for the
    same group, each given as a sequence of its expansions at the cusps (see
    the module documentation), and ``F`` must have a pole at every cusp. The
    default symbols are ``x`` for ``F`` and ``y`` for a single generator, or
    ``y1, ..., yr`` for several.

    With the functions of the example in :func:`modular_polynomial`:

    >>> from cue_series import eta_quotient
    >>> from cue_series.series import q
    >>> t = q**-1 * eta_quotient({1: 24, 2: -24}, prec=20)
    >>> j = (t + 256) ** 3 / t**2
    >>> F = (j, j.dilate(2))
    >>> G = (t, 4096 * q * eta_quotient({1: -24, 2: 24}, prec=20))
    >>> basis = samba(F, G)
    >>> basis.polynomials
    (1, -x*y + y**2 + 768*y, y)

    The inverse of ``t`` has its only pole at the cusp 0, and it is a
    polynomial in ``j`` and ``t``:

    >>> basis.express((1 / G[0], 1 / G[1]))
    x*y/16777216 - y**2/16777216 - 3*y/65536 - 3/256

    This is the simplified form of MultiSamba described in the paper: start
    from 1 and the generators, reduce products of basis elements, and let each
    nonzero remainder take the place of the equivalent basis element, until
    every product reduces to zero. An element that loses its place is reduced
    again, so that it stays in the module.
    """
    reduction = _Reduction(F, len(generators), symbols)
    basis = _Basis()
    basis.add(reduction.one)

    # The queue holds what is still to be reduced, each entry as the factors
    # of a product: a single function, or two basis elements, which are
    # multiplied only when their turn comes. A factor is (series, polynomial).
    queue: deque[list[tuple[Series, _Poly]]] = deque()
    for i, G in enumerate(generators):
        name = "the generator" if len(generators) == 1 else f"generator {i + 1}"
        queue.append([(reduction.check(G, name), reduction.monomial(1, i + 1))])

    while queue:
        (series, rep), *others = queue.popleft()
        for other_series, other_rep in others:
            series = _times(series, other_series)
            rep = rep * other_rep
        element, rep = reduction.reduced_element(series, rep, basis)
        if element is None:
            continue
        new = (element.series, element.rep)
        queue.extend([(old.series, old.rep)] for old in basis.replace(element))
        queue.extend([new, (b.series, b.rep)] for b in basis if b is not reduction.one)
    return SambaBasis(reduction, basis)
