"""Eta quotients as symbolic objects, and proofs of identities between them."""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from fractions import Fraction
from numbers import Integral, Rational

import sympy

from .cyclotomic import CyclotomicSeries, sqrt_rational, twist, zeta
from .gamma0 import (
    _check_level,
    _cusp_chart,
    _cusp_denominator,
    _cusp_fraction,
    _eta_step,
    gamma0_cusp_width,
    gamma0_cusps,
    gamma0_index,
)
from .products import eta_quotient
from .series import QSeries
from .symbolic import q, qpochhammer

__all__ = [
    "EtaQuotient",
    "EtaIdentityResult",
    "prove_eta_identity",
    "u_operator_order_bound",
    "prove_U_identity",
]


def _jacobi(a: int, n: int) -> int:
    """The Jacobi symbol ``(a / n)`` for odd positive ``n``."""
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def _eta_multiplier(matrix: tuple[int, int, int, int]) -> Fraction:
    """The multiplier of eta under a matrix of SL_2(Z), as a phase.

    For ``matrix = (a, b, c, d)`` with ``c > 0``, or the identity up to a
    translation, this is the fraction ``P`` in::

        eta((a*tau + b) / (c*tau + d)) = exp(2*pi*i*P) * (c*tau + d)^(1/2) * eta(tau)

    with the principal branch of the square root (Knopp's formula).
    """
    a, b, c, d = matrix
    if c == 0:
        return Fraction(b, 24) % 1
    if c % 2:
        sign = _jacobi(d, c)
        twelfths = (a + d) * c - b * d * (c * c - 1) - 3 * c
    else:
        sign = _jacobi(c, abs(d))
        twelfths = (a + d) * c - b * d * (c * c - 1) + 3 * d - 3 - 3 * c * d
    return (Fraction(twelfths, 24) + (Fraction(1, 2) if sign < 0 else 0)) % 1


class EtaQuotient:
    """The eta quotient ``prod_d eta(d*tau)^(r_d)``, from ``{d: r_d}``.

    Here ``eta(tau) = q^(1/24) * (q; q)_oo`` with ``q = exp(2*pi*i*tau)``.

    >>> theta3 = EtaQuotient({1: -2, 2: 5, 4: -2})
    >>> theta3
    EtaQuotient({1: -2, 2: 5, 4: -2})
    >>> print(theta3)
    eta(2*tau)^5 / (eta(tau)^2 * eta(4*tau)^2)
    >>> theta3.weight
    Fraction(1, 2)
    >>> theta3.order_at_cusp(Fraction(1, 2))
    Fraction(1, 4)

    Products, quotients and integer powers of eta quotients are eta quotients.
    Any other arithmetic, such as a sum or a multiple, gives a SymPy expression
    in q. Both can be passed to :func:`cue_series.series`.
    """

    __slots__ = ("_exponents",)

    def __init__(self, exponents: Mapping[int, int] | None = None):
        cleaned: dict[int, int] = {}
        for d, r in dict(exponents or {}).items():
            if not isinstance(d, Integral) or d < 1:
                raise ValueError(f"eta(d*tau) needs a positive integer d, got {d!r}")
            if not isinstance(r, Integral):
                raise ValueError(f"exponents must be integers, got {r!r}")
            if r:
                cleaned[int(d)] = int(r)
        self._exponents = dict(sorted(cleaned.items()))

    @property
    def exponents(self) -> dict[int, int]:
        """The nonzero exponents ``{d: r_d}``, sorted by d."""
        return dict(self._exponents)

    @property
    def weight(self) -> Fraction:
        """The weight, half the sum of the exponents."""
        return Fraction(sum(self._exponents.values()), 2)

    def order_at_cusp(self, cusp, level: int | None = None) -> Fraction:
        """The order of vanishing at the cusp ``a/c``.

        ``cusp`` is an integer, a ``Fraction``, a pair ``(a, c)``, or
        ``math.inf`` (also ``sympy.oo`` or ``(1, 0)``) for the cusp at infinity.

        Without ``level`` this is the invariant order, which does not depend
        on a group: the sum over d of ``gcd(c, d)^2 * r_d / (24 * d)``. At
        infinity it is the exponent of the leading power of q.

        With ``level=N`` it is the order in the local uniformizer of
        Gamma_0(N) (Ligozat's formula): the invariant order times the width
        ``N / gcd(c^2, N)`` of the cusp. N must be a multiple of every d.

        >>> f = EtaQuotient({1: 2, 11: 2})
        >>> f.order_at_cusp(0), f.order_at_cusp(0, level=11)
        (Fraction(1, 11), Fraction(1, 1))
        >>> f.order_at_cusp(math.inf)
        Fraction(1, 1)
        """
        c = _cusp_denominator(cusp)
        order = sum(
            (Fraction(math.gcd(c, d) ** 2 * r, 24 * d))
            for d, r in self._exponents.items()
        )
        order = Fraction(order)
        if level is None:
            return order
        level = _check_level(level)
        if any(level % d for d in self._exponents):
            raise ValueError(
                f"level {level} is not a multiple of every d in {self._exponents}"
            )
        return gamma0_cusp_width(cusp, level) * order

    # -- expansions at cusps --------------------------------------------------

    def _local_data(self, cusp, level: int):
        """The quotient near a cusp, as products with roots of unity.

        Returns ``(square, phase, order, factors)``. With ``(a, b, c, d)`` the
        map of :func:`~cue_series.gamma0_cusp_map`, ``k`` the weight and ``x``
        the local parameter ``exp(2*pi*i*tau / w)`` of a cusp of width w::

            f((a*tau + b) / (c*tau + d)) / (c*tau + d)^k
                = sqrt(square) * exp(2*pi*i*phase) * x^order
                  * prod over (step, root) of P(exp(2*pi*i*root) * x^step)^r

        where ``P(z) = prod_n (1 - z^n)`` and ``factors`` maps ``(step, root)``
        to the exponent r.
        """
        level = _check_level(level)
        if any(level % d for d in self._exponents):
            raise ValueError(
                f"level {level} is not a multiple of every d in {self._exponents}"
            )
        matrix, shift, _ = _cusp_chart(cusp, level)
        width = gamma0_cusp_width(cusp, level)
        square, phase, order = Fraction(1), Fraction(0), Fraction(0)
        factors: dict[tuple[int, Fraction], int] = {}
        for d, r in self._exponents.items():
            # eta(d * matrix(tau + shift/2)) is a multiple of
            # eta((g*tau + B + g*shift/2) / D): x^(step/24) times the product
            # over 1 - (root * x^step)^n, with root = exp(2*pi*i*(2B + g*shift)/(2D)).
            g, D, B, mover = _eta_step(matrix, d)
            step = g * g * width // d
            square *= Fraction(D) ** (-r)
            phase += r * (_eta_multiplier(mover) + Fraction(2 * B + g * shift, 48 * D))
            order += Fraction(r * step, 24)
            key = (step, Fraction(2 * B + g * shift, 2 * D) % 1)
            factors[key] = factors.get(key, 0) + r
        factors = {key: r for key, r in factors.items() if r}
        return square, phase % 1, order, factors

    def _at_cusp(self, cusp, level: int) -> tuple[Fraction, Fraction, EtaQuotient]:
        """``(square, phase, quotient)`` for :meth:`at_cusp`.

        The constant there is ``sqrt(square) * exp(2*pi*i*phase)``.
        """
        square, phase, _, factors = self._local_data(cusp, level)
        exponents: dict[int, int] = {}
        for (step, root), r in factors.items():
            if root == 0:
                parts = {step: r}
            elif root == Fraction(1, 2):
                # prod (1 - (-x)^n) = E(x^2)^3 / (E(x) * E(x^4)), E = prod (1 - x^n)
                parts = {2 * step: 3 * r, step: -r, 4 * step: -r}
            else:
                raise ValueError(
                    f"at the cusp {cusp} of Gamma_0({level}) the expansion is not "
                    "an eta quotient: its products have roots of unity of order "
                    f"{root.denominator}; expansion_at_cusp gives the series"
                )
            for k, power in parts.items():
                exponents[k] = exponents.get(k, 0) + power
        return square, phase, EtaQuotient(exponents)

    def at_cusp(self, cusp, level: int) -> tuple[sympy.Expr, EtaQuotient]:
        """This eta quotient near a cusp of Gamma_0(N), as another eta quotient.

        Returns ``(constant, g)`` such that, with ``(a, b, c, d)`` the map
        :func:`~cue_series.gamma0_cusp_map` of the cusp, ``k`` the weight and
        ``w`` the width of the cusp::

            f((a*tau + b) / (c*tau + d)) = constant * (c*tau + d)^k * g(tau / w)

        So the expansion at the cusp, in the local parameter
        ``exp(2*pi*i*tau / w)``, is the constant times the q-expansion of ``g``.
        N must be a multiple of every d.

        >>> t = EtaQuotient({1: 24, 2: -24})
        >>> t.at_cusp(0, 2)
        (4096, EtaQuotient({1: -24, 2: 24}))
        >>> EtaQuotient({1: 1}).at_cusp(0, 1)
        (exp(-I*pi/4), EtaQuotient({1: 1}))

        This works at the cusps ``a/c`` with ``gcd(c, N/c)`` equal to 1 or 2.
        At the others the products have roots of unity other than -1, so the
        result is not an eta quotient: the method raises ``ValueError``, and
        :meth:`expansion_at_cusp` gives the series.
        """
        square, phase, quotient = self._at_cusp(cusp, level)
        modulus = sympy.sqrt(sympy.Rational(square.numerator, square.denominator))
        angle = 2 * sympy.Rational(phase.numerator, phase.denominator)
        return modulus * sympy.exp(sympy.pi * sympy.I * angle), quotient

    def expansion_at_cusp(
        self, cusp, level: int, *, prec: int
    ) -> QSeries | CyclotomicSeries:
        """The expansion at a cusp of Gamma_0(N), up to ``O(q^prec)``.

        The series is in the local parameter ``exp(2*pi*i*tau / w)`` of the
        cusp, for the map of :func:`~cue_series.gamma0_cusp_map`; see
        :meth:`at_cusp` for what exactly is expanded.

        >>> t = EtaQuotient({1: 24, 2: -24})
        >>> t.expansion_at_cusp(0, 2, prec=4)
        4096*q + 98304*q^2 + 1228800*q^3 + O(q^4)
        >>> t.expansion_at_cusp(math.inf, 2, prec=2)
        q^-1 - 24 + 276*q + O(q^2)

        The result is a :class:`~cue_series.series.QSeries` when its
        coefficients are rational. Otherwise it is a
        :class:`~cue_series.cyclotomic.CyclotomicSeries` over the smallest
        cyclotomic field that contains the coefficients it knows:

        >>> h = EtaQuotient({1: 3, 9: -3})
        >>> h.expansion_at_cusp(Fraction(1, 3), 9, prec=3)
        -6 - 3*zeta3 + 27*q + 81*zeta3*q^2 + O(q^3)

        The powers of the local parameter must be integers, as they are for a
        modular form on Gamma_0(N); otherwise the method raises ``ValueError``.
        """
        square, phase, order, factors = self._local_data(cusp, level)
        if order.denominator != 1:
            raise ValueError(
                f"at the cusp {cusp} the expansion starts with the power {order} "
                "of the local parameter, which is not an integer; at_cusp gives "
                "the exact form where it applies"
            )
        order, prec = int(order), int(prec)
        if prec <= order:
            return QSeries((), 0, prec)
        relative = prec - order
        if all(root in (0, Fraction(1, 2)) for _, root in factors):
            _, _, quotient = self._at_cusp(cusp, level)
            product = eta_quotient(quotient._exponents, prec=relative)
        else:
            product = QSeries([1], 0, relative)
            for (step, root), r in factors.items():
                terms = -(-relative // step)
                twisted = twist(eta_quotient({1: r}, prec=terms), root)
                product = product * twisted.dilate(step)
        constant = sqrt_rational(square) * zeta(phase.denominator, phase.numerator)
        if constant.is_rational and isinstance(product, QSeries):
            return product * QSeries([constant.to_rational()], order)
        series = (product * QSeries([1], order) * constant).O(prec).shrink()
        return series.to_qseries() if series.is_rational else series

    def cusp_expansions(
        self, level: int, *, prec: int
    ) -> tuple[QSeries | CyclotomicSeries, ...]:
        """The expansions at all cusps of Gamma_0(N), each up to ``O(q^prec)``.

        The cusps are in the order of :func:`~cue_series.gamma0_cusps`, from 0
        to infinity. This is the form in which
        :func:`~cue_series.modular_polynomial` and :func:`~cue_series.samba`
        take a modular function.

        >>> t = EtaQuotient({1: 24, 2: -24})
        >>> t.cusp_expansions(2, prec=2)
        (4096*q + O(q^2), q^-1 - 24 + 276*q + O(q^2))
        """
        return tuple(
            self.expansion_at_cusp(cusp, level, prec=prec)
            for cusp in gamma0_cusps(level)
        )

    # -- modularity -----------------------------------------------------------

    def is_modular(self, level: int) -> bool:
        """Whether Newman's conditions hold on Gamma_0(N).

        The conditions are: the weight k is an integer, N is a multiple of
        every d, and both ``sum(d * r_d)`` and ``sum((N/d) * r_d)`` are
        divisible by 24. Then the eta quotient is a weakly holomorphic modular
        form of weight k on Gamma_0(N) with the character :meth:`character`.

        The conditions are sufficient, not necessary: ``False`` means only
        that this criterion does not apply.

        >>> f = EtaQuotient({1: 8, 2: -4})
        >>> f.is_modular(2), f.is_modular(4)
        (False, True)
        """
        level = _check_level(level)
        exponents = self._exponents
        return (
            self.weight.denominator == 1
            and all(level % d == 0 for d in exponents)
            and sum(d * r for d, r in exponents.items()) % 24 == 0
            and sum(level // d * r for d, r in exponents.items()) % 24 == 0
        )

    def minimal_level(self) -> int | None:
        """The least N for which :meth:`is_modular` holds, or ``None``.

        Every multiple of it also works.

        >>> EtaQuotient({1: 1, 23: 1}).minimal_level()
        23
        >>> EtaQuotient({1: 2}).minimal_level() is None
        True
        """
        return _minimal_level([self])

    def character(self) -> int:
        """The squarefree D whose Kronecker symbol ``(D / .)`` is the character.

        For an eta quotient of integer weight k meeting Newman's conditions,
        the character is ``(D / d)`` with ``D = (-1)^k * prod(d^(r_d))``, here
        reduced to its squarefree part. ``1`` is the trivial character.

        >>> EtaQuotient({1: 1, 23: 1}).character()
        -23
        >>> EtaQuotient({1: 2, 11: 2}).character()
        1
        """
        if self.weight.denominator != 1:
            raise ValueError("the character is defined here for integer weight only")
        parity: dict[int, int] = {}
        for d, r in self._exponents.items():
            for prime, power in sympy.factorint(d).items():
                parity[prime] = (parity.get(prime, 0) + power * r) % 2
        squarefree = math.prod(prime for prime, odd in parity.items() if odd)
        return -squarefree if self.weight % 2 else squarefree

    # -- algebra ------------------------------------------------------------

    def _combine(self, other: EtaQuotient, sign: int) -> EtaQuotient:
        exponents = dict(self._exponents)
        for d, r in other._exponents.items():
            exponents[d] = exponents.get(d, 0) + sign * r
        return EtaQuotient(exponents)

    def __mul__(self, other):
        if isinstance(other, EtaQuotient):
            return self._combine(other, 1)
        return self.to_sympy() * other

    def __rmul__(self, other):
        return other * self.to_sympy()

    def __truediv__(self, other):
        if isinstance(other, EtaQuotient):
            return self._combine(other, -1)
        return self.to_sympy() / other

    def __rtruediv__(self, other):
        return other / self.to_sympy()

    # Sums of eta quotients are not eta quotients: they become SymPy
    # expressions in q.

    def __add__(self, other):
        return self.to_sympy() + other

    def __radd__(self, other):
        return other + self.to_sympy()

    def __sub__(self, other):
        return self.to_sympy() - other

    def __rsub__(self, other):
        return other - self.to_sympy()

    def __neg__(self):
        return -self.to_sympy()

    def __pow__(self, n):
        if not isinstance(n, Integral):
            return NotImplemented
        return EtaQuotient({d: r * int(n) for d, r in self._exponents.items()})

    def __eq__(self, other):
        if not isinstance(other, EtaQuotient):
            return NotImplemented
        return self._exponents == other._exponents

    def __hash__(self):
        return hash(tuple(self._exponents.items()))

    # -- output and conversion ------------------------------------------------

    def __repr__(self) -> str:
        return f"EtaQuotient({self._exponents})"

    def __str__(self) -> str:
        def factors(sign: int) -> list[str]:
            out = []
            for d, r in self._exponents.items():
                if r * sign > 0:
                    name = "eta(tau)" if d == 1 else f"eta({d}*tau)"
                    out.append(name if abs(r) == 1 else f"{name}^{abs(r)}")
            return out

        top, bottom = factors(1), factors(-1)
        numerator = " * ".join(top) or "1"
        if not bottom:
            return numerator
        denominator = " * ".join(bottom)
        if len(bottom) > 1:
            denominator = f"({denominator})"
        return f"{numerator} / {denominator}"

    def to_sympy(self):
        """The q-expansion as a SymPy expression in q-Pochhammer symbols.

        >>> EtaQuotient({1: 1, 2: -1}).to_sympy()
        qpochhammer(q, q, oo)/(q**(1/24)*qpochhammer(q**2, q**2, oo))
        """
        leading = self.order_at_cusp(math.inf)
        expr = q ** sympy.Rational(leading.numerator, leading.denominator)
        for d, r in self._exponents.items():
            expr *= qpochhammer(q**d, q**d) ** r
        return expr

    # SymPy calls this to convert, so eta quotients work inside expressions.
    _sympy_ = to_sympy


def _minimal_level(quotients: Iterable[EtaQuotient]) -> int | None:
    """The least level at which Newman's conditions hold for every quotient."""
    quotients = list(quotients)
    base = math.lcm(*(d for f in quotients for d in f._exponents))
    multiplier = 1
    for f in quotients:
        exponents = f._exponents
        if f.weight.denominator != 1:
            return None
        if sum(d * r for d, r in exponents.items()) % 24:
            return None
        total = sum(base // d * r for d, r in exponents.items())
        multiplier = math.lcm(multiplier, 24 // math.gcd(24, total))
    return base * multiplier


def _meets_newman(quotients: Iterable[EtaQuotient], level: int | None) -> bool:
    """Whether Newman's conditions hold at ``level``, or at some level if None."""
    if level is None:
        return _minimal_level(quotients) is not None
    return all(f.is_modular(level) for f in quotients)


def _find_multiplier(
    quotients: Iterable[EtaQuotient], level: int | None
) -> EtaQuotient | None:
    """An eta quotient h for which every f*h meets Newman's conditions.

    The search is over ``eta(d1*tau)^a * eta(d2*tau)^b`` with exponents between
    -11 and 12. With ``level`` given, d1 and d2 divide it and the products must
    be modular there. Otherwise the products get the least possible common
    level, and among those h the fewest factors and smallest exponents.

    Returns ``None`` if no such h exists in the search space. The quotients
    must share one weight and one value of ``sum(d * r_d)`` modulo 24.
    """
    quotients = list(quotients)
    first = quotients[0]._exponents
    # f*h has integer weight and an integral power of q exactly when
    # sum(s_d) = parity (mod 2) and sum(d * s_d) = residue (mod 24).
    parity = sum(first.values()) % 2
    residue = -sum(d * r for d, r in first.items()) % 24

    if level is None:
        modulus = math.lcm(2, *(d for f in quotients for d in f._exponents))
    else:
        modulus = level
    divisors = [d for d in range(1, modulus + 1) if modulus % d == 0]
    supports = [(d, None) for d in divisors]
    supports += [(d1, d2) for d1 in divisors for d2 in divisors if d1 < d2]

    best = None
    for d1, d2 in supports:
        for a in range(-11, 13):
            for b in range(-11, 13) if d2 else (0,):
                if a == 0 or (d2 and b == 0):
                    continue
                if (a + b) % 2 != parity:
                    continue
                if (d1 * a + (d2 or 0) * b) % 24 != residue:
                    continue
                h = EtaQuotient({d1: a} if d2 is None else {d1: a, d2: b})
                products = [f * h for f in quotients]
                if level is None:
                    found = _minimal_level(products)
                elif all(f.is_modular(level) for f in products):
                    found = level
                else:
                    continue
                # Prefer a low level, then few factors, then small exponents.
                key = (found, d2 is not None, abs(a) + abs(b), d1, d2 or 0, -a, -b)
                if best is None or key < best[0]:
                    best = (key, h)
    return None if best is None else best[1]


@dataclass(frozen=True)
class EtaIdentityResult:
    """The outcome of :func:`prove_eta_identity`, with the data of the proof.

    ``holds`` is decisive either way: ``True`` is a proof that the combination
    is identically zero, ``False`` means a nonzero coefficient was found.

    Every field after ``multiplier`` describes the identity after each term
    has been multiplied by it.
    """

    #: Whether the linear combination is identically zero.
    holds: bool
    #: The eta quotient every term was multiplied by; ``EtaQuotient()`` if none.
    multiplier: EtaQuotient
    #: The level N of the group Gamma_0(N) used.
    level: int
    #: The common weight of the terms.
    weight: int
    #: The common character, as in :meth:`EtaQuotient.character`.
    character: int
    #: For each cusp, a lower bound for the order of the combination there, in
    #: the local uniformizer of Gamma_0(N): the least order among the terms.
    cusp_orders: dict
    #: A nonzero combination vanishes to order at most this at infinity.
    bound: Fraction
    #: The exponent of the first nonzero coefficient, or ``None`` if every
    #: coefficient through ``q^floor(bound)`` is zero.
    order: int | None

    def __bool__(self) -> bool:
        return self.holds


def prove_eta_identity(
    terms: Iterable[tuple[object, EtaQuotient]],
    level: int | None = None,
    multiplier: EtaQuotient | str | None = "auto",
) -> EtaIdentityResult:
    """Decide whether a linear combination of eta quotients is zero.

    ``terms`` is a list of ``(coefficient, eta_quotient)`` pairs with rational
    coefficients, standing for their sum. ``level`` defaults to the least N at
    which Newman's conditions hold for every term.

    The proof needs every term to be modular on Gamma_0(N) by
    :meth:`EtaQuotient.is_modular`, with one weight and one character. The
    combination g is then a modular form with no poles in the upper half
    plane, so by the valence formula, if g is not zero,

        ``sum over cusps of ord(g) <= weight * index / 12``.

    At each cusp other than infinity, ord(g) is at least the smallest order
    among the terms. That bounds the order of g at infinity, and g is zero if
    its q-expansion vanishes beyond that bound.

    Terms of half-integral weight, or with a fractional power of q, do not
    meet Newman's conditions as they stand. ``multiplier`` says what to do:

    - ``"auto"`` (the default): if the terms do not meet the conditions, find
      an eta quotient h for which every ``f * h`` does, and prove the identity
      multiplied through by h. Since h has no zeros in the upper half plane,
      that is the same identity.
    - an :class:`EtaQuotient`: multiply through by it.
    - ``None``: use the terms as given.

    A ``ValueError`` says which requirement fails if the terms, after
    multiplying, still do not qualify.

    Jacobi's identity ``theta_3^4 = theta_4^4 + theta_2^4``:

    >>> result = prove_eta_identity([
    ...     (1, EtaQuotient({1: -8, 2: 20, 4: -8})),
    ...     (-1, EtaQuotient({1: 8, 2: -4})),
    ...     (-16, EtaQuotient({2: -4, 4: 8})),
    ... ])
    >>> result.holds, result.level, result.bound
    (True, 4, Fraction(1, 1))

    In weight 1/2, ``theta_3(q) + theta_4(q) = 2 * theta_3(q^4)``:

    >>> result = prove_eta_identity([
    ...     (1, EtaQuotient({1: -2, 2: 5, 4: -2})),
    ...     (1, EtaQuotient({1: 2, 2: -1})),
    ...     (-2, EtaQuotient({4: -2, 8: 5, 16: -2})),
    ... ])
    >>> result.holds, result.multiplier, result.weight, result.level
    (True, EtaQuotient({1: 2, 2: -1}), 1, 16)
    """
    combined: dict[EtaQuotient, Fraction] = {}
    for coefficient, f in terms:
        if not isinstance(f, EtaQuotient):
            raise TypeError("each term must be a pair (coefficient, EtaQuotient)")
        if not isinstance(coefficient, Rational):
            raise TypeError(f"coefficients must be rational, got {coefficient!r}")
        combined[f] = combined.get(f, 0) + Fraction(coefficient)
    combined = {f: c for f, c in combined.items() if c}
    if not combined:
        raise ValueError("there are no terms with a nonzero coefficient")
    if level is not None:
        level = _check_level(level)

    weights = {f.weight for f in combined}
    if len(weights) > 1:
        raise ValueError(f"the terms have different weights: {sorted(weights)}")

    if isinstance(multiplier, EtaQuotient):
        h = multiplier
    elif multiplier is None:
        h = EtaQuotient()
    elif multiplier == "auto":
        h = EtaQuotient()
        if not _meets_newman(combined, level):
            leading_powers = {
                sum(d * r for d, r in f._exponents.items()) % 24 for f in combined
            }
            if len(leading_powers) > 1:
                raise ValueError(
                    "the terms have powers of q in different classes modulo 1 "
                    "(sum(d * r_d) differs modulo 24), so no multiplier makes "
                    "them all modular; split the identity into those classes"
                )
            h = _find_multiplier(combined, level)
            if h is None:
                where = "any level" if level is None else f"Gamma_0({level})"
                raise ValueError(
                    "no multiplier with at most two eta factors makes every "
                    f"term modular on {where}; try another level or pass a "
                    "multiplier"
                )
    else:
        raise ValueError('multiplier must be "auto", an EtaQuotient or None')
    if h != EtaQuotient():
        combined = {f * h: c for f, c in combined.items()}

    (weight,) = {f.weight for f in combined}
    if weight.denominator != 1:
        raise ValueError(
            f'the weight {weight} is not an integer; use multiplier="auto" or '
            "pass an eta quotient to multiply the identity through by"
        )
    if level is None:
        level = _minimal_level(combined)
        if level is None:
            bad = next(f for f in combined if f.minimal_level() is None)
            raise ValueError(
                f"{bad} is not modular on any Gamma_0(N) by Newman's "
                "conditions: sum(d * r_d) is not divisible by 24"
            )
    else:
        for f in combined:
            if not f.is_modular(level):
                raise ValueError(
                    f"{f} does not meet Newman's conditions on Gamma_0({level})"
                )
    characters = {f.character() for f in combined}
    if len(characters) > 1:
        raise ValueError(f"the terms have different characters: {sorted(characters)}")
    (character,) = characters

    cusp_orders = {
        cusp: min(f.order_at_cusp(cusp, level=level) for f in combined)
        for cusp in gamma0_cusps(level)
    }
    away_from_infinity = sum(
        order for cusp, order in cusp_orders.items() if cusp != math.inf
    )
    bound = weight * gamma0_index(level) / 12 - away_from_infinity

    # The q-expansion of the combination, through q^floor(bound).
    prec = math.floor(bound) + 1
    total = QSeries((), 0, prec)
    for f, coefficient in combined.items():
        leading = int(f.order_at_cusp(math.inf))
        if prec - leading >= 1:
            product = eta_quotient(f._exponents, prec=prec - leading)
            total += QSeries([coefficient], leading) * product
    order = None if total.is_zero() else int(total.valuation)

    return EtaIdentityResult(
        holds=order is None,
        multiplier=h,
        level=level,
        weight=int(weight),
        character=character,
        cusp_orders=cusp_orders,
        bound=Fraction(bound),
        order=order,
    )


def u_operator_order_bound(f: EtaQuotient, ell: int, cusp, level: int) -> Fraction:
    """A lower bound for the order of ``U_ell(f)`` at a cusp of Gamma_0(N).

    ``f`` is an eta quotient of weight 0 and trivial character on
    Gamma_0(ell * N), with ell dividing N, so that ``U_ell(f)``, the series
    ``sum a(ell * n) q^n`` for ``f = sum a(n) q^n``, is a modular function on
    Gamma_0(N). The order is in the local uniformizer of Gamma_0(N).

    Since ``U_ell(f)(tau) = (1/ell) * sum_r f((tau + r) / ell)``, the order at
    a/c is at least the least order of the terms. Write
    ``[[1, r], [0, ell]] * gamma = delta * [[g, B], [0, ell/g]]`` with gamma, delta
    in SL_2(Z), gamma sending infinity to a/c and ``g = gcd(a + r*c, ell*c)``.
    The r-th term is f near the cusp ``(a + r*c) / (ell*c)`` of
    Gamma_0(ell * N), of width w_r there, and its order there scales by
    ``g^2 * w / (ell * w_r)``, w the width of a/c on Gamma_0(N).

    Ramanujan's ``sum p(5n + 4) q^n = 5 (q^5; q^5)^5 / (q; q)^6`` is
    ``U_5(eta(25 tau) / eta(tau)) = 5 eta(5 tau)^6 / eta(tau)^6``; the right side has
    order -1 at the cusp 0 of Gamma_0(5):

    >>> u_operator_order_bound(EtaQuotient({1: -1, 25: 1}), 5, 0, 5)
    Fraction(-1, 1)
    """
    ell, level = _check_level(ell), _check_level(level)
    a, c = _cusp_fraction(cusp)
    big = ell * level
    width = gamma0_cusp_width((a, c), level)
    bounds = []
    for r in range(ell):
        top, bottom = a + r * c, ell * c
        g = math.gcd(top, bottom)
        width_r = gamma0_cusp_width((top, bottom), big)
        order = f.order_at_cusp((top, bottom), level=big)
        bounds.append(order * Fraction(g * g * width, ell * width_r))
    return min(bounds)


def prove_U_identity(
    f,
    ell: int,
    terms: Iterable[tuple[object, EtaQuotient]],
    level: int,
) -> EtaIdentityResult:
    """Decide whether ``U_ell(f)`` equals a linear combination of eta quotients.

    ``U_ell`` sends ``sum a(n) q^n`` to ``sum a(ell * n) q^n``. ``f`` must be an
    eta quotient of weight 0 and trivial character on Gamma_0(ell * N), with
    ell dividing ``level = N``, or a list of ``(coefficient, eta_quotient)``
    pairs of such; then ``U_ell(f)`` is a modular function on Gamma_0(N).
    ``terms`` is a list of ``(coefficient, eta_quotient)`` pairs, each of
    weight 0 and trivial character on Gamma_0(N); use ``EtaQuotient()`` for a
    constant.

    At each cusp other than infinity the difference has order at least the
    least of :func:`u_operator_order_bound` and the orders of the terms. A
    nonzero modular function has as many zeros as poles, so the difference is
    zero if its q-expansion vanishes beyond the bound this gives at infinity.
    The result is an :class:`EtaIdentityResult` with ``multiplier``
    ``EtaQuotient()``.

    Ramanujan's identity for ``p(5n + 4)``:

    >>> result = prove_U_identity(
    ...     EtaQuotient({1: -1, 25: 1}), 5, [(5, EtaQuotient({1: -6, 5: 6}))], 5
    ... )
    >>> result.holds, result.bound
    (True, Fraction(1, 1))
    """
    ell, level = _check_level(ell), _check_level(level)
    if level % ell:
        raise ValueError(f"ell = {ell} must divide the level {level}")

    def collect(pairs):
        out: dict[EtaQuotient, Fraction] = {}
        for coefficient, g in pairs:
            if not isinstance(g, EtaQuotient):
                raise TypeError("each term must be a pair (coefficient, EtaQuotient)")
            if not isinstance(coefficient, Rational):
                raise TypeError(f"coefficients must be rational, got {coefficient!r}")
            out[g] = out.get(g, 0) + Fraction(coefficient)
        return {g: c for g, c in out.items() if c}

    source = collect([(1, f)] if isinstance(f, EtaQuotient) else f)
    combined = collect(terms)
    checks = [(g, ell * level) for g in source] + [(g, level) for g in combined]
    for g, where in checks:
        if g.weight != 0 or not g.is_modular(where) or g.character() != 1:
            raise ValueError(
                f"{g} is not a modular function with trivial character on "
                f"Gamma_0({where}) by Newman's conditions"
            )

    cusp_orders = {}
    for cusp in gamma0_cusps(level):
        orders = [u_operator_order_bound(g, ell, cusp, level) for g in source]
        orders += [g.order_at_cusp(cusp, level=level) for g in combined]
        # The difference is a modular function: its orders are integers.
        cusp_orders[cusp] = Fraction(math.ceil(min(orders)))
    bound = -sum(order for cusp, order in cusp_orders.items() if cusp != math.inf)

    prec = math.floor(bound) + 1
    total = QSeries((), 0, prec)
    for g, coefficient in source.items():
        leading = int(g.order_at_cusp(math.inf))
        if ell * prec - leading >= 1:
            expansion = QSeries([coefficient], leading) * eta_quotient(
                g._exponents, prec=ell * prec - leading
            )
            total += expansion.sift(ell)
    for g, coefficient in combined.items():
        lead = int(g.order_at_cusp(math.inf))
        if prec - lead >= 1:
            total -= QSeries([coefficient], lead) * eta_quotient(
                g._exponents, prec=prec - lead
            )
    order = None if total.is_zero() else int(total.valuation)
    return EtaIdentityResult(
        holds=order is None,
        multiplier=EtaQuotient(),
        level=level,
        weight=0,
        character=1,
        cusp_orders=cusp_orders,
        bound=Fraction(bound),
        order=order,
    )
