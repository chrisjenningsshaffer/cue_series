"""Generalized eta quotients, modular functions on Gamma_1(N).

The generalized Dedekind eta function, for integers ``0 < g < delta``, is::

    eta_{delta,g}(tau) = q^(delta * P_2(g/delta) / 2)
                         * prod_{m > 0, m = g mod delta} (1 - q^m)
                         * prod_{m > 0, m = -g mod delta} (1 - q^m)

with ``P_2(t) = {t}^2 - {t} + 1/6`` and ``{t}`` the fractional part. It is
``eta_{delta,delta-g}``, and it is a Siegel function:
``eta_{delta,g}(tau) = -g_{(g/delta, 0)}(delta*tau)``. The expansions at the
cusps come from the transformation of Siegel functions (Kubert and Lang,
*Modular Units*, Chapter 2) and of eta.

A :class:`GeneralizedEtaQuotient` is a product of these and of ordinary eta
functions ``eta(delta*tau)``.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from numbers import Integral, Rational

from .cyclotomic import CyclotomicSeries, sqrt_rational, twist, zeta
from .eta import EtaQuotient, _eta_multiplier
from .gamma0 import _check_level, _cusp_fraction, _eta_step
from .gamma1 import (
    gamma1_cusp_map,
    gamma1_cusp_width,
    gamma1_cusps,
    gamma1_generators,
)
from .gammaH import gammaH_cusp_width, gammaH_group
from .products import etaq, jacprod, prodmake
from .series import QSeries

__all__ = [
    "GeneralizedEtaQuotient",
    "Gamma1IdentityResult",
    "prove_gamma1_identity",
]


def _p2(t: Fraction) -> Fraction:
    """The periodic Bernoulli polynomial ``{t}^2 - {t} + 1/6``."""
    t = Fraction(t) % 1
    return t * t - t + Fraction(1, 6)


def _normal_key(key) -> tuple[int, int]:
    """``(delta, g)`` with ``0 <= g <= delta/2``; an integer d means ``(d, 0)``."""
    if isinstance(key, Integral):
        delta, g = int(key), 0
    elif (
        isinstance(key, tuple)
        and len(key) == 2
        and all(isinstance(v, Integral) for v in key)
    ):
        delta, g = int(key[0]), int(key[1])
    else:
        raise ValueError(f"a factor is d or a pair (delta, g) of integers, got {key!r}")
    if delta < 1:
        raise ValueError(f"delta must be a positive integer, got {delta}")
    g %= delta
    return delta, min(g, delta - g)


def _partition_series(prec: int) -> QSeries:
    return etaq(1, prec=prec).inverse()


@lru_cache(maxsize=1 << 18)
def _factor_transform(delta: int, g: int, matrix: tuple, width: int):
    """One factor of :meth:`GeneralizedEtaQuotient._transform`, with exponent 1.

    Returns ``(square, phase, order, key)``. Cached, since a proof transforms
    the same few factors under many matrices.
    """
    # delta * matrix = mover * (A, B; 0, D), with 0 <= B < D.
    A, D, B, mover = _eta_step(matrix, delta)
    j, B = divmod(B, D)
    m_a, m_b, m_c, m_d = mover
    mover = (m_a, m_a * j + m_b, m_c, m_c * j + m_d)
    u = Fraction(A * width, D)
    if u.denominator != 1:
        raise ValueError(f"width {width} is too small for eta({delta}*tau)")
    u = int(u)
    beta = Fraction(B, D)
    multiplier = _eta_multiplier(mover)
    if g == 0:
        # eta(mover(tau')) = e(P) * (c'tau' + d')^(1/2) * eta(tau'),
        # and c'tau' + d' = (c*tau + d) / D.
        return Fraction(1, D), multiplier + beta / 24, Fraction(u, 24), ("eta", u, beta)
    # eta_{delta,g} = -g_a(delta*tau) with a = (g/delta, 0), and
    # g_a(gamma*tau) = e(2P(gamma)) * g_{a*gamma}(tau).
    a1 = Fraction(g * mover[0], delta)
    a2 = Fraction(g * mover[1], delta)
    b1 = math.floor(a1)
    a1 -= b1
    # g_{a+b} = (-1)^b1 * e(-b1*a2/2) * g_a for b = (b1, 0), and
    # g_a = -e(a2*(a1-1)/2) * y^(P_2(a1)/2) * (z; y)(y/z; y).
    phase = (
        2 * multiplier
        + Fraction(b1, 2)
        - b1 * a2 / 2
        + a2 * (a1 - 1) / 2
        + beta * _p2(a1) / 2
    )
    return Fraction(1), phase, u * _p2(a1) / 2, ("siegel", u, a1, a2 % 1, beta)


class GeneralizedEtaQuotient:
    """A product of generalized eta functions and eta functions.

    The exponents are ``{(delta, g): r}``. A key ``(delta, g)`` with
    ``0 < g < delta`` stands for ``eta_{delta,g}(tau)``, and a key ``(d, 0)``,
    or just ``d``, for the ordinary ``eta(d*tau)``. Since
    ``eta_{delta,g} = eta_{delta,delta-g}``, g is stored as at most delta/2.

    The Ramanujan-Goellnitz-Gordon continued fraction
    ``q^(1/2) * (q, q^7; q^8)_oo / (q^3, q^5; q^8)_oo``:

    >>> R = GeneralizedEtaQuotient({(8, 1): 1, (8, 3): -1})
    >>> print(R)
    eta_{8,1}(tau) / eta_{8,3}(tau)
    >>> R.order_at_cusp(math.inf)
    Fraction(1, 2)
    >>> (R**2).series(6)
    q - 2*q^2 + q^3 + 2*q^4 - 4*q^5 + O(q^6)

    Products, quotients and integer powers are again generalized eta
    quotients. An :class:`~cue_series.EtaQuotient` converts with
    ``GeneralizedEtaQuotient(eta_quotient.exponents)``.
    """

    __slots__ = ("_exponents",)

    def __init__(self, exponents: Mapping | None = None):
        if isinstance(exponents, EtaQuotient):
            exponents = exponents.exponents
        cleaned: dict[tuple[int, int], int] = {}
        for key, r in dict(exponents or {}).items():
            if not isinstance(r, Integral):
                raise ValueError(f"exponents must be integers, got {r!r}")
            key = _normal_key(key)
            cleaned[key] = cleaned.get(key, 0) + int(r)
        self._exponents = dict(sorted((k, r) for k, r in cleaned.items() if r))

    @property
    def exponents(self) -> dict[tuple[int, int], int]:
        """The nonzero exponents ``{(delta, g): r}``, sorted."""
        return dict(self._exponents)

    @property
    def weight(self) -> Fraction:
        """The weight: half the sum of the exponents of ordinary eta functions."""
        return Fraction(sum(r for (_, g), r in self._exponents.items() if g == 0), 2)

    def _check_divides(self, level: int) -> int:
        level = _check_level(level)
        if any(level % delta for delta, _ in self._exponents):
            raise ValueError(
                f"level {level} is not a multiple of every delta in {self._exponents}"
            )
        return level

    # -- orders ---------------------------------------------------------------

    def order_at_cusp(self, cusp, level: int | None = None, H=None) -> Fraction:
        """The order of vanishing at the cusp ``a/c``.

        Without ``level`` this is the order in ``q = exp(2*pi*i*tau)``
        transported to the cusp, which does not depend on a group::

            sum over (delta, g) of r * e^2 / (2*delta) * P_2(a*g / e)

        with ``e = gcd(c, delta)``,
        and ``eta(d*tau)`` counted as ``gcd(c, d)^2 / (24*d)``. At infinity it
        is the exponent of the leading power of q. With ``level=N`` it is the
        order in the local parameter of Gamma_1(N): the same times the width
        :func:`~cue_series.gamma1_cusp_width`. With ``H`` as well, it is the
        order in the local parameter of Gamma_H(N), with the width
        :func:`~cue_series.gammaH_cusp_width`.

        The fifth power of the Rogers-Ramanujan continued fraction:

        >>> f = GeneralizedEtaQuotient({(5, 1): 5, (5, 2): -5})
        >>> [f.order_at_cusp(c, 5) for c in gamma1_cusps(5)]
        [Fraction(0, 1), Fraction(0, 1), Fraction(-1, 1), Fraction(1, 1)]
        """
        a, c = _cusp_fraction(cusp)
        order = Fraction(0)
        for (delta, g), r in self._exponents.items():
            e = math.gcd(c, delta)
            if g == 0:
                order += Fraction(e * e * r, 24 * delta)
            else:
                order += Fraction(e * e * r, 2 * delta) * _p2(Fraction(a * g, e))
        if level is None:
            return order
        level = self._check_divides(level)
        if H is not None:
            return order * gammaH_cusp_width(cusp, level, H)
        return order * gamma1_cusp_width(cusp, level)

    # -- transformation -------------------------------------------------------

    def _transform(self, matrix, width: int):
        """This quotient composed with a matrix of SL_2(Z).

        Returns ``(square, phase, order, factors)`` such that, with
        ``(a, b, c, d) = matrix``, k the weight and ``x = exp(2*pi*i*tau/width)``::

            f((a*tau + b) / (c*tau + d)) / (c*tau + d)^k
                = sqrt(square) * exp(2*pi*i*phase) * x^order * prod of series

        ``factors`` maps a description of each series to its exponent:
        ``("eta", u, beta)`` is ``prod_n (1 - y^n)`` and
        ``("siegel", u, a1, a2, beta)`` is
        ``(z; y)_oo (y/z; y)_oo``, both with ``y = exp(2*pi*i*beta) * x^u`` and
        ``z = exp(2*pi*i*a2) * y^a1``, where ``y^e`` means
        ``exp(2*pi*i*beta*e) * x^(u*e)``.
        """
        square, phase, order = Fraction(1), Fraction(0), Fraction(0)
        factors: dict[tuple, int] = {}
        for (delta, g), r in self._exponents.items():
            d_square, d_phase, d_order, key = _factor_transform(
                delta, g, tuple(matrix), width
            )
            square *= d_square**r
            phase += r * d_phase
            order += r * d_order
            factors[key] = factors.get(key, 0) + r
        factors = {key: r for key, r in factors.items() if r}
        return square, phase % 1, order, factors

    @staticmethod
    def _factor_series(key: tuple, prec: int) -> CyclotomicSeries:
        """The series of one factor of :meth:`_transform`, up to ``O(x^prec)``."""
        if key[0] == "eta":
            _, u, beta = key
            terms = -(-prec // u)
            return twist(etaq(1, prec=terms), beta).dilate(u).O(prec)
        _, u, a1, a2, beta = key
        # (z; y)(y/z; y) = sum_k (-1)^k z^k y^(k(k-1)/2) / (y; y)
        by_root: dict[Fraction, dict[int, int]] = {}
        for step in (1, -1):
            k = 0 if step == 1 else -1
            while True:
                e = k * a1 + Fraction(k * (k - 1), 2)
                n = u * e
                if n >= prec:
                    break
                if n.denominator != 1:
                    raise ValueError("the expansion has fractional powers")
                root = (k * a2 + beta * e) % 1
                terms = by_root.setdefault(root, {})
                terms[int(n)] = terms.get(int(n), 0) + (-1 if k % 2 else 1)
                k += step
        theta = CyclotomicSeries.from_qseries(QSeries((), 0, prec))
        for root, terms in by_root.items():
            part = QSeries.from_dict(terms, prec)
            theta = theta + zeta(root.denominator, root.numerator) * part
        inverse = twist(_partition_series(-(-prec // u)), beta).dilate(u)
        return (theta * inverse).O(prec)

    def _expand(self, matrix, width: int, prec: int):
        """The expansion of :meth:`_transform` up to ``O(x^prec)``."""
        square, phase, order, factors = self._transform(matrix, width)
        if order.denominator != 1:
            raise ValueError(
                f"the expansion starts with the power {order} of the local "
                "parameter, which is not an integer"
            )
        order, prec = int(order), int(prec)
        if prec <= order:
            return QSeries((), 0, prec)
        relative = prec - order
        product = CyclotomicSeries.from_qseries(QSeries([1], 0, relative))
        for key, r in factors.items():
            product = product * self._factor_series(key, relative) ** r
        constant = sqrt_rational(square) * zeta(phase.denominator, phase.numerator)
        series = (product * QSeries([1], order) * constant).O(prec).shrink()
        return series.to_qseries() if series.is_rational else series

    # -- expansions -----------------------------------------------------------

    def series(self, prec: int) -> QSeries:
        """The q-expansion at infinity, up to ``O(q^prec)``.

        The leading power of q must be an integer.

        >>> GeneralizedEtaQuotient({(5, 1): 5, (5, 2): -5}).series(5)
        q - 5*q^2 + 15*q^3 - 30*q^4 + O(q^5)
        """
        leading = self.order_at_cusp(math.inf)
        if leading.denominator != 1:
            raise ValueError(
                f"the q-expansion starts with q^{leading}, which is not an "
                "integer power of q"
            )
        leading, prec = int(leading), int(prec)
        if prec <= leading:
            return QSeries((), 0, prec)
        relative = prec - leading
        product = QSeries([1], 0, relative)
        for (delta, g), r in self._exponents.items():
            if g == 0:
                factor = etaq(delta, prec=relative)
            else:
                factor = jacprod(g, delta, prec=relative) / etaq(delta, prec=relative)
            product = product * factor**r
        return product * QSeries([1], leading)

    def expansion_at_cusp(
        self, cusp, level: int, *, prec: int
    ) -> QSeries | CyclotomicSeries:
        """The expansion at a cusp of Gamma_1(N), up to ``O(q^prec)``.

        With ``(a, b, c, d)`` the matrix :func:`~cue_series.gamma1_cusp_map`,
        ``k`` the weight and ``w`` the width of the cusp, this is the
        expansion of ``f((a*tau + b) / (c*tau + d)) / (c*tau + d)^k`` in the
        local parameter ``exp(2*pi*i*tau / w)``. N must be a multiple of
        every delta.

        The result is a :class:`~cue_series.series.QSeries` when its
        coefficients are rational, and otherwise a
        :class:`~cue_series.cyclotomic.CyclotomicSeries` over the smallest
        cyclotomic field that contains them.
        """
        level = self._check_divides(level)
        a, c = _cusp_fraction(cusp)
        matrix = gamma1_cusp_map(cusp, level)
        width = gamma1_cusp_width(cusp, level)
        # Every factor has integer powers of exp(2*pi*i*tau / W) for W below.
        regular = level // math.gcd(c, level)
        ratio = regular // width
        if ratio == 1:
            return self._expand(matrix, width, prec)
        series = self._expand(matrix, regular, ratio * int(prec))
        if any(n % ratio for n in series.terms()):
            raise ValueError(
                f"the expansion at the cusp {cusp} is not a series in the local "
                f"parameter of width {width}"
            )
        if isinstance(series, QSeries):
            return series.sift(ratio)
        return CyclotomicSeries([p.sift(ratio) for p in series.parts], series.modulus)

    def cusp_expansions(
        self, level: int, *, prec: int
    ) -> tuple[QSeries | CyclotomicSeries, ...]:
        """The expansions at all cusps of Gamma_1(N), each up to ``O(q^prec)``.

        The cusps are in the order of :func:`~cue_series.gamma1_cusps`. This is
        the form in which :func:`~cue_series.modular_polynomial` and
        :func:`~cue_series.samba` take a modular function.
        """
        return tuple(
            self.expansion_at_cusp(cusp, level, prec=prec)
            for cusp in gamma1_cusps(level)
        )

    # -- modularity -----------------------------------------------------------

    def is_modular(self, level: int, H=None) -> bool:
        """Whether this is a modular form of its weight on Gamma_1(N), exactly.

        The quotient is modular when it is invariant under the slash action
        of every generator of Gamma_1(N) (:func:`~cue_series.gamma1_generators`).
        Each factor changes only by a constant under Gamma_1(N), and the
        transformation formulas give that constant exactly, so this is a
        decision, not a sufficient condition. N must be a multiple of every
        delta, or the answer is ``False``.

        With ``H``, a subgroup of (Z/N)^* given by generators (see
        :mod:`cue_series.gammaH`), the question is invariance under the
        larger group Gamma_H(N): under Gamma_1(N) and the diamond operators
        of H.

        >>> t = GeneralizedEtaQuotient({(13, 4): 1, (13, 6): 1, (13, 1): -1})
        >>> t = t / GeneralizedEtaQuotient({(13, 5): 1})
        >>> t.is_modular(13, H=[5]), t.is_modular(13, H=[2])
        (True, False)

        >>> R = GeneralizedEtaQuotient({(8, 1): 1, (8, 3): -1})
        >>> R.is_modular(8), (R**2).is_modular(8)
        (False, True)
        """
        level = _check_level(level)
        if any(level % delta for delta, _ in self._exponents):
            return False
        identity = self._transform((1, 0, 0, 1), 1)
        for h in gamma1_generators(level):
            square, phase, order, factors = self._transform(h, 1)
            if (square, phase, order, factors) != identity:
                return False
        if H is None:
            return True
        # Gamma_H(N) is generated by Gamma_1(N) and one matrix of Gamma_0(N)
        # with lower right entry d for each d in H. Such a matrix sends
        # eta_{delta,g} to a constant times eta_{delta,d*g}.
        leading = int(self.order_at_cusp(math.inf))
        for d in gammaH_group(level, H):
            if d in (1 % level, level - 1):
                continue
            moved = GeneralizedEtaQuotient(
                {
                    (delta, d * g % delta if g else 0): r
                    for (delta, g), r in self._exponents.items()
                }
            )
            if moved != self:
                return False
            a = pow(d, -1, level)
            matrix = (a, (a * d - 1) // level, level, d)
            series = self._expand(matrix, 1, leading + 1)
            if series.valuation != leading or series[leading] != 1:
                return False
        return True

    def minimal_level(self, limit: int = 1000) -> int | None:
        """The least N up to ``limit`` with :meth:`is_modular`, or ``None``.

        Only multiples of the least common multiple of the deltas are tried.

        >>> GeneralizedEtaQuotient({(8, 1): 2, (8, 3): -2}).minimal_level()
        8
        """
        base = math.lcm(*(delta for delta, _ in self._exponents)) if self else 1
        for level in range(base, limit + 1, base):
            if self.is_modular(level):
                return level
        return None

    # -- from a series --------------------------------------------------------

    @classmethod
    def from_series(cls, f: QSeries, level: int):
        """Write a series as ``c * q^e`` times a generalized eta quotient.

        Returns ``(c, e, quotient)``. The series must be a constant times a
        power of q times ``prod_n (1 - q^n)^(a_n)`` with exponents ``a_n``
        that are integers, periodic modulo N and with ``a_n = a_(N-n)``, as
        far as its precision shows. The quotient uses ``eta_{N,g}``,
        ``eta(N*tau)`` and, for even N, ``eta(N*tau/2)``.

        The Goellnitz-Gordon function ``G(q) = 1 / (q, q^4, q^7; q^8)_oo``:

        >>> from cue_series import qpochhammer_series
        >>> product = 1
        >>> for a in (1, 4, 7):
        ...     product *= qpochhammer_series(a, 8, prec=30)
        >>> c, e, quotient = GeneralizedEtaQuotient.from_series(1 / product, 8)
        >>> c, e
        (1, Fraction(1, 16))
        >>> print(quotient)
        eta(8*tau) / (eta(4*tau) * eta_{8,1}(tau))
        """
        level = _check_level(level)
        if f.is_zero():
            raise ValueError("the zero series is not a product")
        v = f.valuation
        c = f[v]
        normalized = f * QSeries([1 / Fraction(c)], -v)
        if normalized.prec is None:
            raise ValueError("the series needs a precision")
        nmax = normalized.prec - 1
        if nmax < level:
            raise ValueError(
                f"the series is known only to O(q^{normalized.prec}); at least "
                f"{level + 1} terms are needed for level {level}"
            )
        a = prodmake(normalized, nmax)
        exponents = [a.get(n, 0) for n in range(nmax + 1)]
        for n in range(1, nmax + 1):
            e = exponents[n]
            if Fraction(e).denominator != 1:
                raise ValueError(f"the exponent of (1 - q^{n}) is {e}, not an integer")
            if e != exponents[(n - 1) % level + 1]:
                raise ValueError(
                    f"the product exponents are not periodic modulo {level}"
                )
            if n < level and e != exponents[level - n]:
                raise ValueError(
                    f"the exponents of (1 - q^{n}) and (1 - q^{level - n}) differ"
                )
        quotient: dict = {}
        for g in range(1, (level + 1) // 2):
            if exponents[g]:
                quotient[(level, g)] = exponents[g]
        if level % 2 == 0 and exponents[level // 2]:
            # prod (1 - q^(N/2 + N n)) = prod (1 - q^(N n/2)) / prod (1 - q^(N n))
            e = exponents[level // 2]
            quotient[(level // 2, 0)] = quotient.get((level // 2, 0), 0) + e
            quotient[(level, 0)] = quotient.get((level, 0), 0) - e
        if exponents[level]:
            quotient[(level, 0)] = quotient.get((level, 0), 0) + exponents[level]
        result = cls(quotient)
        return _python(c), v - result.order_at_cusp(math.inf), result

    # -- algebra --------------------------------------------------------------

    def __bool__(self) -> bool:
        return bool(self._exponents)

    def _combine(self, other: GeneralizedEtaQuotient, sign: int):
        exponents = dict(self._exponents)
        for key, r in other._exponents.items():
            exponents[key] = exponents.get(key, 0) + sign * r
        return GeneralizedEtaQuotient(exponents)

    def __mul__(self, other):
        if isinstance(other, EtaQuotient):
            other = GeneralizedEtaQuotient(other)
        if not isinstance(other, GeneralizedEtaQuotient):
            return NotImplemented
        return self._combine(other, 1)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, EtaQuotient):
            other = GeneralizedEtaQuotient(other)
        if not isinstance(other, GeneralizedEtaQuotient):
            return NotImplemented
        return self._combine(other, -1)

    def __rtruediv__(self, other):
        if isinstance(other, EtaQuotient):
            return GeneralizedEtaQuotient(other)._combine(self, -1)
        return NotImplemented

    def __pow__(self, n):
        if not isinstance(n, Integral):
            return NotImplemented
        return GeneralizedEtaQuotient(
            {key: r * int(n) for key, r in self._exponents.items()}
        )

    def _signature(self) -> tuple:
        """What determines the function: its product, leading power and weight.

        The product is ``prod_n (1 - q^n)^(a_n)`` with ``a_n`` periodic; the
        signature holds one minimal period of the ``a_n``.
        """
        period = math.lcm(1, *(delta for delta, _ in self._exponents))
        a = [0] * period
        for (delta, g), r in self._exponents.items():
            for n in range(1, period + 1):
                m = n % delta
                if g == 0:
                    a[n - 1] += r if m == 0 else 0
                else:
                    a[n - 1] += r * ((m == g) + (m == delta - g))
        minimal = next(
            p
            for p in range(1, period + 1)
            if period % p == 0 and all(a[i] == a[i % p] for i in range(period))
        )
        return (tuple(a[:minimal]), self.order_at_cusp(math.inf), self.weight)

    def __eq__(self, other):
        """Equality of functions: two representations of one product are equal.

        >>> f = GeneralizedEtaQuotient({(2, 1): 1})
        >>> f == GeneralizedEtaQuotient({1: 2, 2: -2})
        True
        """
        if isinstance(other, EtaQuotient):
            other = GeneralizedEtaQuotient(other)
        if not isinstance(other, GeneralizedEtaQuotient):
            return NotImplemented
        return self._signature() == other._signature()

    def __hash__(self):
        return hash(self._signature())

    # -- output ---------------------------------------------------------------

    def __repr__(self) -> str:
        return f"GeneralizedEtaQuotient({self._exponents})"

    def __str__(self) -> str:
        def name(delta: int, g: int) -> str:
            if g:
                return f"eta_{{{delta},{g}}}(tau)"
            return "eta(tau)" if delta == 1 else f"eta({delta}*tau)"

        def factors(sign: int) -> list[str]:
            out = []
            for (delta, g), r in self._exponents.items():
                if r * sign > 0:
                    base = name(delta, g)
                    out.append(base if abs(r) == 1 else f"{base}^{abs(r)}")
            return out

        top, bottom = factors(1), factors(-1)
        numerator = " * ".join(top) or "1"
        if not bottom:
            return numerator
        denominator = " * ".join(bottom)
        if len(bottom) > 1:
            denominator = f"({denominator})"
        return f"{numerator} / {denominator}"


def _python(c):
    c = Fraction(c)
    return int(c) if c.denominator == 1 else c


@dataclass(frozen=True)
class Gamma1IdentityResult:
    """The outcome of :func:`prove_gamma1_identity`, with the data of the proof.

    ``holds`` is decisive either way: ``True`` is a proof that the combination
    is identically zero, ``False`` means a nonzero coefficient was found.
    """

    #: Whether the linear combination is identically zero.
    holds: bool
    #: The level N of the group Gamma_1(N) used.
    level: int
    #: For each cusp, a lower bound for the order of the combination there, in
    #: the local parameter of Gamma_1(N): the least order among the terms.
    cusp_orders: dict
    #: A nonzero combination vanishes to order at most this at infinity.
    bound: Fraction
    #: The exponent of the first nonzero coefficient, or ``None`` if every
    #: coefficient through ``q^floor(bound)`` is zero.
    order: int | None

    def __bool__(self) -> bool:
        return self.holds


def prove_gamma1_identity(
    terms: Iterable[tuple[object, GeneralizedEtaQuotient]],
    level: int | None = None,
) -> Gamma1IdentityResult:
    """Decide whether a linear combination of generalized eta quotients is zero.

    ``terms`` is a list of ``(coefficient, quotient)`` pairs with rational
    coefficients, standing for their sum; use ``GeneralizedEtaQuotient()``
    for a constant term. Every quotient must be a modular function (weight 0)
    on Gamma_1(N), checked with :meth:`GeneralizedEtaQuotient.is_modular`.
    ``level`` defaults to the least N for which they all are.

    A nonzero modular function has as many zeros as poles, counted at the
    cusps in the local parameters. At each cusp other than infinity the
    combination has order at least the least order among the terms, which
    bounds its order at infinity if it is not zero. So it is zero if its
    q-expansion vanishes beyond that bound.

    The Ramanujan-Goellnitz-Gordon continued fraction R satisfies
    ``R(q)^2 = R(q^2) * (1 - R(q^2)) / (1 + R(q^2))``:

    >>> R = GeneralizedEtaQuotient({(8, 1): 1, (8, 3): -1})
    >>> R2 = GeneralizedEtaQuotient({(16, 2): 1, (16, 6): -1})
    >>> result = prove_gamma1_identity([
    ...     (1, R**2), (1, R**2 * R2), (-1, R2), (1, R2**2),
    ... ])
    >>> result.holds, result.level
    (True, 16)
    """
    combined: dict[GeneralizedEtaQuotient, Fraction] = {}
    for coefficient, f in terms:
        if isinstance(f, EtaQuotient):
            f = GeneralizedEtaQuotient(f)
        if not isinstance(f, GeneralizedEtaQuotient):
            raise TypeError("each term must be a pair (coefficient, quotient)")
        if not isinstance(coefficient, Rational):
            raise TypeError(f"coefficients must be rational, got {coefficient!r}")
        combined[f] = combined.get(f, 0) + Fraction(coefficient)
    combined = {f: c for f, c in combined.items() if c}
    if not combined:
        raise ValueError("there are no terms with a nonzero coefficient")
    for f in combined:
        if f.weight != 0:
            raise ValueError(
                f"{f} has weight {f.weight}; divide the identity by one of its "
                "terms to make every term a modular function"
            )
    if level is None:
        base = math.lcm(1, *(delta for f in combined for delta, _ in f._exponents))
        level = base
        while not all(f.is_modular(level) for f in combined):
            level += base
            if level > 1000 * base:
                raise ValueError("the terms are not modular on a common Gamma_1(N)")
    else:
        level = _check_level(level)
        for f in combined:
            if not f.is_modular(level):
                raise ValueError(f"{f} is not a modular function on Gamma_1({level})")

    cusp_orders = {
        cusp: min(f.order_at_cusp(cusp, level) for f in combined)
        for cusp in gamma1_cusps(level)
    }
    bound = -sum(order for cusp, order in cusp_orders.items() if cusp != math.inf)

    prec = math.floor(bound) + 1
    total = QSeries((), 0, prec)
    for f, coefficient in combined.items():
        total += coefficient * f.series(prec)
    order = None if total.is_zero() else int(total.valuation)
    return Gamma1IdentityResult(
        holds=order is None,
        level=level,
        cusp_orders=cusp_orders,
        bound=Fraction(bound),
        order=order,
    )
