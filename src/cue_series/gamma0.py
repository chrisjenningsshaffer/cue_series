"""The congruence subgroup Gamma_0(N): index, cusps and cusp widths.

A cusp is written as an integer, a ``Fraction``, a pair ``(a, c)`` for a/c, or
``math.inf`` (also ``sympy.oo`` or ``(1, 0)``) for the cusp at infinity.
"""

from __future__ import annotations

import math
from fractions import Fraction
from numbers import Integral, Rational

import sympy

__all__ = [
    "gamma0_index",
    "gamma0_cusps",
    "gamma0_cusp_width",
    "gamma0_cusp_map",
    "level_one_cusp_expansions",
]


def _check_level(level) -> int:
    if not isinstance(level, Integral) or level < 1:
        raise ValueError("level must be a positive integer")
    return int(level)


def _cusp_fraction(cusp) -> tuple[int, int]:
    """The cusp as ``(a, c)`` in lowest terms with ``c >= 0``; infinity is (1, 0)."""
    if isinstance(cusp, tuple):
        if len(cusp) != 2 or not all(isinstance(x, Integral) for x in cusp):
            raise TypeError("a cusp given as a tuple must be a pair of integers (a, c)")
        a, c = int(cusp[0]), int(cusp[1])
        if a == 0 and c == 0:
            raise ValueError("(0, 0) is not a cusp")
        g = math.gcd(a, c)
        if c < 0:
            g = -g
        return (a // g, c // g) if c else (1, 0)
    if cusp == math.inf:
        return (1, 0)
    if isinstance(cusp, Rational):
        cusp = Fraction(cusp)
        return (int(cusp.numerator), int(cusp.denominator))
    raise TypeError(
        f"cannot read {cusp!r} as a cusp: use an integer, a Fraction, "
        "a pair (a, c) or math.inf"
    )


def _cusp_denominator(cusp) -> int:
    """The denominator c of a cusp a/c in lowest terms; 0 for infinity."""
    return _cusp_fraction(cusp)[1]


def _xgcd(a: int, b: int) -> tuple[int, int, int]:
    """``(g, x, y)`` with ``a*x + b*y = g = gcd(a, b) >= 0``."""
    x0, y0, x1, y1 = 1, 0, 0, 1
    while b:
        quotient = a // b
        a, b = b, a - quotient * b
        x0, x1 = x1, x0 - quotient * x1
        y0, y1 = y1, y0 - quotient * y1
    return (a, x0, y0) if a >= 0 else (-a, -x0, -y0)


def _divisors(n: int) -> list[int]:
    return [d for d in range(1, n + 1) if n % d == 0]


def _eta_step(matrix: tuple[int, int, int, int], d: int) -> tuple[int, int, int, tuple]:
    """Write ``d * (matrix tau)`` as ``mover((g*tau + B) / D)``.

    For ``matrix = (a, b, c, e)`` in SL_2(Z) this returns ``(g, D, B, mover)``
    with ``mover`` in SL_2(Z), ``g = gcd(c, d)`` and ``D = d / g``.
    """
    a, b, c, e = matrix
    g = math.gcd(d * a, c)
    top, bottom = d * a // g, c // g
    _, u, v = _xgcd(top, bottom)
    return g, d // g, u * d * b + v * e, (top, -v, bottom, u)


def _cusp_chart(cusp, level: int) -> tuple[tuple[int, int, int, int], int, int]:
    """A matrix in SL_2(Z) taking infinity to the cusp, a shift and a modulus.

    In the expansion of ``f(matrix(tau + s/2))`` for an eta quotient f of this
    level, the products have roots of unity in Q(zeta_m). The shift ``s`` is
    the least one that makes the modulus m as small as possible, and m is
    returned as stored in :mod:`cue_series.cyclotomic` (``m / 2`` for
    ``m = 2 mod 4``). The coefficients are rational, up to one constant,
    exactly when m is 1.
    """
    a, c = _cusp_fraction(cusp)
    _, x, y = _xgcd(a, c)
    matrix = (a, -y, c, x)
    steps = [_eta_step(matrix, d)[:3] for d in _divisors(level)]
    best = None
    for shift in range(2 * level):
        modulus = math.lcm(
            *(Fraction(2 * B + g * shift, 2 * D).denominator for g, D, B in steps)
        )
        if modulus % 4 == 2:
            modulus //= 2
        if best is None or modulus < best[1]:
            best = (shift, modulus)
        if modulus == 1:
            break
    return matrix, best[0], best[1]


def gamma0_index(level: int) -> int:
    """The index of Gamma_0(N) in SL_2(Z): ``N * prod_{p | N} (1 + 1/p)``.

    >>> [gamma0_index(n) for n in (1, 4, 11, 12)]
    [1, 6, 12, 24]
    """
    level = _check_level(level)
    index = Fraction(level)
    for p in sympy.primefactors(level):
        index *= Fraction(p + 1, p)
    return int(index)


def gamma0_cusps(level: int) -> list:
    """A complete set of inequivalent cusps of Gamma_0(N).

    For each divisor c of N there are ``phi(gcd(c, N/c))`` cusps a/c. The list
    runs from 0 (c = 1) to ``math.inf`` (c = N).

    >>> gamma0_cusps(4)
    [Fraction(0, 1), Fraction(1, 2), inf]
    >>> gamma0_cusps(9)
    [Fraction(0, 1), Fraction(1, 3), Fraction(2, 3), inf]
    """
    level = _check_level(level)
    if level == 1:
        return [math.inf]
    cusps: list = [Fraction(0)]
    for c in range(2, level):
        if level % c:
            continue
        # a/c and a'/c are equivalent exactly when a = a' mod gcd(c, N/c).
        modulus = math.gcd(c, level // c)
        seen: set[int] = set()
        for a in range(1, c):
            if math.gcd(a, c) == 1 and a % modulus not in seen:
                seen.add(a % modulus)
                cusps.append(Fraction(a, c))
    cusps.append(math.inf)
    return cusps


def gamma0_cusp_width(cusp, level: int) -> int:
    """The width of the cusp a/c on Gamma_0(N): ``N / gcd(c^2, N)``.

    >>> [gamma0_cusp_width(cusp, 4) for cusp in gamma0_cusps(4)]
    [4, 1, 1]
    """
    level = _check_level(level)
    c = _cusp_denominator(cusp)
    return level // math.gcd(c * c, level)


def gamma0_cusp_map(cusp, level: int) -> tuple[Fraction, Fraction, Fraction, Fraction]:
    """The map ``tau -> (a*tau + b) / (c*tau + d)`` used to expand at a cusp.

    Returned as ``(a, b, c, d)`` with ``a*d - b*c = 1`` and ``a/c`` the cusp. The
    expansion of a function ``f`` at the cusp is the expansion of
    ``f((a*tau + b) / (c*tau + d))`` in powers of ``exp(2*pi*i*tau / w)``,
    where ``w`` is the width of the cusp.

    The map is a matrix in SL_2(Z) followed by a shift of ``tau`` by a half
    integer. The shift is chosen so that the coefficients of eta quotients at
    the cusp lie in a cyclotomic field that is as small as possible. They are
    rational, up to one constant factor, exactly when ``gcd(c, N/c)`` is 1 or
    2 for the denominator ``c`` of a cusp of :func:`gamma0_cusps`.

    >>> gamma0_cusp_map(0, 4)
    (Fraction(0, 1), Fraction(-1, 1), Fraction(1, 1), Fraction(0, 1))
    >>> gamma0_cusp_map(Fraction(1, 2), 8)
    (Fraction(1, 1), Fraction(1, 2), Fraction(2, 1), Fraction(2, 1))
    """
    (a, b, c, e), shift, _ = _cusp_chart(cusp, _check_level(level))
    half = Fraction(shift, 2)
    return (Fraction(a), a * half + b, Fraction(c), c * half + e)


def level_one_cusp_expansions(f, level: int, group: str = "Gamma0") -> tuple:
    """The expansions at the cusps of Gamma_0(N) of a modular form of level 1.

    ``f`` is the q-expansion of a modular form or function on SL_2(Z), as a
    :class:`~cue_series.series.QSeries`. The result has one series for each
    cusp of :func:`gamma0_cusps`, each in the local parameter of its cusp and
    for the map of :func:`gamma0_cusp_map`, like
    :meth:`EtaQuotient.cusp_expansions <cue_series.EtaQuotient.cusp_expansions>`.

    Since ``f`` is invariant under SL_2(Z), the expansion at a cusp of width w
    is ``f`` with q replaced by ``q^w``, and by ``-q^w`` where the map shifts
    ``tau`` by an odd multiple of 1/2.

    With ``group="Gamma1"`` the cusps, widths and maps are those of Gamma_1(N)
    instead (:func:`~cue_series.gamma1_cusps`), and there is no shift.

    >>> from cue_series.series import q, O
    >>> f = q**-1 + 744 + 196884 * q + O(q**2)          # j, to a few terms
    >>> gamma0_cusps(8)
    [Fraction(0, 1), Fraction(1, 2), Fraction(1, 4), inf]
    >>> for s in level_one_cusp_expansions(f, 8):
    ...     print(s)
    q^-8 + 744 + 196884*q^8 + O(q^16)
    -q^-2 + 744 - 196884*q^2 + O(q^4)
    q^-1 + 744 + 196884*q + O(q^2)
    q^-1 + 744 + 196884*q + O(q^2)
    """
    from .series import QSeries

    level = _check_level(level)
    if not isinstance(f, QSeries):
        raise TypeError(f"expected a QSeries, got {f!r}")
    if group == "Gamma1":
        from .gamma1 import gamma1_cusp_width, gamma1_cusps

        return tuple(
            f.dilate(gamma1_cusp_width(cusp, level)) for cusp in gamma1_cusps(level)
        )
    if group != "Gamma0":
        raise ValueError(f'group must be "Gamma0" or "Gamma1", got {group!r}')
    out = []
    for cusp in gamma0_cusps(level):
        _, shift, _ = _cusp_chart(cusp, level)
        g = f
        if shift % 2:
            terms = {n: -c if n % 2 else c for n, c in f.terms().items()}
            g = QSeries.from_dict(terms, prec=f.prec)
        out.append(g.dilate(gamma0_cusp_width(cusp, level)))
    return tuple(out)
