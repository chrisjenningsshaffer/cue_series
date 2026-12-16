"""The congruence subgroup Gamma_1(N): index, cusps, widths and generators.

Gamma_1(N) is the group of matrices ``(a, b; c, d)`` in SL_2(Z) with
``c = 0`` and ``a = d = 1`` modulo N. Cusps are written as in
:mod:`cue_series.gamma0`: an integer, a ``Fraction``, a pair ``(a, c)`` or
``math.inf``.

Widths and indices here are those of the image of Gamma_1(N) in
PSL_2(Z), which is what matters for modular functions: ``-1`` acts
trivially on them.
"""

from __future__ import annotations

import math
from fractions import Fraction
from functools import cache

import sympy

from .gamma0 import _check_level, _cusp_fraction, _xgcd

__all__ = [
    "gamma1_index",
    "gamma1_cusps",
    "gamma1_cusp_width",
    "gamma1_cusp_map",
    "gamma1_generators",
]


def _cusp_key(a: int, c: int, level: int) -> tuple[int, int]:
    """The class of the cusp a/c (lowest terms) under Gamma_1(N).

    The cusps a/c and a'/c' are equivalent exactly when
    ``(a', c') = +-(a + j*c, c)`` modulo N for some j, that is, when
    ``c' = +-c`` modulo N and ``a' = +-a`` modulo ``gcd(c, N)``, with one sign.
    """
    g = math.gcd(c, level)
    keys = [(c % level, a % g), (-c % level, -a % g)]
    return min(keys)


def _in_gamma1(matrix: tuple[int, int, int, int], level: int) -> bool:
    a, _, c, d = matrix
    return c % level == 0 and a % level == 1 % level and d % level == 1 % level


def gamma1_index(level: int) -> int:
    """The index of the image of Gamma_1(N) in PSL_2(Z).

    It is ``(N^2 / 2) * prod_{p | N} (1 - 1/p^2)`` for ``N >= 3``, and 1 and 3
    for N = 1 and 2.

    >>> [gamma1_index(n) for n in (1, 2, 3, 4, 5, 8, 32)]
    [1, 3, 4, 6, 12, 24, 384]
    """
    level = _check_level(level)
    if level <= 2:
        return (1, 3)[level - 1]
    index = Fraction(level * level, 2)
    for p in sympy.primefactors(level):
        index *= 1 - Fraction(1, p * p)
    return int(index)


@cache
def _cusps(level: int) -> tuple:
    if level == 1:
        return (math.inf,)
    found: dict[tuple[int, int], object] = {}
    # A representative a/c of each class, with c as small as possible.
    for c in range(1, level + 1):
        for a in range(0, c + level * c + 1):
            if math.gcd(a, c) != 1:
                continue
            key = _cusp_key(a, c, level)
            if key not in found:
                found[key] = Fraction(a, c)
    infinity = _cusp_key(1, 0, level)
    found[infinity] = math.inf
    cusps = sorted(
        (cusp for key, cusp in found.items() if key != infinity),
        key=lambda f: (f.denominator, f.numerator),
    )
    return (*cusps, math.inf)


def gamma1_cusps(level: int) -> list:
    """A complete set of inequivalent cusps of Gamma_1(N).

    The list is sorted by denominator, from 0 to ``math.inf``. There are
    ``(1/2) * sum_{d | N} phi(d) * phi(N/d)`` cusps for ``N >= 5``.

    >>> gamma1_cusps(5)
    [Fraction(0, 1), Fraction(1, 2), Fraction(2, 5), inf]
    >>> len(gamma1_cusps(32))
    32
    """
    return list(_cusps(_check_level(level)))


def gamma1_cusp_width(cusp, level: int) -> int:
    """The width of a cusp of Gamma_1(N), in PSL_2(Z).

    It is ``N / gcd(c, N)`` for the cusp a/c, except for N = 4, where the cusp
    1/2 has width 1.

    >>> [gamma1_cusp_width(cusp, 5) for cusp in gamma1_cusps(5)]
    [5, 5, 1, 1]
    """
    level = _check_level(level)
    a, c = _cusp_fraction(cusp)
    _, x, y = _xgcd(a, c)
    for h in range(1, level + 1):
        # matrix * T^h * matrix^-1 for matrix = (a, -y; c, x)
        conjugate = (1 - a * c * h, a * a * h, -c * c * h, 1 + a * c * h)
        negated = tuple(-v for v in conjugate)
        if _in_gamma1(conjugate, level) or _in_gamma1(negated, level):
            return h
    raise AssertionError("unreachable: T^N always lies in the stabilizer")


def gamma1_cusp_map(cusp, level: int) -> tuple[int, int, int, int]:
    """The matrix ``(a, b, c, d)`` of SL_2(Z) used to expand at a cusp of Gamma_1(N).

    It takes infinity to the cusp ``a/c``. The expansion of a function ``f`` at
    the cusp is the expansion of ``f((a*tau + b) / (c*tau + d))`` in powers of
    ``exp(2*pi*i*tau / w)``, where ``w`` is :func:`gamma1_cusp_width`.

    >>> gamma1_cusp_map(Fraction(2, 5), 5)
    (2, -1, 5, -2)
    """
    _check_level(level)
    a, c = _cusp_fraction(cusp)
    _, x, y = _xgcd(a, c)
    return (a, -y, c, x)


def _lift(c: int, d: int, level: int) -> tuple[int, int, int, int]:
    """A matrix of SL_2(Z) whose bottom row is ``(c, d)`` modulo N."""
    for k in range(level * level + 1):
        for cc, dd in ((c, d + k * level), (c + k * level, d)):
            g, x, y = _xgcd(cc, dd)
            if g == 1:
                # (x', y'; cc, dd) with x'*dd - y'*cc = 1
                return (y, -x, cc, dd) if y * dd - (-x) * cc == 1 else (-y, x, cc, dd)
    raise AssertionError(f"no lift of ({c}, {d}) modulo {level}")


@cache
def _generators(level: int) -> tuple[tuple[int, int, int, int], ...]:
    def mul(m, n):
        a, b, c, d = m
        e, f, g, h = n
        return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)

    def inverse(m):
        a, b, c, d = m
        return (d, -b, -c, a)

    # Right cosets Gamma_1(N) * M are given by the bottom row of M modulo N.
    reps = {}
    for c in range(level):
        for d in range(level):
            if math.gcd(math.gcd(c, d), level) == 1:
                reps[(c, d)] = _lift(c, d, level) if level > 1 else (1, 0, 0, 1)
    if level == 1:
        reps = {(0, 0): (1, 0, 0, 1)}

    def rep_of(m):
        return reps[(m[2] % level, m[3] % level)] if level > 1 else reps[(0, 0)]

    generators = set()
    for r in reps.values():
        for s in ((0, -1, 1, 0), (1, 1, 0, 1)):
            product = mul(r, s)
            h = mul(product, inverse(rep_of(product)))
            if h != (1, 0, 0, 1):
                generators.add(h)
    return tuple(sorted(generators))


def gamma1_generators(level: int) -> list[tuple[int, int, int, int]]:
    """Matrices ``(a, b, c, d)`` that generate Gamma_1(N).

    These are the Schreier generators for the cosets of Gamma_1(N) in SL_2(Z)
    and the generators S and T, so there are many more than needed.

    >>> gens = gamma1_generators(5)
    >>> all(c % 5 == 0 and a % 5 == 1 and d % 5 == 1 for a, b, c, d in gens)
    True
    """
    return list(_generators(_check_level(level)))
