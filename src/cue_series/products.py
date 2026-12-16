"""q-Pochhammer symbols, eta and theta products, and product recognition."""

from __future__ import annotations

from collections.abc import Mapping
from fractions import Fraction
from numbers import Integral

from flint import fmpq_poly, fmpz_poly

from .series import QSeries, _to_fmpq

__all__ = [
    "qpochhammer_series",
    "etaq",
    "eta_quotient",
    "jacprod",
    "theta3",
    "theta4",
    "psi",
    "qbinomial",
    "prodmake",
    "etamake",
]


def _check_prec(prec: int) -> int:
    prec = int(prec)
    if prec < 1:
        raise ValueError("prec must be a positive integer")
    return prec


def qpochhammer_series(
    a: int, b: int = 1, n: int | None = None, *, c=1, prec: int | None = None
) -> QSeries:
    """The q-Pochhammer symbol ``(c q^a; q^b)_n``.

    This is ``prod_{j=0}^{n-1} (1 - c q^(a + b j))``, with ``n=None`` for the
    infinite product, which needs ``prec``. A finite product without ``prec``
    is returned exactly.

    >>> qpochhammer_series(1, 1, prec=8)            # (q; q)_oo
    1 - q - q^2 + q^5 + q^7 + O(q^8)
    >>> qpochhammer_series(1, 1, 3)                 # (q; q)_3
    1 - q - q^2 + q^4 + q^5 - q^6
    >>> qpochhammer_series(1, 2, c=-1, prec=6)      # (-q; q^2)_oo
    1 + q + q^3 + q^4 + q^5 + O(q^6)
    """
    a, b = int(a), int(b)
    if a < 0 or b < 1:
        raise ValueError("need a >= 0 and b >= 1")
    if n is None and prec is None:
        raise ValueError("an infinite product needs prec")
    if n is not None and n < 0:
        raise ValueError("n must be nonnegative")
    if prec is not None:
        prec = _check_prec(prec)
    if n is None and c == 1 and a == b:
        return etaq(a, prec=prec)

    if isinstance(c, Integral):
        c = int(c)
        poly = fmpz_poly([1])
    else:
        c = _to_fmpq(c)
        poly = fmpq_poly([1])
    j = 0
    while n is None or j < n:
        e = a + b * j
        if prec is not None and e >= prec:
            break
        # Multiply by 1 - c q^e.
        if e == 0:
            poly = (1 - c) * poly
        elif prec is None:
            poly = poly - c * poly.left_shift(e)
        else:
            poly = poly - c * poly.truncate(prec - e).left_shift(e)
        j += 1
    return QSeries._make(poly, 0, prec)


def etaq(k: int = 1, *, prec: int) -> QSeries:
    """``(q^k; q^k)_oo``, from Euler's pentagonal number theorem.

    This is the Dedekind eta function ``eta(k tau)`` without its ``q^(k/24)``.
    """
    k, prec = int(k), _check_prec(prec)
    if k < 1:
        raise ValueError("k must be a positive integer")
    coeffs = [0] * prec
    n = 0
    while True:
        # Exponents k*n(3n-1)/2 and k*n(3n+1)/2, both with sign (-1)^n.
        e1 = k * n * (3 * n - 1) // 2
        if e1 >= prec:
            break
        sign = -1 if n % 2 else 1
        coeffs[e1] = sign
        e2 = e1 + k * n
        if n and e2 < prec:
            coeffs[e2] = sign
        n += 1
    return QSeries(coeffs, 0, prec)


def eta_quotient(exponents: Mapping[int, int], *, prec: int) -> QSeries:
    """``prod_d (q^d; q^d)_oo^(r_d)`` for ``exponents = {d: r_d}``.

    The eta quotient ``prod_d eta(d tau)^(r_d)`` is this series times
    ``q^(sum(d * r_d) / 24)``.

    >>> eta_quotient({1: 24}, prec=5)        # Delta / q
    1 - 24*q + 252*q^2 - 1472*q^3 + 4830*q^4 + O(q^5)
    """
    prec = _check_prec(prec)
    num = QSeries([1], 0, prec)
    den = QSeries([1], 0, prec)
    for d, r in exponents.items():
        if r > 0:
            num *= etaq(d, prec=prec) ** r
        elif r < 0:
            den *= etaq(d, prec=prec) ** (-r)
    return num / den


def jacprod(a: int, b: int, *, prec: int) -> QSeries:
    """The Jacobi triple product ``(q^a, q^(b-a), q^b; q^b)_oo`` for ``0 < a < b``.

    Computed from its sum side, ``sum_n (-1)^n q^(b n(n-1)/2 + a n)``.
    """
    a, b, prec = int(a), int(b), _check_prec(prec)
    if not 0 < a < b:
        raise ValueError("need 0 < a < b")
    terms: dict[int, int] = {}
    for step in (1, -1):
        n = 0 if step == 1 else -1
        while True:
            e = b * n * (n - 1) // 2 + a * n
            if e >= prec:
                break
            terms[e] = terms.get(e, 0) + (-1 if n % 2 else 1)
            n += step
    return QSeries.from_dict(terms, prec) if terms else QSeries((), 0, prec)


def _sparse(prec: int, exponent, coefficient) -> QSeries:
    """``sum_{n>=0} coefficient(n) q^exponent(n)`` for an increasing exponent."""
    prec = _check_prec(prec)
    coeffs = [0] * prec
    n = 0
    while (e := exponent(n)) < prec:
        coeffs[e] += coefficient(n)
        n += 1
    return QSeries(coeffs, 0, prec)


def theta3(*, prec: int) -> QSeries:
    """``sum_{n in Z} q^(n^2)``, Ramanujan's phi(q)."""
    return _sparse(prec, lambda n: n * n, lambda n: 2 if n else 1)


def theta4(*, prec: int) -> QSeries:
    """``sum_{n in Z} (-1)^n q^(n^2)``."""
    return _sparse(prec, lambda n: n * n, lambda n: (-2 if n % 2 else 2) if n else 1)


def psi(*, prec: int) -> QSeries:
    """``sum_{n>=0} q^(n(n+1)/2)``, Ramanujan's psi(q)."""
    return _sparse(prec, lambda n: n * (n + 1) // 2, lambda n: 1)


def qbinomial(n: int, k: int) -> QSeries:
    """The Gaussian binomial coefficient ``[n choose k]_q``, exactly.

    >>> qbinomial(4, 2)
    1 + q + 2*q^2 + q^3 + q^4
    """
    n, k = int(n), int(k)
    if k < 0 or k > n:
        return QSeries()
    k = min(k, n - k)

    def one_minus_q_to(m: int) -> fmpz_poly:
        return fmpz_poly([1] + [0] * (m - 1) + [-1])

    num = fmpz_poly([1])
    den = fmpz_poly([1])
    for i in range(1, k + 1):
        num *= one_minus_q_to(n - k + i)
        den *= one_minus_q_to(i)
    return QSeries._make(num // den, 0, None)


def prodmake(s: QSeries, nmax: int | None = None) -> dict[int, object]:
    """Write a series as an infinite product (Andrews' algorithm).

    Returns the nonzero exponents ``{k: e_k}``, ``1 <= k <= nmax``, with

        ``s = prod_k (1 - q^k)^(e_k) + O(q^(nmax+1))``.

    ``s`` must have constant term 1. ``nmax`` defaults to the last exponent the
    precision of ``s`` determines. Exponents are ``int`` when integral and
    ``Fraction`` otherwise.

    >>> from cue_series import partition_series
    >>> prodmake(partition_series(6))
    {1: -1, 2: -1, 3: -1, 4: -1, 5: -1}
    """
    if s.valuation != 0 or s[0] != 1:
        raise ValueError("prodmake needs a series with constant term 1")
    if nmax is None:
        if s.prec is None:
            raise ValueError("nmax is required for an exact series")
        nmax = s.prec - 1
    elif s.prec is not None and nmax >= s.prec:
        raise ValueError(f"precision O(q^{s.prec}) only determines nmax < {s.prec}")
    s = s.O(nmax + 1)
    # q s'/s = -sum_n (sum_{d | n} d e_d) q^n
    log_derivative = s.theta() / s
    partial = [0] * (nmax + 1)  # partial[n] = sum of d*e_d over d | n, d < n
    exponents: dict[int, object] = {}
    for n in range(1, nmax + 1):
        weighted = -log_derivative[n] - partial[n]  # n * e_n
        if weighted == 0:
            continue
        e = Fraction(weighted, n)
        exponents[n] = int(e) if e.denominator == 1 else e
        for multiple in range(2 * n, nmax + 1, n):
            partial[multiple] += weighted
    return exponents


def etamake(s: QSeries, nmax: int | None = None) -> dict[int, object]:
    """Write a series as an eta quotient, as far as its precision shows.

    Returns the nonzero ``{d: r_d}``, ``1 <= d <= nmax``, with

        ``s = prod_d (q^d; q^d)_oo^(r_d) + O(q^(nmax+1))``,

    in the form :func:`eta_quotient` takes. Every series with constant term 1
    has such an expansion to any finite order, so the result is evidence of an
    eta quotient only when few ``d`` appear and they stay the same as the
    precision grows.

    >>> etamake(eta_quotient({1: -1, 2: 5, 4: -2}, prec=30))
    {1: -1, 2: 5, 4: -2}
    """
    product = prodmake(s, nmax)
    if not product:
        return {}
    nmax = max(product) if nmax is None else nmax
    # e_k = sum_{d | k} r_d, inverted one k at a time.
    partial = [0] * (nmax + 1)
    exponents: dict[int, object] = {}
    for k in range(1, nmax + 1):
        r = product.get(k, 0) - partial[k]
        if r == 0:
            continue
        exponents[k] = r
        for multiple in range(2 * k, nmax + 1, k):
            partial[multiple] += r
    return exponents
