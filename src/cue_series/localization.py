"""Tools for the localization method for congruence families.

The method (N. A. Smoot, *J. Number Theory* 2022, arXiv:2111.07131;
K. Banerjee and N. A. Smoot, arXiv:2306.15594) studies a sequence of modular
functions ``L_alpha`` on Gamma_0(N) with ``L_(alpha+1) = U^(alpha)(L_alpha)``,
where the operators alternate between ``U_ell`` and ``U_ell(A * .)``. When
Gamma_0(N) has genus 0 and more than two cusps, ``L_alpha`` is not a
polynomial in a Hauptmodul x, but it is a polynomial in x divided by a power
of a function ``z = 1 + c x`` that has its pole at the same cusp as x. If c is
divisible by ell, the denominator does not affect divisibility by ell.

This module provides:

- :func:`u_polynomial`: write ``U_ell(f)`` as a polynomial in a Hauptmodul and
  prove it with :func:`cue_series.prove_U_identity`;
- :class:`GenusZeroLocalization`: from a modular equation for x and the
  values of the operators on ``1, x, ..., x^(d-1)``, compute the operators on
  any ``P(x) / z^n`` exactly; :class:`Localization` does the same on
  ``Q[x] + y Q[x] + ...``, for curves of positive genus.
"""

from __future__ import annotations

import math
from fractions import Fraction
from numbers import Rational

from flint import fmpq, fmpq_poly

from .eta import EtaQuotient, prove_U_identity, u_operator_order_bound
from .gamma0 import gamma0_cusps
from .products import eta_quotient
from .series import QSeries

__all__ = ["u_polynomial", "Localization", "GenusZeroLocalization"]


def _expansion(f: EtaQuotient, prec: int) -> QSeries:
    lead = int(f.order_at_cusp(math.inf))
    return QSeries([1], lead) * eta_quotient(f.exponents, prec=max(prec - lead, 1))


def u_polynomial(f: EtaQuotient, ell: int, x: EtaQuotient, level: int, cusp=0):
    """``U_ell(f)`` as a polynomial in x, with a proof; ``{k: c_k}``.

    ``x`` must be an eta quotient of weight 0 on Gamma_0(N), ``N = level``,
    with ``x = q + O(q^2)`` and a simple pole at ``cusp`` as its only pole: a
    Hauptmodul. ``f`` must be an eta quotient of weight 0 on Gamma_0(ell * N),
    with ell dividing N, such that ``U_ell(f)`` has no pole except at ``cusp``
    (by :func:`cue_series.u_operator_order_bound`). Then ``U_ell(f)`` is a
    polynomial in x of degree at most the pole order at ``cusp``. Its
    coefficients are read off the q-expansion and the identity is proved by
    :func:`cue_series.prove_U_identity`; a ``ValueError`` is raised if either
    step fails.

    Smoot's Hauptmodul of Gamma_0(6) and ``U_3(x) = 19 x + 360 x^2 + 1728 x^3``:

    >>> x = EtaQuotient({1: -5, 2: 1, 3: -1, 6: 5})
    >>> u_polynomial(x, 3, x, 6)
    {1: 19, 2: 360, 3: 1728}
    """
    if x.order_at_cusp(math.inf) != 1:
        raise ValueError("x must be q + O(q^2)")
    for c in gamma0_cusps(level):
        order = x.order_at_cusp(c, level=level)
        if (c == cusp and order != -1) or (c != cusp and c != math.inf and order < 0):
            raise ValueError(f"x must have a simple pole at {cusp} and no other pole")
        bound = u_operator_order_bound(f, ell, c, level)
        if c != cusp and bound < 0:
            raise ValueError(f"U_{ell}(f) may have a pole at the cusp {c}")
    degree = -math.floor(u_operator_order_bound(f, ell, cusp, level))
    prec = max(degree, 0) + 20
    remainder = _expansion(f, ell * prec).sift(ell).O(prec)
    xs = _expansion(x, prec)
    power = QSeries([1], 0, prec)
    coefficients = {}
    for k in range(max(degree, 0) + 1):
        c = remainder[k]
        if c:
            coefficients[k] = c
            remainder = remainder - c * power
        power = power * xs
    if not remainder.is_zero():
        raise ValueError(f"U_{ell}(f) is not a polynomial of degree <= {degree} in x")
    terms = [(c, x**k) for k, c in coefficients.items()]
    if not prove_U_identity(f, ell, terms, level).holds:
        raise ValueError("the identity found from the q-expansion does not hold")
    return coefficients


def _fmpq(c) -> fmpq:
    if not isinstance(c, Rational):
        raise TypeError(f"expected a rational coefficient, got {c!r}")
    c = Fraction(c)
    return fmpq(c.numerator, c.denominator)


def _poly(coefficients) -> fmpq_poly:
    """An fmpq_poly from a list ``[c_0, c_1, ...]`` or a dict ``{k: c_k}``."""
    if isinstance(coefficients, dict):
        top = max(coefficients, default=-1)
        coefficients = [coefficients.get(k, 0) for k in range(top + 1)]
    return fmpq_poly([_fmpq(c) for c in coefficients])


def _python(p: fmpq_poly) -> list:
    out = []
    for c in p.coeffs():
        num, den = int(c.p), int(c.q)
        out.append(num if den == 1 else Fraction(num, den))
    return out


class Localization:
    """Operators ``U^(i)`` on a module over ``Q[x]`` localized at ``z = 1 + c x``.

    The module has generators ``1 = g_0, g_1, ..., g_(rank-1)`` (on a curve of
    genus 1, ``1`` and y, as in Banerjee and Smoot), and its elements are
    ``sum_b g_b P_b(x) / z^n``. ``modular_equation`` is ``[a_0, ..., a_(d-1)]``,
    each a coefficient list (or dict) of a polynomial, with

        ``x^d + sum_j a_j(x(ell tau)) x^j = 0``.

    ``fundamental`` maps each pair ``(i, b)`` to the values
    ``U^(i)(g_b x^j)`` for ``0 <= j < d``, each a pair ``(components, k)``
    standing for ``sum_c g_c P_c(x) / z^k``, components being the rank
    coefficient lists of the ``P_c``. Every operator must satisfy
    ``U(f(ell tau) g) = f U(g)``, as ``U_ell`` and ``U_ell(A * .)`` do, so the
    operators are computed on any element using only multiplication by
    polynomials in x. Substituting ``x = (z - 1)/c`` turns the modular equation
    into one for z, ``sum_k B_k(z(ell tau)) z^k = 0``; its constant term
    ``B_0`` must be ``+-z(ell tau)^e``, so that negative powers of z can be
    reduced.
    """

    def __init__(self, c, modular_equation, fundamental, rank: int = 1):
        self.c = _fmpq(c)
        self.d = len(modular_equation)
        self.rank = int(rank)
        if self.d < 1:
            raise ValueError("the modular equation must have degree at least 1")
        self.a = [_poly(aj) for aj in modular_equation]
        self.z = fmpq_poly([1, self.c])
        self.fundamental = {}
        for key, relations in fundamental.items():
            if len(relations) != self.d:
                raise ValueError(f"{key!r} needs U(g x^j) for 0 <= j < {self.d}")
            values = []
            for components, k in relations:
                if len(components) != self.rank:
                    raise ValueError(
                        f"{key!r}: each value needs {self.rank} components"
                    )
                values.append((tuple(_poly(P) for P in components), int(k)))
            self.fundamental[key] = values
        self._z_equation()
        self._x_tables: dict = {}
        self._z_up: dict = {}
        self._z_down: dict = {}

    def _z_equation(self):
        # With x = (z - 1)/c and X = (Z - 1)/c, c^d * (x^d + sum_j a_j(X) x^j)
        # is sum_k B_k(Z) z^k. After U, Z = z(ell tau) becomes z = 1 + c x, so
        # a_j(X) becomes a_j(x), and B_k = c^d * sum_j [z^k]((z-1)/c)^j * a_j(x).
        c, d = self.c, self.d
        from_z = fmpq_poly([-1 / c, 1 / c])
        coefficient_of = self.a + [fmpq_poly([1])]
        rows = [fmpq_poly() for _ in range(d + 1)]
        for j in range(d + 1):
            powers = from_z**j
            for k in range(powers.degree() + 1):
                rows[k] += c**d * powers[k] * coefficient_of[j]
        if rows[d] != 1:
            raise ValueError("the modular equation must be monic in x")
        quotient, e = rows[0], 0
        while quotient.degree() > 0:
            q, r = divmod(quotient, self.z)
            if r != 0:
                raise ValueError("B_0 must be +-z^e to localize at powers of z")
            quotient, e = q, e + 1
        if quotient not in (fmpq_poly([1]), fmpq_poly([-1])):
            raise ValueError("B_0 must be +-z^e to localize at powers of z")
        self.B = rows
        self.e = e
        self.b0_sign = int(quotient[0])

    def _zero(self):
        return (tuple(fmpq_poly() for _ in range(self.rank)), 0)

    def _add(self, u, v):
        (P, k), (Q, m) = u, v
        top = max(k, m)
        zk, zm = self.z ** (top - k), self.z ** (top - m)
        return (tuple(p * zk + q * zm for p, q in zip(P, Q, strict=True)), top)

    def _scale(self, u, factor):
        P, k = u
        return (tuple(factor * p for p in P), k)

    def _ux(self, key, j: int):
        """``U(g_b x^j)`` for ``j >= 0``, from the modular equation for x."""
        table = self._x_tables.setdefault(key, list(self.fundamental[key]))
        while len(table) <= j:
            top = len(table)
            acc = self._zero()
            for t in range(self.d):
                acc = self._add(acc, self._scale(table[top - self.d + t], -self.a[t]))
            table.append(acc)
        return table[j]

    def _uz(self, key, k: int):
        """``U(g_b z^k)`` for any integer k."""
        if k >= 0:
            table = self._z_up.setdefault(key, [])
            while len(table) <= k:
                m = len(table)
                acc = self._zero()
                for j in range(m + 1):
                    term = self._scale(self._ux(key, j), math.comb(m, j) * self.c**j)
                    acc = self._add(acc, term)
                table.append(acc)
            return table[k]
        # z^k = -(1/B_0) sum_{t >= 1} B_t z^(k+t), with B_0 = sign * z^e; the
        # table holds U(z^-1), U(z^-2), ... in order.
        table = self._z_down.setdefault(key, [])
        while len(table) < -k:
            m = -(len(table) + 1)
            acc = self._zero()
            for t in range(1, self.d + 1):
                acc = self._add(acc, self._scale(self._uz(key, m + t), self.B[t]))
            P, e = self._scale(acc, -self.b0_sign)
            table.append((P, e + self.e))
        return table[-k - 1]

    def _apply_one(self, key, P: fmpq_poly, n: int):
        Q = P(fmpq_poly([-1 / self.c, 1 / self.c]))  # P(x) = Q(z)
        acc = self._zero()
        for k in range(Q.degree() + 1):
            t = Q[k]
            if t:
                acc = self._add(acc, self._scale(self._uz(key, k - n), t))
        return acc

    def _apply(self, i, components, n: int):
        acc = self._zero()
        for b, P in enumerate(components):
            if P.degree() >= 0:
                if (i, b) not in self.fundamental:
                    raise KeyError(f"no values given for operator {i!r} on g_{b}")
                acc = self._add(acc, self._apply_one((i, b), P, n))
        return acc

    def _over(self, P, k, K):
        if K >= k:
            return P * self.z ** (K - k)
        q, r = divmod(P, self.z ** (k - K))
        if r != 0:
            raise ValueError(f"the result cannot be written over z^{K}")
        return q

    def apply(self, i, components, n: int, denominator: int | None = None):
        """``U^(i)(sum_b g_b P_b(x) / z^n)`` as ``(components, k)``.

        ``components`` lists the coefficient lists (or dicts) of the P_b. With
        ``denominator=K`` the result is written over ``z^K`` (a ``ValueError``
        if that is not possible); otherwise over the power of z the
        computation produces.
        """
        if len(components) != self.rank:
            raise ValueError(f"expected {self.rank} components")
        P, k = self._apply(i, tuple(_poly(c) for c in components), int(n))
        if denominator is not None:
            K = int(denominator)
            P, k = tuple(self._over(p, k, K) for p in P), K
        return [_python(p) for p in P], k

    def over(self, components, k: int, K: int) -> list:
        """The components of ``sum_b g_b P_b(x) / z^k`` written over ``z^K``."""
        return [_python(self._over(_poly(c), int(k), int(K))) for c in components]


class GenusZeroLocalization(Localization):
    """:class:`Localization` with the single generator 1, for genus 0 curves.

    ``fundamental`` maps each operator label i to the values
    ``U^(i)(x^j) = P_j(x) / z^(k_j)`` for ``0 <= j < d``, given as pairs
    ``(P_j, k_j)``, and :meth:`apply` takes and returns single coefficient
    lists: results are pairs ``(coefficients, k)`` standing for
    ``sum c_r x^r / z^k``.

    Smoot's setting for ``d_2(n)`` modulo powers of 3 on Gamma_0(6), with
    ``z = 1 + 9x``: ``U^(1)(x / z) = (10 x + 144 x^2 + 513 x^3) / z^3``.

    >>> G = GenusZeroLocalization(
    ...     9,
    ...     [[0, -1, -18, -81], [0, -15, -279, -1296], [0, -57, -1080, -5184]],
    ...     {1: [([1], 0), ([0, 19, 360, 1728], 0),
    ...          ([0, 10, 1269, 41904, 585792, 3732480, 8957952], 0)]},
    ... )
    >>> G.apply(1, [0, 1], 1)
    ([0, 10, 144, 513], 3)
    """

    def __init__(self, c, modular_equation, fundamental):
        relations = {
            (i, 0): [([P], k) for P, k in values] for i, values in fundamental.items()
        }
        super().__init__(c, modular_equation, relations, rank=1)

    def apply(self, i, numerator, n: int, denominator: int | None = None):
        """``U^(i)(P(x) / z^n)`` as ``(coefficients, k)``.

        ``numerator`` is the coefficient list (or dict) of P. With
        ``denominator=K`` the result is written over ``z^K``.
        """
        (P,), k = super().apply(i, [numerator], n, denominator)
        return P, k

    def over(self, numerator, k: int, K: int) -> list:
        """The numerator of ``P(x) / z^k`` written over ``z^K``."""
        return super().over([numerator], k, K)[0]
