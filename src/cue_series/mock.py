"""Appell-Lerch sums, Hecke-type double sums, and proofs of mock theta identities.

Notation follows Hickerson and Mortenson, *Hecke-type double sums, Appell-Lerch
sums, and mock theta functions (I)*, Proc. LMS 109 (2014), arXiv:1208.1421
(cited as HM below):

    j(x; q) = (x; q)_oo (q/x; q)_oo (q; q)_oo,
    m(x, q, z) = 1/j(z; q) * sum_r (-1)^r q^(r(r-1)/2) z^r / (1 - q^(r-1) x z),
    f_{a,b,c}(x, y, q) = sum_{sg(r) = sg(s)} sg(r) (-1)^(r+s) x^r y^s
                         q^(a r(r-1)/2 + b r s + c s(s-1)/2),

with ``sg(r) = 1`` for ``r >= 0`` and ``-1`` for ``r < 0``.

Every argument here is a signed power of q, ``+-q^a`` with ``a`` an integer
(a :class:`Mono`); substitute ``q -> q^D`` first if the identity has
fractional powers. An *expression* is a list of :class:`Term`, each a
theta-product coefficient (:class:`Theta`) times 1, an Appell-Lerch sum, a
Hecke-type double sum, or Ramanujan's ``g(x, q)``.

:func:`prove_mock_identity` decides whether an expression is zero. It

1. rewrites Hecke-type sums with HM's Theorem 1.3 and ``g`` with HM's
   Proposition 4.1, so that only Appell-Lerch sums and theta products remain;
2. moves every Appell-Lerch sum to one canonical sum per shadow class, with
   HM's splitting theorem (Theorem 3.5), the functional equations (3.2), and
   the change of z (Theorem 3.3); each step adds theta products;
3. requires the Appell-Lerch sums to cancel, leaving theta identities, one for
   the coefficient of each canonical sum and one for the rest;
4. proves each theta identity by the valence formula on Gamma_1(N)
   (:func:`prove_theta_identity`), with Robins' criterion for modularity.

Every step is an identity between functions, so a successful run is a proof,
modulo the cited theorems. The Hecke-type form of a mock theta function is an
input: it is a theorem from the literature (Andrews' Bailey-pair computations,
for instance), checked numerically here but not proved.

Ramanujan's identity for the third order function
``f(q) = sum q^(n^2) / (-q; q)_n^2 = 4 m(-q, q^3, q) + J_{3,6}^2 / J_1``
(HM (5.3)):

>>> rhs = [appell_lerch(Mono(-1, 1), Mono(1, 3), Mono(1, 1), theta_const(4)),
...        Term(jtheta(Mono(1, 3), Mono(1, 6)) ** 2 / J(1))]
>>> expand(rhs, 8)
1 + q - 2*q^2 + 3*q^3 - 3*q^4 + 3*q^5 - 5*q^6 + 7*q^7 + O(q^8)
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from fractions import Fraction

from .generalized_eta import GeneralizedEtaQuotient
from .series import QSeries

__all__ = [
    "Mono",
    "Theta",
    "Term",
    "J",
    "jtheta",
    "theta_const",
    "appell_lerch",
    "hecke",
    "universal_g",
    "expand",
    "MockProof",
    "ThetaIdentityResult",
    "prove_mock_identity",
    "prove_theta_identity",
    "reduce_expression",
]


# ---------------------------------------------------------------------------
# signed monomials


@dataclass(frozen=True)
class Mono:
    """The signed monomial ``sign * q^exp`` with ``sign = +-1``."""

    sign: int
    exp: int

    def __post_init__(self):
        if self.sign not in (1, -1):
            raise ValueError("sign must be 1 or -1")

    def __mul__(self, other):
        if isinstance(other, Mono):
            return Mono(self.sign * other.sign, self.exp + other.exp)
        return NotImplemented

    def __truediv__(self, other):
        if isinstance(other, Mono):
            return Mono(self.sign * other.sign, self.exp - other.exp)
        return NotImplemented

    def __pow__(self, k: int):
        return Mono(self.sign ** (k % 2), self.exp * k)

    def __neg__(self):
        return Mono(-self.sign, self.exp)

    def inv(self):
        return Mono(self.sign, -self.exp)

    def __repr__(self):
        s = "-" if self.sign < 0 else ""
        return f"{s}q^{self.exp}"


ONE = Mono(1, 0)


def _binom2(n: int) -> int:
    return n * (n - 1) // 2


# ---------------------------------------------------------------------------
# theta products


@dataclass(frozen=True)
class Theta:
    """``c * q^e * prod_{k >= 1} (1 - q^k)^E[k mod M]``, in canonical form.

    ``E`` is a tuple of length ``M``; ``E[0]`` is the exponent for ``k = 0 mod
    M``. Two theta products are equal as functions exactly when their
    canonical forms are equal. ``c == 0`` is the zero product.
    """

    c: Fraction
    e: int = 0
    M: int = 1
    E: tuple = (0,)

    @staticmethod
    def make(c, e=0, M=1, E=None) -> Theta:
        E = tuple(E) if E is not None else (0,) * M
        c = Fraction(c)
        if c == 0:
            return ZERO
        # reduce M to the least period
        for d in sorted(_divisors(M)):
            if all(E[i] == E[i % d] for i in range(M)):
                return Theta(c, int(e), d, tuple(E[:d]))
        return Theta(c, int(e), M, E)

    @property
    def is_zero(self) -> bool:
        return self.c == 0

    @property
    def is_monomial(self) -> bool:
        return all(x == 0 for x in self.E)

    def _lift(self, M: int) -> tuple:
        return tuple(self.E[i % self.M] for i in range(M))

    def shape(self) -> tuple:
        """The function without its constant: ``(e, M, E)``."""
        return (self.e, self.M, self.E)

    def __mul__(self, other):
        if isinstance(other, (int, Fraction)):
            return Theta.make(self.c * other, self.e, self.M, self.E)
        if isinstance(other, Mono):
            return Theta.make(self.c * other.sign, self.e + other.exp, self.M, self.E)
        if self.is_zero or other.is_zero:
            return ZERO
        M = math.lcm(self.M, other.M)
        a, b = self._lift(M), other._lift(M)
        return Theta.make(
            self.c * other.c,
            self.e + other.e,
            M,
            [x + y for x, y in zip(a, b, strict=True)],
        )

    __rmul__ = __mul__

    def inverse(self) -> Theta:
        if self.is_zero:
            raise ZeroDivisionError("theta product is zero")
        return Theta.make(1 / self.c, -self.e, self.M, [-x for x in self.E])

    def __truediv__(self, other):
        if isinstance(other, (int, Fraction)):
            return self * (1 / Fraction(other))
        if isinstance(other, Mono):
            return self * other.inv()
        return self * other.inverse()

    def __pow__(self, k: int):
        if k < 0:
            return self.inverse() ** (-k)
        out = theta_const(1)
        for _ in range(k):
            out = out * self
        return out

    def series(self, prec: int) -> QSeries:
        """The q-expansion through ``O(q^prec)``.

        The product is exp of its logarithm,
        ``-sum_n q^n/n sum_{d | n} d E[d mod M]``, computed as a FLINT power
        series; the coefficients are exact.
        """
        if self.is_zero:
            return QSeries([], 0, prec)
        n = prec - self.e
        if n <= 0:
            return QSeries([], prec, prec)
        coeffs = [x * self.c for x in _euler_product(self.M, self.E, n)]
        return QSeries(coeffs, self.e, prec)

    def to_geq(self) -> tuple[Fraction, int, GeneralizedEtaQuotient]:
        """``(c, offset, G)`` with this product equal to ``c * q^offset * G``."""
        M, E = self.M, self.E
        ex: dict = {}
        for g in range(1, (M + 1) // 2):
            if E[g] != E[M - g]:
                raise ValueError(
                    "theta product is not symmetric; not a generalized eta quotient"
                )
            if E[g]:
                ex[(M, g)] = ex.get((M, g), 0) + E[g]
        if M % 2 == 0 and E[M // 2]:
            # (q^(M/2); q^M) = (q^(M/2); q^(M/2)) / (q^M; q^M)
            ex[(M // 2, 0)] = ex.get((M // 2, 0), 0) + E[M // 2]
            ex[(M, 0)] = ex.get((M, 0), 0) - E[M // 2]
        if E[0]:
            ex[(M, 0)] = ex.get((M, 0), 0) + E[0]
        G = GeneralizedEtaQuotient(ex)
        iota = G.order_at_cusp(math.inf)
        return self.c, Fraction(self.e) - iota, G

    def __repr__(self):
        if self.is_zero:
            return "0"
        fac = [f"(k%{self.M}=={i})^{x}" for i, x in enumerate(self.E) if x]
        return f"{self.c}*q^{self.e}" + ("*prod[" + ",".join(fac) + "]" if fac else "")


ZERO = Theta(Fraction(0))


def _euler_product(M: int, E: tuple, n: int) -> list:
    """Coefficients 0..n-1 of prod_{k>=1} (1 - q^k)^E[k mod M]."""
    from flint import ctx, fmpq, fmpq_series

    if all(x == 0 for x in E):
        return [1] + [0] * (n - 1)
    c = [0] * n
    for d in range(1, n):
        e = E[d % M]
        if e:
            de = d * e
            for k in range(d, n, d):
                c[k] -= de
    old = ctx.cap
    ctx.cap = n
    try:
        L = fmpq_series([fmpq(0)] + [fmpq(c[k], k) for k in range(1, n)])
        S = L.exp()
        out = []
        for k in range(n):
            v = S[k]
            if v.q != 1:
                raise ArithmeticError("non-integral Euler product coefficient")
            out.append(int(v.p))
    finally:
        ctx.cap = old
    return out


def _divisors(n: int):
    return [d for d in range(1, n + 1) if n % d == 0]


def theta_const(c, mono: Mono | None = None) -> Theta:
    """The constant ``c``, times ``mono`` if given."""
    t = Theta.make(c)
    return t * mono if mono is not None else t


def _poch_res(r: int, n: int) -> list:
    """Exponent vector mod n of (q^r; q^n)_oo for 0 < r <= n."""
    E = [0] * n
    E[r % n] += 1
    return E


def _neg_poch(b: int, n: int) -> tuple[int, list]:
    """(-q^b; q^n)_oo = (q^2b; q^2n) / (q^b; q^n) as exponents mod 2n, 0 < b <= n."""
    E = [0] * (2 * n)
    E[(2 * b) % (2 * n)] += 1
    E[b % (2 * n)] -= 1
    E[(b + n) % (2 * n)] -= 1
    return 2 * n, E


def _add(Ea, Ma, Eb, Mb):
    M = math.lcm(Ma, Mb)
    return M, [Ea[i % Ma] + Eb[i % Mb] for i in range(M)]


def jtheta(x: Mono, Q: Mono) -> Theta:
    """``j(x; Q)`` as a canonical theta product (zero when x is a power of Q)."""
    if Q.exp <= 0:
        raise ValueError("the base must be q^n or -q^n with n > 0")
    if Q.sign < 0:
        # j(x; -Q) = j(x; Q^2) j(-Q x; Q^2) / j(Q; Q^4)      (HM (2.4e))
        Qp = Mono(1, Q.exp)
        return jtheta(x, Qp**2) * jtheta(-(Qp * x), Qp**2) / jtheta(Qp, Qp**4)
    n = Q.exp
    a = x.exp
    k, r = divmod(a, n)
    # j(Q^k x0; Q) = (-1)^k Q^(-k(k-1)/2) x0^(-k) j(x0; Q), x0 = sign q^r
    c = (-1) ** k * (x.sign**k)
    e = -n * _binom2(k) - r * k
    if r == 0 and x.sign == 1:
        return ZERO
    if x.sign == 1:
        E = [0] * n
        E[r] += 1
        E[(n - r) % n] += 1
        E[0] += 1
        return Theta.make(c, e, n, E)
    if r == 0:
        # j(-1; Q) = 2 (-Q; Q)^2 (Q; Q)
        M, E = _neg_poch(n, n)
        E = [2 * v for v in E]
        M, E = _add(E, M, [1 if i % n == 0 else 0 for i in range(n)], n)
        return Theta.make(2 * c, e, M, E)
    M1, E1 = _neg_poch(r, n)
    M2, E2 = _neg_poch(n - r, n)
    M, E = _add(E1, M1, E2, M2)
    M, E = _add(E, M, [1] + [0] * (n - 1), n)
    return Theta.make(c, e, M, E)


def J(m: int, Q: Mono = Mono(1, 1)) -> Theta:
    """``J_m = (Q^m; Q^m)_oo`` for the base Q."""
    Qm = Q**m
    return jtheta(Qm, Qm**3)


# ---------------------------------------------------------------------------
# terms and expansions


@dataclass(frozen=True)
class Term:
    """``coeff * kind(args)``; kind is ``"1"``, ``"m"``, ``"f"`` or ``"g"``.

    ``"m"``: ``m(x, Q, z)``, args ``(x, Q, z)``.
    ``"f"``: ``f_{a,b,c}(x, y, Q)``, args ``(a, b, c, x, y, Q)``.
    ``"g"``: ``g(x, Q)``, args ``(x, Q)``.
    """

    coeff: Theta
    kind: str = "1"
    args: tuple = field(default=())

    def scaled(self, t: Theta | Mono | Fraction | int) -> Term:
        return Term(self.coeff * t, self.kind, self.args)


def appell_lerch(x: Mono, Q: Mono, z: Mono, coeff: Theta | None = None) -> Term:
    return Term(coeff if coeff is not None else theta_const(1), "m", (x, Q, z))


def hecke(a, b, c, x: Mono, y: Mono, Q: Mono, coeff: Theta | None = None) -> Term:
    return Term(coeff if coeff is not None else theta_const(1), "f", (a, b, c, x, y, Q))


def universal_g(x: Mono, Q: Mono, coeff: Theta | None = None) -> Term:
    return Term(coeff if coeff is not None else theta_const(1), "g", (x, Q))


def _geometric(sign: int, d: int, prec: int, shift: int) -> dict:
    """Coefficients of q^shift / (1 - sign q^d) through q^prec, as {exp: coeff}."""
    out: dict = {}
    if d > 0:
        k = 0
        while shift + d * k < prec:
            out[shift + d * k] = out.get(shift + d * k, 0) + sign**k
            k += 1
    elif d < 0:
        # 1/(1-w) = -w^-1/(1-w^-1) = -sum_{k>=1} w^-k
        k = 1
        while shift - d * k < prec:
            out[shift - d * k] = out.get(shift - d * k, 0) - sign**k
            k += 1
    else:
        if sign == 1:
            raise ZeroDivisionError("pole in an Appell-Lerch sum")
        out[shift] = out.get(shift, 0) + Fraction(1, 2)
    return out


def _dict_series(d: dict, prec: int) -> QSeries:
    keys = [k for k, v in d.items() if v and k < prec]
    if not keys:
        return QSeries([], prec, prec)
    lo = min(keys)
    return QSeries([d.get(i, 0) for i in range(lo, prec)], lo, prec)


def _m_series(x: Mono, Q: Mono, z: Mono, prec: int) -> QSeries:
    n = Q.exp
    jz = jtheta(z, Q)
    if jz.is_zero:
        raise ZeroDivisionError("j(z; Q) = 0")
    # the theta factor 1/j(z;Q) has leading exponent -jz.e; ask for enough terms
    inner_prec = prec + jz.e
    acc: dict = {}
    r_lo, r_hi = 0, 0

    def term_min(r):
        base = n * _binom2(r) + z.exp * r
        d = n * (r - 1) + x.exp + z.exp
        return base + (0 if d >= 0 else -d)

    while term_min(r_lo - 1) < inner_prec or term_min(r_lo - 1) < term_min(r_lo):
        r_lo -= 1
        if r_lo < -(10**5):
            raise RuntimeError("Appell-Lerch sum does not converge")
    while term_min(r_hi + 1) < inner_prec or term_min(r_hi + 1) < term_min(r_hi):
        r_hi += 1
    for r in range(r_lo, r_hi + 1):
        base = n * _binom2(r) + z.exp * r
        sgn = (-1) ** (r % 2) * Q.sign ** (_binom2(r) % 2) * z.sign ** (r % 2)
        w_sign = Q.sign ** ((r - 1) % 2) * x.sign * z.sign
        d = n * (r - 1) + x.exp + z.exp
        for e, cf in _geometric(w_sign, d, inner_prec, base).items():
            acc[e] = acc.get(e, 0) + sgn * cf
    S = _dict_series(acc, inner_prec)
    return S * jz.inverse().series(prec - min(0, S.valuation) + 1)


def _hecke_series(a, b, c, x: Mono, y: Mono, Q: Mono, prec: int) -> QSeries:
    if Q.sign != 1:
        raise ValueError("expand Hecke sums with a positive base")
    n = Q.exp
    acc: dict = {}

    def ex(r, s):
        return n * (a * _binom2(r) + b * r * s + c * _binom2(s)) + x.exp * r + y.exp * s

    for sgn, rng in ((1, (0, 1)), (-1, (-1, -1))):
        r = rng[0]
        while True:
            # for fixed r, scan s in the same sign region until exponents exceed prec
            s = rng[0]
            any_r = False
            while True:
                e = ex(r, s)
                if e < prec:
                    any_r = True
                    val = (
                        sgn
                        * (-1) ** ((r + s) % 2)
                        * x.sign ** (r % 2)
                        * y.sign ** (s % 2)
                    )
                    acc[e] = acc.get(e, 0) + val
                # stop when the exponent is increasing and beyond prec
                if e >= prec and ex(r, s + rng[1] if rng[1] > 0 else s - 1) >= e:
                    break
                s = s + 1 if sgn > 0 else s - 1
                if abs(s) > 10**5:
                    raise RuntimeError("Hecke sum does not converge")
            if not any_r and ex(r + (1 if sgn > 0 else -1), rng[0]) >= ex(r, rng[0]):
                break
            r = r + 1 if sgn > 0 else r - 1
    return _dict_series(acc, prec)


def _g_series(x: Mono, Q: Mono, prec: int) -> QSeries:
    """g(x, Q) = sum_{n>=0} Q^(n(n+1)) / ((x; Q)_{n+1} (Q/x; Q)_{n+1})."""
    n0 = Q.exp
    total = QSeries([], 0, prec)
    k = 0
    while n0 * k * (k + 1) - 2 * (k + 1) * abs(x.exp) - 10 < prec + 20 * (k + 1):
        num = Mono(Q.sign ** ((k * (k + 1)) % 2), n0 * k * (k + 1))
        S = _dict_series({num.exp: num.sign}, prec + 50)
        for i in range(k + 1):
            for w in (x * Q**i, (Q / x) * Q**i):
                S = S * _dict_series(_geometric(w.sign, w.exp, prec + 50, 0), prec + 50)
        total = total + S.truncate(prec)
        k += 1
        if k > 400:
            break
    return total


def expand(expr, prec: int) -> QSeries:
    """The q-expansion of an expression (list of terms) through ``O(q^prec)``."""
    total = QSeries([], 0, prec)
    for t in expr:
        if t.coeff.is_zero:
            continue
        margin = 0
        if t.kind == "1":
            s = t.coeff.series(prec)
        else:
            # expand the coefficient and the function with some extra room
            margin = 40
            if t.kind == "m":
                f = _m_series(*t.args, prec + margin)
            elif t.kind == "f":
                f = _hecke_series(*t.args, prec + margin)
            elif t.kind == "g":
                f = _g_series(*t.args, prec + margin)
            else:
                raise ValueError(t.kind)
            lo = min(0, f.valuation if f.valuation != math.inf else 0)
            s = (t.coeff.series(prec - lo + margin) * f).truncate(prec)
        total = total + s
    return total


# ---------------------------------------------------------------------------
# rewriting rules (each returns a list of terms equal to the input term)


class PoleError(ValueError):
    pass


def _q_poly(coeff: Theta, monos: list) -> list:
    """coeff * sum of signed monomials, as constant terms."""
    return [Term(coeff * m, "1") for m in monos]


def _m_shift(x: Mono, Q: Mono, k: int):
    """m(Q^k x, Q, z) = sum(P) + C * m(x, Q, z): returns (P monomial list, C)."""
    P: list = []
    C = ONE
    if k > 0:
        for i in range(1, k + 1):
            # m(Q^i x) = 1 - Q^(i-1) x m(Q^(i-1) x)
            y = Q ** (i - 1) * x
            P = [ONE] + [-(y * p) for p in P]
            C = -(y * C)
    elif k < 0:
        for i in range(0, k, -1):
            # m(Q^(i-1) x) = Q y^-1 (1 - m(Q^i x)), y = Q^i x
            y = Q**i * x
            f = Q / y
            P = [f] + [-(f * p) for p in P]
            C = -(f * C)
    return P, C


def _change_z(x: Mono, Q: Mono, z1: Mono, z0: Mono) -> Theta:
    """m(x,Q,z1) - m(x,Q,z0), HM Theorem 3.3."""
    if z1 == z0:
        return ZERO
    num = jtheta(z1 / z0, Q) * jtheta(x * z0 * z1, Q) * (J(1, Q) ** 3) * z0
    if num.is_zero:
        return ZERO
    den = [jtheta(z0, Q), jtheta(z1, Q), jtheta(x * z0, Q), jtheta(x * z1, Q)]
    if any(d.is_zero for d in den):
        raise PoleError(f"change of z hits a pole: x={x}, Q={Q}, z0={z0}, z1={z1}")
    out = num
    for d in den:
        out = out / d
    return out


def _m_split(x: Mono, Q: Mono, z: Mono, k: int, zp: Mono) -> list:
    """HM Theorem 3.5: m(x, Q, z) through m(., Q^(k^2), zp) plus theta products."""
    out = []
    for r in range(k):
        coef = (Q ** (-_binom2(r + 1))) * ((-x) ** r)
        X = -(Q ** (_binom2(k) - k * r)) * ((-x) ** k)
        out.append(appell_lerch(X, Q ** (k * k), zp, theta_const(1, coef)))
    pre_num = J(k, Q) ** 3 * zp
    pre_den = [jtheta(x * z, Q), jtheta(zp, Q ** (k * k))]
    if any(d.is_zero for d in pre_den):
        raise PoleError("split: zero theta in the prefactor")
    for r in range(k):
        num = jtheta(-(Q ** (_binom2(k) + r)) * ((-x) ** k) * z * zp, Q**k) * jtheta(
            Q ** (k * r) * z**k / zp, Q ** (k * k)
        )
        if num.is_zero:
            continue
        den = [
            jtheta(-(Q ** _binom2(k)) * ((-x) ** k) * zp, Q**k),
            jtheta(Q**r * z, Q**k),
        ]
        if any(d.is_zero for d in den):
            raise PoleError("split: zero theta in a denominator")
        t = pre_num * num * ((Q ** _binom2(r)) * ((-(x * z)) ** r))
        for d in pre_den + den:
            t = t / d
        out.append(Term(t, "1"))
    return out


def _g_to_m(x: Mono, Q: Mono) -> list:
    """HM Proposition 4.1.

    g(x, q) = -x^-1 m(q^2 x^-3, q^3, x^2) - x^-2 m(q x^-3, q^3, x^2).
    """
    return [
        appell_lerch(Q**2 / x**3, Q**3, x**2, theta_const(1, -(x.inv()))),
        appell_lerch(Q / x**3, Q**3, x**2, theta_const(1, -(x.inv() ** 2))),
    ]


def _hecke_to_m(a, b, c, x: Mono, y: Mono, Q: Mono) -> list:
    """HM Theorem 1.3 for f_{n,n+p,n} with z0 = z1 = -1."""
    if not (a == c and b > a):
        raise NotImplementedError("only f_{n,n+p,n} (HM Theorem 1.3) is implemented")
    n, p = a, b - a
    if math.gcd(n, p) != 1:
        raise NotImplementedError("HM Theorem 1.3 needs gcd(n, p) = 1")
    out = []
    mone = Mono(-1, 0)
    D = b * b - a * c
    for t in range(a):
        coef = jtheta(Q ** (b * t) * x, Q**a) * (((-y) ** t) * Q ** (c * _binom2(t)))
        X = -(Q ** (a * _binom2(b + 1) - c * _binom2(a + 1) - t * D)) * (
            (-y) ** a / (-x) ** b
        )
        if not coef.is_zero:
            out.append(appell_lerch(X, Q ** (a * D), mone, coef))
    for t in range(c):
        coef = jtheta(Q ** (b * t) * y, Q**c) * (((-x) ** t) * Q ** (a * _binom2(t)))
        X = -(Q ** (c * _binom2(b + 1) - a * _binom2(c + 1) - t * D)) * (
            (-x) ** c / (-y) ** b
        )
        if not coef.is_zero:
            out.append(appell_lerch(X, Q ** (c * D), mone, coef))
    # theta_{n,p} / Jbar_{0, np(2n+p)}
    if (n - 1) % 2:
        raise NotImplementedError("even n in HM Theorem 1.3 is not implemented yet")
    h = (n - 1) // 2
    Jbar = jtheta(mone, Q ** (n * p * (2 * n + p)))
    big = Q ** (p * p * (2 * n + p))
    if (p * (n + p)) % 2:
        raise NotImplementedError("p(n+p) odd needs half-integer powers")
    half = p * (n + p) // 2
    for r in range(p):
        for s in range(p):
            R, S = r - h, s + (n + 1) // 2
            mono = (
                Q ** (n * _binom2(R) + (n + p) * R * S + n * _binom2(S))
                * ((-x) ** R)
                * ((-y) ** S)
            )
            num = (
                J(1, big) ** 3
                * jtheta(-(Q ** (n * p * (s - r))) * x**n / y**n, Q ** (n * p * p))
                * jtheta(
                    Q ** (p * (2 * n + p) * (r + s) + p * (n + p)) * x**p * y**p, big
                )
            )
            if num.is_zero:
                continue
            den = [
                jtheta(
                    Q ** (p * (2 * n + p) * r + half) * ((-y) ** (n + p)) / ((-x) ** n),
                    big,
                ),
                jtheta(
                    Q ** (p * (2 * n + p) * s + half) * ((-x) ** (n + p)) / ((-y) ** n),
                    big,
                ),
                Jbar,
            ]
            if any(d.is_zero for d in den):
                raise PoleError(
                    "HM Theorem 1.3: x, y are not generic (theta denominator vanishes)"
                )
            tq = num * mono
            for d in den:
                tq = tq / d
            out.append(Term(tq, "1"))
    return out


# ---------------------------------------------------------------------------
# canonical reduction


def _squarefree_part(n: int) -> int:
    s, d = 1, 2
    m = n
    while d * d <= m:
        while m % (d * d) == 0:
            m //= d * d
        if m % d == 0:
            s *= d
            m //= d
        d += 1
    return s * m


def _isqrt_exact(n: int) -> int:
    r = math.isqrt(n)
    if r * r != n:
        raise ValueError(f"{n} is not a square")
    return r


_Z_CANDIDATES = (
    [Mono(-1, 0)]
    + [Mono(s, e) for e in range(1, 12) for s in (-1, 1)]
    + [Mono(s, -e) for e in range(1, 12) for s in (-1, 1)]
)


def _safe_z(x: Mono, Q: Mono, avoid=()):
    for z in _Z_CANDIDATES:
        if z in avoid:
            continue
        if not jtheta(z, Q).is_zero and not jtheta(x * z, Q).is_zero:
            yield z


def _to_positive_base(term: Term) -> list:
    x, Q, z = term.args
    if Q.sign > 0:
        return [term]
    # split with k = 2 (valid for any base, here -Q) to reach Q^4 > 0
    for zp in _Z_CANDIDATES:
        for znew in [z] + list(_safe_z(x, Q)):
            try:
                pre = []
                if znew != z:
                    pre = [Term(term.coeff * _change_z(x, Q, z, znew), "1")]
                parts = _m_split(x, Q, znew, 2, zp)
                return pre + [p.scaled(term.coeff) for p in parts]
            except PoleError:
                continue
    raise PoleError("could not move an Appell-Lerch sum to a positive base")


def _lift_to(term: Term, N: int) -> list:
    """Split m(x, q^n, z) to the base q^N (N/n a square)."""
    x, Q, z = term.args
    n = Q.exp
    if n == N:
        return [term]
    k = _isqrt_exact(N // n)
    for zp in _Z_CANDIDATES:
        for znew in [z] + list(_safe_z(x, Q)):
            try:
                pre = []
                if znew != z:
                    pre = [Term(term.coeff * _change_z(x, Q, z, znew), "1")]
                parts = _m_split(x, Q, znew, k, zp)
                return pre + [p.scaled(term.coeff) for p in parts]
            except PoleError:
                continue
    raise PoleError("could not split an Appell-Lerch sum")


def _normalize_top(term: Term) -> list:
    """At the top base: canonical x and z, or a theta product if the sum is one."""
    x, Q, z = term.args
    N = Q.exp
    out = []
    coeff = term.coeff
    # flip if needed: m(x,Q,z) = x^-1 m(x^-1, Q, z^-1)
    a = x.exp % N
    if 2 * a > N:
        coeff = coeff * x.inv()
        x, z = x.inv(), z.inv()
    # shift x = Q^k x0
    x0 = Mono(x.sign, x.exp % N)
    k = (x.exp - x0.exp) // N
    P, C = _m_shift(x0, Q, k)
    out += _q_poly(coeff, P)
    coeff = coeff * C
    x = x0
    # self-flip classes: x = -1, or x = +-q^(N/2): m is a theta product
    self_flip = (x.sign == -1 and x.exp == 0) or (2 * x.exp == N)
    z0 = next(_safe_z(x, Q))
    out.append(Term(coeff * _change_z(x, Q, z, z0), "1"))
    if not self_flip:
        out.append(appell_lerch(x, Q, z0, coeff))
        return out
    # m(x,z0) = x^-1 m(x^-1, z0^-1); x^-1 = Q^kk x;  m(x^-1,z0^-1) = P' + C' m(x, z0^-1)
    xi = x.inv()
    kk = (xi.exp - x.exp) // N
    P2, C2 = _m_shift(x, Q, kk)
    # m(x, z0^-1) = m(x, z0) + change
    ch = _change_z(x, Q, z0.inv(), z0)
    B = x.inv() * C2
    if B.exp != 0:
        raise AssertionError("self-flip coefficient is not constant")
    denom = 1 - B.sign
    if denom == 0:
        out.append(appell_lerch(x, Q, z0, coeff))
        return out
    rest = [Term(theta_const(1, x.inv() * p), "1") for p in P2]
    rest.append(Term(ch * (x.inv() * C2), "1"))
    for t in rest:
        out.append(Term(t.coeff * coeff / Fraction(denom), "1"))
    return out


def reduce_expression(expr) -> tuple[dict, list]:
    """Rewrite an expression as canonical Appell-Lerch sums plus theta products.

    Returns ``(mock, theta)``: ``mock`` maps each canonical ``(x, Q, z0)`` to
    the list of theta-product coefficients multiplying it, and ``theta`` is
    the list of remaining theta products (all terms of kind ``"1"``).
    """
    work: list = []
    for t in expr:
        if t.coeff.is_zero:
            continue
        if t.kind == "f":
            work += [p.scaled(t.coeff) for p in _hecke_to_m(*t.args)]
        elif t.kind == "g":
            work += [p.scaled(t.coeff) for p in _g_to_m(*t.args)]
        else:
            work.append(t)
    stage = []
    for t in work:
        stage += _to_positive_base(t) if t.kind == "m" else [t]
    # group bases by squarefree class and lift each class to a common top base
    classes: dict = {}
    for t in stage:
        if t.kind == "m":
            n = t.args[1].exp
            s = _squarefree_part(n)
            classes.setdefault(s, []).append(_isqrt_exact(n // s))
    top = {s: s * math.lcm(*ks) ** 2 for s, ks in classes.items()}
    lifted = []
    for t in stage:
        if t.kind == "m":
            n = t.args[1].exp
            lifted += _lift_to(t, top[_squarefree_part(n)])
        else:
            lifted.append(t)
    mock: dict = {}
    theta: list = []
    for t in lifted:
        if t.kind != "m":
            theta.append(t.coeff)
            continue
        for u in _normalize_top(t):
            if u.kind == "m":
                mock.setdefault(u.args, []).append(u.coeff)
            elif not u.coeff.is_zero:
                theta.append(u.coeff)
    return mock, theta


def _combine(thetas: list) -> list:
    """Add theta products with the same shape; drop zeros."""
    acc: dict = {}
    for t in thetas:
        if t.is_zero:
            continue
        acc[t.shape()] = acc.get(t.shape(), 0) + t.c
    return [Theta.make(c, *shape) for shape, c in acc.items() if c]


# ---------------------------------------------------------------------------
# proving


@dataclass
class ThetaIdentityResult:
    terms: list
    holds: bool
    detail: object = None
    reason: str = ""


def _robins_modular(G: GeneralizedEtaQuotient, N: int) -> bool:
    """Robins' sufficient condition for a modular function on Gamma_1(N).

    S. Robins, Generalized Dedekind eta-products, Contemp. Math. 166 (1994),
    Theorem 3: with eta(delta tau)^r counted as eta_{delta,0}^{r/2}, the
    product is a modular function on Gamma_1(N) if it has weight 0,
    sum delta P_2(g/delta) r = 0 mod 2 and sum (N/delta) P_2(0) r = 0 mod 2.
    """
    from .generalized_eta import _p2

    if G.weight != 0 or any(N % d for d, _ in G.exponents):
        return False
    s1 = s2 = Fraction(0)
    for (d, g), r in G.exponents.items():
        rp = Fraction(r, 2) if g == 0 else Fraction(r)
        s1 += d * _p2(Fraction(g, d)) * rp
        s2 += Fraction(N, d) * _p2(Fraction(0)) * rp
    return s1 % 2 == 0 and s2 % 2 == 0


def prove_theta_identity(thetas: list, max_multiple: int = 8) -> ThetaIdentityResult:
    """Prove that a sum of theta products is zero, by the valence formula on Gamma_1(N).

    Dividing by the first term makes every term a generalized eta quotient
    of weight 0. A level N where all of them are modular functions is found
    with Robins' criterion (checked exactly with
    :meth:`GeneralizedEtaQuotient.is_modular` when that fails). At each cusp
    other than infinity the sum has order at least the least order of its
    terms; if the sum is not zero, its order at infinity is at most minus the
    total, so it is zero once its expansion vanishes that far.
    """
    from .gamma1 import gamma1_cusps

    terms = _combine(thetas)
    if not terms:
        return ThetaIdentityResult([], True, None, "trivially zero")
    if len(terms) == 1:
        return ThetaIdentityResult(terms, False, None, "a single nonzero theta product")
    conv = [t.to_geq() for t in terms]
    c0, off0, G0 = conv[0]
    ratios = []
    for c, off, G in conv:
        if off != off0:
            return ThetaIdentityResult(
                terms,
                False,
                None,
                "terms differ by a power of q (not one modular function)",
            )
        ratios.append((Fraction(c) / Fraction(c0), G / G0))
    if any(G.weight != 0 for _, G in ratios):
        return ThetaIdentityResult(terms, False, None, "terms have different weights")
    base = math.lcm(1, *(d for _, G in ratios for d, _ in G.exponents))
    level = None
    for k in range(1, max_multiple + 1):
        if all(_robins_modular(G, base * k) for _, G in ratios):
            level = base * k
            break
    if level is None:
        for k in range(1, max_multiple + 1):
            if all(G.is_modular(base * k) for _, G in ratios):
                level = base * k
                break
    if level is None:
        return ThetaIdentityResult(terms, False, None, "no common Gamma_1(N) found")
    cusps = gamma1_cusps(level)
    cusp_orders = {
        cu: min(G.order_at_cusp(cu, level) for _, G in ratios) for cu in cusps
    }
    bound = -sum(o for cu, o in cusp_orders.items() if cu != math.inf)
    # the ratio sum vanishes past `bound` iff the theta sum vanishes past
    # bound + e, where q^e is the leading power of the first term
    prec = math.floor(bound) + 1 + terms[0].e
    total = QSeries([], 0, prec)
    for t in terms:
        total = total + t.series(prec)
    holds = total.is_zero()
    detail = {
        "level": level,
        "bound": Fraction(bound),
        "checked_to": prec,
        "cusps": len(cusps),
    }
    return ThetaIdentityResult(
        terms, holds, detail, f"valence formula on Gamma_1({level}), bound {bound}"
    )


@dataclass
class MockProof:
    """The outcome of :func:`prove_mock_identity`."""

    holds: bool
    mock_remaining: dict
    theta_results: list
    numerical_order: object = None

    def __bool__(self):
        return self.holds

    def summary(self) -> str:
        lines = [f"holds: {self.holds}"]
        if self.mock_remaining:
            lines.append(
                f"Appell-Lerch sums that did not cancel: {list(self.mock_remaining)}"
            )
        for i, r in enumerate(self.theta_results):
            lines.append(
                f"theta identity {i}: {len(r.terms)} terms, holds={r.holds}, {r.reason}"
            )
        return "\n".join(lines)


def prove_mock_identity(expr, check_prec: int = 200) -> MockProof:
    """Decide whether an expression (list of terms) is identically zero.

    The proof reduces the expression with :func:`reduce_expression`. For
    every canonical Appell-Lerch sum the coefficients must sum to zero, which
    is a theta identity; the theta products left over form one more. Each
    theta identity is proved with the valence formula on Gamma_1(N).
    """
    num = expand(expr, check_prec)
    numerical_zero = num.is_zero()
    mock, theta = reduce_expression(expr)
    results = []
    remaining = {}
    for key, coeffs in mock.items():
        cs = _combine(coeffs)
        if not cs:
            continue
        r = prove_theta_identity(cs)
        results.append(r)
        if not r.holds:
            remaining[key] = cs
    results.append(prove_theta_identity(theta))
    holds = numerical_zero and not remaining and all(r.holds for r in results)
    return MockProof(
        holds, remaining, results, None if numerical_zero else num.valuation
    )
