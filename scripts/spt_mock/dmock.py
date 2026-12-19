"""Appell-Lerch sums m(x,q,z), their x-derivatives Dm = x d/dx m, and Lambert series.

Extends cue_series.mock (Hickerson-Mortenson notation) with

    Dm(x, Q, z) = x d/dx m(x, Q, z),
    L(y, Q)     = y d/dy log j(y; Q),
    E(y, Q)     = L(y, Q) + r/N - 1/2   for y = +-q^r, Q = q^N, 0 < r < N/2.

Every rewriting rule is an identity of meromorphic functions of x and z (the
HM functional equations and change of z, differentiated in x), so a reduction
is an identity of q-series.  A term is (coeff: Theta, kind, args) with kind in
"1", "m", "Dm", "L", "E".
"""
from __future__ import annotations

import math
import sys
from fractions import Fraction

sys.path.insert(0, "src")
from cue_series import QSeries  # noqa: E402
from cue_series.mock import (  # noqa: E402
    ONE,
    Mono,
    Theta,
    J,
    _change_z,
    _dict_series,
    _m_series,
    _safe_z,
    jtheta,
    theta_const,
)

# ---------------------------------------------------------------------------
# helpers


def scale_theta(t: Theta, D: int) -> Theta:
    """t(q^D)."""
    if t.is_zero:
        return t
    M = t.M * D
    E = [0] * M
    for i in range(t.M):
        E[i * D] = t.E[i]
    return Theta.make(t.c, t.e * D, M, E)


def mono_theta(m: Mono, c=1) -> Theta:
    return theta_const(c, m)


# ---------------------------------------------------------------------------
# A_{b,c} as Appell-Lerch sums


def appell_A(b: int, c: int, ell: int, D: int = 1) -> list:
    """Terms equal to A_{b,c}(q^D), ell*m + c != 0 for all m (c not = 0 mod ell).

    A_{b,c}(q) = sum_m (-1)^m q^(ell m(3m+1)/2 + b m) / (1 - q^(ell m + c))^2
               = sum_{s=0}^{2} z^s [(1+s) S_s(w) + 3 w dS_s/dw],   z = q^c, w = z^3,
    S_s(w) = sum_m (-1)^m Q3^(m(m+1)/2) y_s^m / (1 - w Q3^m),  Q3 = q^(3 ell),
    y_s = q^(b + ell s - ell).
    """
    assert c % ell != 0
    Q3 = Mono(1, 3 * ell * D)
    w = Mono(1, 3 * c * D)
    out = []
    for s in range(3):
        y = Mono(1, (b + ell * s - ell) * D)
        zs = Mono(1, c * s * D)
        if y.exp % Q3.exp == 0:
            k = y.exp // Q3.exp
            # S = (-1)^k Q3^(-k(k+1)/2) J1^3 / j(w Q3^-k);  w S' = -S L(w Q3^-k)
            arg = w * Q3 ** (-k)
            S = J(1, Q3) ** 3 / jtheta(arg, Q3) * (-1 if k % 2 else 1) * (Q3 ** (-(k * (k + 1) // 2)))
            S = S * zs
            out.append((S * (1 + s), "1", ()))
            out.append((S * (-3), "L", (arg, Q3)))
        else:
            # S = -(1/y) j(y;Q3) m(w/y, Q3, y)
            th = jtheta(y, Q3) * y.inv() * (-1) * zs
            out.append((th * (1 + s), "m", (w / y, Q3, y)))
            out.append((th * 3, "Dm", (w / y, Q3, y)))
    return out


# ---------------------------------------------------------------------------
# normalization


def _canon_z(x0: Mono, Q: Mono) -> Mono:
    return next(_safe_z(x0, Q))


def _shift_poly(x0: Mono, Q: Mono, k: int):
    """m(Q^k x0) = sum_P c x0^deg + C m(x0), tracking x0-degrees.

    Returns (P, C), P a list of (Mono, deg), C = (Mono, deg); Monos include x0^deg.
    """
    P: list = []
    C = (ONE, 0)
    if k > 0:
        for i in range(1, k + 1):
            # m(Q^i x) = 1 - Q^(i-1) x m(Q^(i-1) x)
            y = Q ** (i - 1) * x0
            P = [(ONE, 0)] + [(-(y * p), d + 1) for p, d in P]
            C = (-(y * C[0]), C[1] + 1)
    elif k < 0:
        for i in range(0, k, -1):
            # m(Q^(i-1) x) = y'^-1 - y'^-1 m(Q^i x), y' = Q^(i-1) x
            yp = Q ** (i - 1) * x0
            f = yp.inv()
            P = [(f, -1)] + [(-(f * p), d - 1) for p, d in P]
            C = (-(f * C[0]), C[1] - 1)
    return P, C


def normalize(terms: list) -> dict:
    """Rewrite terms as canonical m, Dm, E plus theta products.

    Returns {key: [Theta,...]} with keys ("m", x0, Q, z0), ("Dm", x0, Q, z0),
    ("E", y0, Q) and ("1",).
    """
    out: dict = {}

    def add(key, th):
        if not th.is_zero:
            out.setdefault(key, []).append(th)

    stack = list(terms)
    while stack:
        coeff, kind, args = stack.pop()
        if coeff.is_zero:
            continue
        if kind == "1":
            add(("1",), coeff)
            continue
        if kind in ("m", "Dm"):
            x, Q, z = args
            N = Q.exp
            a = x.exp % N
            if 2 * a > N:
                xi, zi = x.inv(), z.inv()
                if kind == "m":
                    # m(x,z) = x^-1 m(1/x, 1/z)
                    stack.append((coeff * xi, "m", (xi, Q, zi)))
                else:
                    # Dm(x,z) = -x^-1 m(1/x,1/z) - x^-1 Dm(1/x,1/z)
                    stack.append((coeff * xi * (-1), "m", (xi, Q, zi)))
                    stack.append((coeff * xi * (-1), "Dm", (xi, Q, zi)))
                continue
            x0 = Mono(x.sign, a)
            k = (x.exp - a) // N
            if k != 0:
                P, (Cm, Cd) = _shift_poly(x0, Q, k)
                if kind == "m":
                    for p, _ in P:
                        stack.append((coeff * p, "1", ()))
                    stack.append((coeff * Cm, "m", (x0, Q, z)))
                else:
                    for p, d in P:
                        if d:
                            stack.append((coeff * p * d, "1", ()))
                    if Cd:
                        stack.append((coeff * Cm * Cd, "m", (x0, Q, z)))
                    stack.append((coeff * Cm, "Dm", (x0, Q, z)))
                continue
            z0 = _canon_z(x0, Q)
            if z != z0:
                Th = _change_z(x0, Q, z, z0)  # m(x0,z) - m(x0,z0)
                if kind == "m":
                    stack.append((coeff * Th, "1", ()))
                else:
                    tz = coeff * Th
                    if not tz.is_zero:
                        stack.append((tz, "L", (x0 * z * z0, Q)))
                        stack.append((tz * (-1), "L", (x0 * z0, Q)))
                        stack.append((tz * (-1), "L", (x0 * z, Q)))
            add((kind, x0, Q, z0), coeff)
            continue
        if kind == "L":
            y, Q = args
            N = Q.exp
            k, r = divmod(y.exp, N)
            # L(Q^k y0) = L(y0) - k
            if k:
                add(("1",), coeff * (-k))
            s = y.sign
            if r == 0:
                if s == 1:
                    raise ZeroDivisionError("L(1) is a pole")
                add(("1",), coeff * Fraction(1, 2))
                continue
            if 2 * r == N:
                continue
            if 2 * r > N:
                coeff = coeff * (-1)
                r = N - r
            # L(s q^r) = E(s q^r) + 1/2 - r/N
            add(("1",), coeff * (Fraction(1, 2) - Fraction(r, N)))
            add(("E", Mono(s, r), Q), coeff)
            continue
        raise ValueError(kind)
    return out


# ---------------------------------------------------------------------------
# expansions


def _dgeom(sign: int, d: int, prec: int, shift: int) -> dict:
    """q^shift * w/(1-w)^2 with w = sign q^d, as {exp: coeff}."""
    out: dict = {}
    if d == 0:
        if sign == 1:
            raise ZeroDivisionError
        out[shift] = Fraction(-1, 4)
        return out
    dd = abs(d)
    k = 1
    while shift + dd * k < prec:
        out[shift + dd * k] = out.get(shift + dd * k, 0) + k * sign**k
        k += 1
    return out


def Dm_series(x: Mono, Q: Mono, z: Mono, prec: int) -> QSeries:
    """x d/dx m(x,Q,z) = 1/j(z) sum_r (-1)^r Q^(r(r-1)/2) z^r w/(1-w)^2, w = Q^(r-1) x z."""
    assert Q.sign == 1
    n = Q.exp
    jz = jtheta(z, Q)
    inner = prec + jz.e + 5
    acc: dict = {}

    def tmin(r):
        base = n * (r * (r - 1) // 2) + z.exp * r
        d = n * (r - 1) + x.exp + z.exp
        return base + abs(d)

    r_lo = r_hi = 0
    while tmin(r_lo - 1) < inner or tmin(r_lo - 1) < tmin(r_lo):
        r_lo -= 1
    while tmin(r_hi + 1) < inner or tmin(r_hi + 1) < tmin(r_hi):
        r_hi += 1
    for r in range(r_lo, r_hi + 1):
        base = n * (r * (r - 1) // 2) + z.exp * r
        sgn = (-1) ** (r % 2) * z.sign ** (r % 2)
        wsign = x.sign * z.sign
        d = n * (r - 1) + x.exp + z.exp
        for e, cf in _dgeom(wsign, d, inner, base).items():
            acc[e] = acc.get(e, 0) + sgn * cf
    S = _dict_series(acc, inner)
    return (S * jz.inverse().series(prec - min(0, S.valuation) + 1)).truncate(prec)


def L_series(y: Mono, Q: Mono, prec: int) -> QSeries:
    """y d/dy log j(y;Q) = -sum_{n>=0} yQ^n/(1-yQ^n) + sum_{n>=1} (Q^n/y)/(1-Q^n/y)."""
    n = Q.exp
    acc: dict = {}

    def geo(sign, d, sh):  # sign q^d / (1 - sign q^d) * q^sh... returns w/(1-w)
        res = {}
        if d > 0:
            k = 1
            while d * k < prec:
                res[d * k] = res.get(d * k, 0) + sign**k
                k += 1
        elif d < 0:
            # w/(1-w) = -1 - (1/w)/(1-1/w)
            res[0] = res.get(0, 0) - 1
            k = 1
            while -d * k < prec:
                res[-d * k] = res.get(-d * k, 0) - sign**k
                k += 1
        else:
            if sign == 1:
                raise ZeroDivisionError
            res[0] = Fraction(-1, 2)
        return res

    i = 0
    while True:
        d = y.exp + n * i
        if d >= prec:
            break
        for e, c in geo(y.sign, d, 0).items():
            acc[e] = acc.get(e, 0) - c
        i += 1
    i = 1
    while True:
        d = n * i - y.exp
        if d >= prec:
            break
        for e, c in geo(y.sign, d, 0).items():
            acc[e] = acc.get(e, 0) + c
        i += 1
    # terms with large negative d (y.exp very negative) are not handled
    assert y.exp > -n * 50
    return _dict_series(acc, prec)


def E_series(y: Mono, Q: Mono, prec: int) -> QSeries:
    r = y.exp
    return L_series(y, Q, prec) + QSeries([Fraction(r, Q.exp) - Fraction(1, 2)], 0, prec)


def expand_terms(terms: list, prec: int) -> QSeries:
    total = QSeries([], 0, prec)
    margin = 30
    for coeff, kind, args in terms:
        if coeff.is_zero:
            continue
        if kind == "1":
            total = total + coeff.series(prec)
            continue
        if kind == "m":
            f = _m_series(*args, prec + margin)
        elif kind == "Dm":
            f = Dm_series(*args, prec + margin)
        elif kind == "L":
            f = L_series(*args, prec + margin)
        elif kind == "E":
            f = E_series(*args, prec + margin)
        else:
            raise ValueError(kind)
        lo = min(0, f.valuation if f.valuation != math.inf else 0)
        total = total + (coeff.series(prec - lo + margin) * f).truncate(prec)
    return total


def expand_normal(nf: dict, prec: int) -> QSeries:
    terms = []
    for key, ths in nf.items():
        for th in ths:
            if key[0] == "1":
                terms.append((th, "1", ()))
            elif key[0] in ("m", "Dm"):
                terms.append((th, key[0], key[1:]))
            else:
                terms.append((th, "E", key[1:]))
    return expand_terms(terms, prec)


def combine(ths: list) -> list:
    acc: dict = {}
    for t in ths:
        if t.is_zero:
            continue
        acc[t.shape()] = acc.get(t.shape(), 0) + t.c
    return [Theta.make(c, *sh) for sh, c in acc.items() if c]
