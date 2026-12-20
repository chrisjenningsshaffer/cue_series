"""Dyson's rank at an arbitrary root of unity: exact data and the circle-method principal parts.

A(l/u; n) is the coefficient of q^n in R(zeta_u^l; q).  Everything here is for an
arbitrary modulus u >= 2 (odd, even, divisible by 3, composite).

Principal parts (derived in RESULTS.md, Section 3).  Write tau = (h + i z)/k, alpha = l/u,
s = sin(pi alpha), and

    G(tau) = (q;q)_oo R(zeta; q) = sum_{n in Z} (-1)^n q^{3n^2/2} g(n tau),
    g(w) = s^2 cos(pi w) / (s^2 - sin^2(pi w)).

Then, as z -> 0 in Re z > 0,

    R(zeta; q) = omega_{h,k} e^{-pi z/(12k)} z^{-1/2} sum_j c_j e^{2 pi delta_j/(k z)} + (bounded
                 by |z|^{-1/2} times a non-growing function),

where the pairs (c_j, delta_j), delta_j > 0, are returned by principal_parts(l, u, h, k).
Nothing in them depends on a choice of h'.
"""

from __future__ import annotations

import math
import cmath
from fractions import Fraction
from functools import lru_cache

# ---------------------------------------------------------------------------
# exact coefficients
# ---------------------------------------------------------------------------

PMAX = 4000


@lru_cache(maxsize=None)
def _ptable(nmax: int) -> tuple[int, ...]:
    p = [0] * (nmax + 1)
    p[0] = 1
    for n in range(1, nmax + 1):
        s = 0
        k = 1
        while True:
            g1 = k * (3 * k - 1) // 2
            if g1 > n:
                break
            sign = 1 if k % 2 else -1
            s += sign * p[n - g1]
            g2 = k * (3 * k + 1) // 2
            if g2 <= n:
                s += sign * p[n - g2]
            k += 1
        p[n] = s
    return tuple(p)


def p(n: int) -> int:
    if n < 0:
        return 0
    return _ptable(max(PMAX, n))[n]


def N(m: int, n: int) -> int:
    """N(m, n), n >= 1, via the finite pentagonal-type sum."""
    m = abs(m)
    s = 0
    k = 1
    while k * (3 * k - 1) // 2 + m * k <= n:
        sign = 1 if k % 2 else -1
        s += sign * (p(n - k * (3 * k - 1) // 2 - m * k) - p(n - k * (3 * k + 1) // 2 - m * k))
        k += 1
    return s


@lru_cache(maxsize=None)
def Nmod(u: int, n: int) -> tuple[int, ...]:
    """(N(a, u; n))_{a mod u} for n >= 1."""
    out = [0] * u
    for m in range(-n, n + 1):
        out[m % u] += N(m, n)
    return tuple(out)


def A_exact(l: int, u: int, n: int, mp=None):
    """A(l/u; n) = sum_a N(a,u;n) cos(2 pi a l/u) (real).  Returns mpf if mp given."""
    v = Nmod(u, n)
    if mp is None:
        return sum(v[a] * math.cos(2 * math.pi * a * l / u) for a in range(u))
    return mp.fsum(v[a] * mp.cos(2 * mp.pi * a * l / u) for a in range(u))


# ---------------------------------------------------------------------------
# Dedekind sums and the eta multiplier
# ---------------------------------------------------------------------------


def dedekind_s(h: int, k: int) -> Fraction:
    """s(h,k) = sum_{r=1}^{k-1} (r/k)((hr/k)) via reciprocity."""
    h %= k
    if h == 0:
        return Fraction(0)
    s = Fraction(0)
    sign = 1
    a, b = h, k
    # s(a,b) + s(b,a) = -1/4 + (a/b + b/a + 1/(ab))/12
    while a != 0:
        s += sign * (Fraction(-1, 4) + Fraction(a * a + b * b + 1, 12 * a * b))
        sign = -sign
        a, b = b % a, a
    # loop computed s(h,k) = sum of reciprocity terms ending with s(0, 1)=0
    return s


def _dedekind_s_brute(h: int, k: int) -> Fraction:
    def saw(x: Fraction) -> Fraction:
        if x.denominator == 1:
            return Fraction(0)
        return x - math.floor(x) - Fraction(1, 2)

    return sum((saw(Fraction(r, k)) * saw(Fraction(h * r, k)) for r in range(1, k)), Fraction(0))


def omega(h: int, k: int) -> complex:
    return cmath.exp(1j * math.pi * float(dedekind_s(h, k)))


# ---------------------------------------------------------------------------
# principal parts at the cusp h/k
# ---------------------------------------------------------------------------


def principal_parts_data(l: int, u: int, h: int, k: int):
    """Exact data of the principal part at h/k.

    Returns a list of (A, phase, nu_sin, delta):  c = A * s * e(phase) / (sin(pi nu_sin/k) if nu_sin else 1)
    with A a rational number, phase a Fraction, s = sin(pi l/u), delta > 0 a Fraction.

    Residues of g(h nu/k - t/k) e^{(pi/kz)(3t^2 - (2n+1)t)} at the poles
    t = h nu - k(j + sigma alpha), 0 <= t <= (2n+1)/6, half weight at t = 0.
    """
    alpha = Fraction(l, u)
    kal = k * alpha
    beta = kal - math.floor(kal)
    hinv = pow(h, -1, k) if k > 1 else 0
    out = []

    def nu_j(M_t: Fraction):
        assert M_t.denominator == 1
        M0 = int(M_t)
        nu = (hinv * M0) % k if k > 1 else 0
        j = Fraction(h * nu - M0, k)
        assert j.denominator == 1
        return nu, int(j)

    if beta == 0:
        # t = 0 poles, both signs, n-sum by Abel summation: sum_n e(-(2n+1)nu/2k) = 1/(2i sin(pi nu/k)),
        # half weight.  c = 2(-sigma s)(-1)^{nu+j} e(3h nu^2/2k) * 1/(2i sin) * 1/2
        #                 = (-sigma/2) s (-1)^{nu+j} e(3h nu^2/2k - 1/4) / sin(pi nu/k)
        for sigma in (1, -1):
            nu, j = nu_j(sigma * kal)
            assert nu != 0
            A = Fraction(-sigma, 2) * (-1) ** ((nu + j) % 2)
            out.append((A, Fraction(3 * h * nu * nu, 2 * k) - Fraction(1, 4), nu, Fraction(1, 24)))
    else:
        cands = []
        if beta < Fraction(1, 6):
            cands.append((beta, -1))
        if beta > Fraction(5, 6):
            cands.append((1 - beta, 1))
        for t, sigma in cands:
            nu, j = nu_j(t + sigma * kal)
            n = 0
            while True:
                delta = (36 * t * t - 12 * (2 * n + 1) * t + 1) / 24
                if delta <= 0:
                    break
                A = Fraction(-2 * sigma) * (-1) ** ((nu + j) % 2)
                out.append((A, Fraction(3 * h * nu * nu - (2 * n + 1) * nu, 2 * k), None, delta))
                n += 1
    return out


def principal_parts(l: int, u: int, h: int, k: int):
    """List of (c, delta) in double precision."""
    s = math.sin(math.pi * l / u)
    res = []
    for A, ph, nus, d in principal_parts_data(l, u, h, k):
        c = float(A) * s * cmath.exp(2j * math.pi * float(ph % 1))
        if nus is not None:
            c /= math.sin(math.pi * nus / k)
        res.append((c, d))
    return res


# ---------------------------------------------------------------------------
# the (conjectural for general u) exact formula
# ---------------------------------------------------------------------------


def kterm(l: int, u: int, n: int, k: int, mp=None):
    """k-th term T_k of the Rademacher-type series for A(l/u; n).

    T_k = (2 pi / k) sum_h omega_{h,k} e(-n h/k) sum_j c_j (delta_j/n_)^{1/4} I_{1/2}(4 pi sqrt(delta_j n_)/k),
    n_ = n - 1/24, I_{1/2}(X) = sqrt(2/(pi X)) sinh X.
    """
    nn = Fraction(24 * n - 1, 24)
    tot = 0j
    if mp is None:
        for h in range(k):
            if math.gcd(h, k) != 1:
                continue
            pp = principal_parts(l, u, h, k)
            if not pp:
                continue
            w = omega(h, k) * cmath.exp(-2j * math.pi * n * h / k)
            for c, d in pp:
                X = 4 * math.pi * math.sqrt(float(d * nn)) / k
                tot += w * c * (float(d / nn)) ** 0.25 * math.sqrt(2 / (math.pi * X)) * math.sinh(X)
        return (2 * math.pi / k * tot).real, (2 * math.pi / k * tot).imag
    tot = mp.mpc(0)
    s = mp.sin(mp.pi * l / u)
    for h in range(k):
        if math.gcd(h, k) != 1:
            continue
        pp = principal_parts_data(l, u, h, k)
        if not pp:
            continue
        sd = dedekind_s(h, k)
        w = mp.expj(mp.pi * mp.mpf(sd.numerator) / sd.denominator) * mp.expj(-2 * mp.pi * mp.mpf(n * h % k) / k)
        for A, ph, nus, d in pp:
            ph = ph % 1
            c = mp.mpf(A.numerator) / A.denominator * s * mp.expj(2 * mp.pi * mp.mpf(ph.numerator) / ph.denominator)
            if nus is not None:
                c /= mp.sin(mp.pi * nus / k)
            dn = d * nn
            X = 4 * mp.pi * mp.sqrt(mp.mpf(dn.numerator) / dn.denominator) / k
            r = d / nn
            tot += w * c * (mp.mpf(r.numerator) / r.denominator) ** 0.25 * mp.sqrt(2 / (mp.pi * X)) * mp.sinh(X)
    v = 2 * mp.pi / k * tot
    return v.real, v.imag
