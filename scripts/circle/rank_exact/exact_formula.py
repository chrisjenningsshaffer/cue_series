"""Numerical evaluation of the exact formulas (Theorems 1 and 2 of RESULTS.md).

Theorem 1 (alpha_b, b in {1, 3}).  With nhat = n (b = 1) or n + 1/3 (b = 3), nhat > 0,

  alpha_b(n) = sum_{k>=1} 2 pi / (k sqrt(12 k)) * sum_{0<nu<6k} psi_b(nu) A_k(nhat + (1-nu^2)/24)
               * int_{-1}^{1} sin(pi y (1 - nu/(6k))) / sin(pi y)
                   * sqrt((1-y^2)/(24 nhat)) * I_1( (pi/k) sqrt(2 nhat (1-y^2)/3) ) dy,

  A_k(m) = sum_{h mod k}^* omega_{h,k} e(-m h/k)   (Rademacher's Kloosterman sum).

Theorem 2 combines these with Rademacher's series for p(n) (decomposition.py) to give N(m, n).

Precision: terms with k <= KMP are computed in mpmath at DPS digits; the rest in double precision.
"""

from __future__ import annotations

import math
from functools import lru_cache

import mpmath as mp

from decomposition import class_data, psi1, psi3

DPS = 60
KMP = 12
GL_DEGREE = 7  # 3 * 2^(GL_DEGREE-1) = 192 Gauss-Legendre nodes on [0, 1] for k <= KMP
GL_DEGREE_FL = 5  # 48 nodes for k > KMP (the integrand is then a mild entire function)

mp.mp.dps = DPS


# ---------------------------------------------------------------- Kloosterman sums
@lru_cache(maxsize=None)
def A_table_mp(k: int) -> tuple:
    """A_k(r), r = 0..k-1, by Selberg's formula (exact up to mp rounding)."""
    tab = [mp.mpf(0)] * k
    c = mp.sqrt(mp.mpf(k) / 3)
    for l in range(2 * k):
        r = (-(3 * l * l + l) // 2) % k
        tab[r] += (-1) ** l * mp.cos((6 * l + 1) * mp.pi / (6 * k))
    return tuple(c * t for t in tab)


@lru_cache(maxsize=None)
def A_table_fl(k: int) -> tuple:
    tab = [0.0] * k
    c = math.sqrt(k / 3)
    for l in range(2 * k):
        r = (-(3 * l * l + l) // 2) % k
        tab[r] += (-1) ** l * math.cos((6 * l + 1) * math.pi / (6 * k))
    return tuple(c * t for t in tab)


# ---------------------------------------------------------------- quadrature nodes
@lru_cache(maxsize=None)
def gl_nodes_mp(degree: int = GL_DEGREE) -> tuple:
    """Gauss-Legendre nodes/weights on [0, 1]."""
    from mpmath.calculus.quadrature import GaussLegendre

    raw = GaussLegendre(mp.mp).calc_nodes(degree, mp.mp.prec)
    return tuple(((x + 1) / 2, w / 2) for x, w in raw)


@lru_cache(maxsize=None)
def gl_nodes_fl() -> tuple:
    return tuple((float(x), float(w)) for x, w in gl_nodes_mp(GL_DEGREE_FL))


# ---------------------------------------------------------------- Theorem 1
def _nu_coeffs(b: int, N24: int, k: int, use_mp: bool):
    """[(nu, psi(nu) A_k(m_nu))] for 0 < nu < 6k, m_nu = (N24 + 1 - nu^2)/24."""
    psi = psi1 if b == 1 else psi3
    tab = A_table_mp(k) if use_mp else A_table_fl(k)
    out = []
    for nu in range(1, 6 * k):
        s = psi(nu)
        if s:
            num = N24 + 1 - nu * nu
            assert num % 24 == 0
            out.append((nu, s * tab[(num // 24) % k]))
    return out


def alpha_term(b: int, n: int, k: int):
    """The k-th term of Theorem 1 for alpha_b(n)."""
    N24 = 24 * n + (0 if b == 1 else 8)  # 24 * nhat
    use_mp = k <= KMP
    coeffs = _nu_coeffs(b, N24, k, use_mp)
    if use_mp:
        pi = mp.pi
        tot = mp.mpf(0)
        for y, w in gl_nodes_mp():
            phi = mp.fsum(c * mp.sin(pi * y * (1 - mp.mpf(nu) / (6 * k))) for nu, c in coeffs)
            u = 1 - y * y
            B = mp.sqrt(u / N24) * mp.besseli(1, pi * mp.sqrt(N24 * u) / (6 * k))
            tot += w * phi / mp.sin(pi * y) * B
        return 2 * (2 * pi / (k * mp.sqrt(12 * k))) * tot
    pi = math.pi
    tot = 0.0
    for y, w in gl_nodes_fl():
        phi = math.fsum(c * math.sin(pi * y * (1 - nu / (6 * k))) for nu, c in coeffs)
        u = 1 - y * y
        x = pi * math.sqrt(N24 * u) / (6 * k)
        B = math.sqrt(u / N24) * float(mp.besseli(1, x))
        tot += w * phi / math.sin(pi * y) * B
    return 2 * (2 * pi / (k * math.sqrt(12 * k))) * tot


def p_term(n: int, k: int):
    """k-th term of Rademacher's series p(n) = 2 pi (24n-1)^(-3/4) sum A_k(n)/k I_{3/2}(pi sqrt(24n-1)/(6k))."""
    if k <= KMP:
        A = A_table_mp(k)[n % k]
        return 2 * mp.pi * mp.mpf(24 * n - 1) ** mp.mpf(-0.75) * A / k * mp.besseli(1.5, mp.pi * mp.sqrt(24 * n - 1) / (6 * k))
    A = A_table_fl(k)[n % k]
    x = math.pi * math.sqrt(24 * n - 1) / (6 * k)
    # I_{3/2}(x) = sqrt(2/(pi x)) (cosh x - sinh x / x)
    i32 = math.sqrt(2 / (math.pi * x)) * (math.cosh(x) - math.sinh(x) / x)
    return 2 * math.pi * (24 * n - 1) ** -0.75 * A / k * i32


def N_terms(m: int, n: int, k: int):
    """k-th term of the exact formula for N(m, n) (Theorem 2): the decomposition of
    decomposition.py with every alpha_b and every p replaced by its k-th series term."""
    tot = 0
    for a, s_a in ((2 * m - 1, 1), (2 * m + 1, -1)):
        b, c, e = class_data(a)
        cf = mp.mpf(c.numerator) / c.denominator
        t = alpha_term(b, n + e, k)
        tot += s_a * (cf * t if k <= KMP else float(cf) * t)
        j = 0
        while 6 * j < a:
            tot += s_a * (-1) ** j * p_term(n + j * (a - 3 * j) // 2, k)
            j += 1
    return tot


def partial_sums(fn, cutoffs):
    """Partial sums S_K = sum_{k<=K} fn(k) for K in cutoffs."""
    out = {}
    s = mp.mpf(0)
    kmax = max(cutoffs)
    for k in range(1, kmax + 1):
        s += fn(k)
        if k in cutoffs:
            out[k] = s
    return out
