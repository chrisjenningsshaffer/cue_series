"""Exact formula for coefficients of (false) theta / eta at general N, in particular N = 6 M^2.

Setting.  psi : Z -> C is 2N-periodic, and nu^2 mod 4N is constant on its support.
  false kind (psi odd):  Psi[psi] = sum_{nu >= 1} psi(nu) q^{nu^2/(4N)}       (Cesana: F_{j,N} = Psi[1_j - 1_{-j}])
  full kind:             Theta[psi] = sum_{nu in Z} psi(nu) q^{nu^2/(4N)}
X/eta = sum alpha(nhat) q^{nhat}.  For an exponent nhat put m_nu = nhat + 1/24 - nu^2/(4N) (an integer on supp psi),
so alpha(nhat) = sum_nu psi(nu) p(m_nu)   (nu >= 1 for the false kind, nu in Z for the full kind).

Theorem F (false kind), Y = sqrt(N/6), nhat > 0:
  alpha(nhat) = sum_k 2pi/(k sqrt(2Nk)) sum_{0<nu<Nk} psi(nu) A_k(m_nu)
                 * PV int_{-Y}^{Y} sin(pi y (1 - nu/(Nk)))/sin(pi y) * B_k(y) dy,
  B_k(y) = sqrt(c(y)/nhat) I_1(4 pi sqrt(c(y) nhat)/k),  c(y) = (1 - y^2/Y^2)/24.
Theorem T (full kind):
  alpha(nhat) = sum_k 2pi/(k sqrt(2Nk)) sum_{|mu|<Y} B_k(mu) sum_{nu mod 2Nk} psi(nu) e(mu nu/(2Nk)) A_k(m_nu).

The PV integrand g = h/sin(pi y) is even; its poles in (0, Y) are the integers m < Y (interior poles).  When Y = M is an
integer (Cesana's excluded case) the poles at +-M are removable because B_k(M) = 0.  We integrate
g - sum_m (-1)^m h(m)/(pi (y-m)) by Gauss-Legendre on unit panels and add the PV of the subtracted poles in closed form.
"""

from __future__ import annotations

import math
from fractions import Fraction
from functools import lru_cache

import mpmath as mp

DPS = 60
KMP = 12  # k <= KMP in mpmath, larger k in double precision
GL_DEG_MP = 6  # 96 nodes per unit panel
GL_DEG_FL = 4  # 24 nodes per unit panel
mp.mp.dps = DPS


# ------------------------------------------------------------------ partitions
@lru_cache(maxsize=None)
def ptable(nmax: int = 4000) -> tuple:
    p = [0] * (nmax + 1)
    p[0] = 1
    for n in range(1, nmax + 1):
        s, k = 0, 1
        while True:
            g1 = k * (3 * k - 1) // 2
            if g1 > n:
                break
            sg = 1 if k % 2 else -1
            s += sg * p[n - g1]
            g2 = k * (3 * k + 1) // 2
            if g2 <= n:
                s += sg * p[n - g2]
            k += 1
        p[n] = s
    return tuple(p)


def pp(n: int) -> int:
    if n < 0:
        return 0
    return ptable()[n]


# ------------------------------------------------------------------ the objects
def cesana_psi(j: int, N: int) -> dict:
    """psi for F_{j,N}: 1 on j mod 2N, -1 on -j mod 2N."""
    d = {}
    d[j % (2 * N)] = d.get(j % (2 * N), 0) + 1
    d[(-j) % (2 * N)] = d.get((-j) % (2 * N), 0) - 1
    return {r: v for r, v in d.items() if v}


def cesana_nhat(j: int, N: int, n: int) -> Fraction:
    """Exponent of the q^n coefficient a_{j,N}(n) in Cesana's normalisation (1.2)."""
    return n + Fraction(j * j, 4 * N) - Fraction(1, 24)


def m_nu(N: int, nhat: Fraction, nu: int) -> int:
    m = nhat + Fraction(1, 24) - Fraction(nu * nu, 4 * N)
    assert m.denominator == 1, (N, nhat, nu)
    return int(m)


def exact_coef(N: int, psi: dict, kind: str, nhat: Fraction) -> int:
    """alpha(nhat) from the q-series."""
    L = 2 * N
    s = 0
    nu = 1 if kind == "false" else 0
    while True:
        if nu * nu > 4 * N * (nhat + 1):
            break
        for sgn_nu in ((nu,) if (kind == "false" or nu == 0) else (nu, -nu)):
            c = psi.get(sgn_nu % L, 0)
            if c:
                s += c * pp(m_nu(N, nhat, sgn_nu))
        nu += 1
    return s


# ------------------------------------------------------------------ Kloosterman sums A_k (Selberg's formula)
@lru_cache(maxsize=None)
def A_table_mp(k: int) -> tuple:
    tab = [mp.mpf(0)] * k
    for l in range(2 * k):
        r = (-(3 * l * l + l) // 2) % k
        tab[r] += (-1) ** l * mp.cos((6 * l + 1) * mp.pi / (6 * k))
    c = mp.sqrt(mp.mpf(k) / 3)
    return tuple(c * t for t in tab)


@lru_cache(maxsize=None)
def A_table_fl(k: int) -> tuple:
    tab = [0.0] * k
    for l in range(2 * k):
        r = (-(3 * l * l + l) // 2) % k
        tab[r] += (-1) ** l * math.cos((6 * l + 1) * math.pi / (6 * k))
    c = math.sqrt(k / 3)
    return tuple(c * t for t in tab)


# ------------------------------------------------------------------ quadrature
@lru_cache(maxsize=None)
def gl01_mp(deg: int) -> tuple:
    from mpmath.calculus.quadrature import GaussLegendre

    raw = GaussLegendre(mp.mp).calc_nodes(deg, mp.mp.prec)
    return tuple(((x + 1) / 2, w / 2) for x, w in raw)


@lru_cache(maxsize=None)
def gl01_fl(deg: int) -> tuple:
    return tuple((float(x), float(w)) for x, w in gl01_mp(deg))


def _i1_float(x: float) -> float:
    if x < 15:
        t = x / 2
        term, s, m = t, t, 0
        while abs(term) > 1e-18 * abs(s):
            m += 1
            term *= t * t / (m * (m + 1))
            s += term
        return s
    return float(mp.besseli(1, x))


def _panels(Y):
    """Unit panels [a, b] covering [0, Y] with breakpoints at the integers."""
    out, a = [], 0
    while a < Y:
        b = min(a + 1, Y)
        out.append((a, b))
        a += 1
    return out


# ------------------------------------------------------------------ k-th terms
def _nu_list(N, psi, nhat, k, use_mp, full_period):
    tab = A_table_mp(k) if use_mp else A_table_fl(k)
    L = 2 * N
    out = []
    rng = range(0, 2 * N * k) if full_period else range(1, N * k)
    for nu in rng:
        c = psi.get(nu % L, 0)
        if c:
            out.append((nu, c * tab[m_nu(N, nhat, nu) % k]))
    return out


def term(N: int, psi: dict, kind: str, nhat: Fraction, k: int, deg_mp: int = GL_DEG_MP):
    """k-th term of Theorem F / Theorem T."""
    use_mp = k <= KMP
    if use_mp:
        M_ = mp
        pi = mp.pi
        Y = mp.sqrt(mp.mpf(N) / 6)
        nh = mp.mpf(nhat.numerator) / nhat.denominator
        sqrt, sin, cos = mp.sqrt, mp.sin, mp.cos

        def bessel(y):
            c = (1 - y * y / Y**2) / 24
            if c <= 0:
                return mp.mpf(0)
            return sqrt(c / nh) * mp.besseli(1, 4 * pi * sqrt(c * nh) / k)
    else:
        M_ = math
        pi = math.pi
        Y = math.sqrt(N / 6)
        nh = float(nhat)
        sqrt, sin, cos = math.sqrt, math.sin, math.cos

        def bessel(y):
            c = (1 - y * y / Y**2) / 24
            if c <= 0:
                return 0.0
            return sqrt(c / nh) * _i1_float(4 * pi * sqrt(c * nh) / k)

    pref = 2 * pi / (k * sqrt(2 * N * k))
    if kind == "full":
        coeffs = _nu_list(N, psi, nhat, k, use_mp, True)
        tot = 0
        mu_max = int(math.floor(float(Y) - 1e-12)) if abs(float(Y) - round(float(Y))) > 1e-9 else int(round(float(Y))) - 1
        for mu in range(-mu_max, mu_max + 1):
            s = 0
            for nu, c in coeffs:
                s += c * cos(2 * pi * mu * nu / (2 * N * k))  # real part; the imaginary parts cancel (checked)
            tot += bessel(mu if not use_mp else mp.mpf(mu)) * s
        return pref * tot

    coeffs = _nu_list(N, psi, nhat, k, use_mp, False)
    Nk = N * k

    def h(y):
        return bessel(y) * sum(c * sin(pi * y * (1 - (mp.mpf(nu) if use_mp else nu) / Nk)) for nu, c in coeffs)

    Yf = float(Y)
    poles = [m for m in range(1, int(math.ceil(Yf))) if m < Yf - 1e-12]
    res = {m: (-1) ** m * h(mp.mpf(m) if use_mp else float(m)) / pi for m in poles}  # g ~ res_m/(y-m)

    def g_reg(y):
        v = h(y) / sin(pi * y)
        for m, r in res.items():
            v -= r / (y - m)
        return v

    nodes = gl01_mp(deg_mp) if use_mp else gl01_fl(GL_DEG_FL)
    tot = 0
    for a, b in _panels(Yf):
        if use_mp:
            a_, b_ = mp.mpf(a), (Y if b == Yf else mp.mpf(b))
        else:
            a_, b_ = float(a), (Y if b == Yf else float(b))
        L = b_ - a_
        for x, w in nodes:
            tot += w * L * g_reg(a_ + L * x)
    for m, r in res.items():  # PV int_0^Y r/(y-m) dy
        tot += r * M_.log((Y - m) / m)
    return pref * 2 * tot


def partial_sums(N, psi, kind, nhat, cutoffs, deg_mp=GL_DEG_MP):
    out, s = {}, mp.mpf(0)
    for k in range(1, max(cutoffs) + 1):
        s += term(N, psi, kind, nhat, k, deg_mp)
        if k in cutoffs:
            out[k] = s
    return out
