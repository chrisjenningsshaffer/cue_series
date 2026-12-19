"""Shared helpers for the BCC target  F(q) = Pbar(q^2) phi(q) = sum c(n) q^n.

Everything in this directory imports only from this file, the standard library, mpmath and flint.

Notation:
  G(q) := F(-q) = sum g(n) q^n,  g(n) = (-1)^n c(n).
  G = (1/2) xi(q) f(q) + (1/2) g2(q)   with
     xi  = (q^4;q^4)/(q^2;q^2)^2       = eta(4t)/eta(2t)^2                (weight -1/2)
     g2  = (q;q)^3 (q^4;q^4)/(q^2;q^2)^4 = q^{-1/24} eta(t)^3 eta(4t)/eta(2t)^4   (weight 0)
     f   = sum q^{n^2}/(-q;q)_n^2       (third order mock theta)
"""
import math
from functools import lru_cache

# ---------------------------------------------------------------- exact integer series

def series_one(N):
    a = [0] * (N + 1)
    a[0] = 1
    return a


def mul_by_1_minus(a, m, sign=-1):
    """a * (1 + sign q^m) in place (descending loop)."""
    N = len(a) - 1
    for j in range(N, m - 1, -1):
        a[j] += sign * a[j - m]
    return a


def div_by_1_minus(a, m, sign=-1):
    """a / (1 + sign q^m) in place (ascending loop)."""
    N = len(a) - 1
    for j in range(m, N + 1):
        a[j] -= sign * a[j - m]
    return a


def mul(a, b):
    N = len(a) - 1
    try:
        import flint
        pa = flint.fmpz_poly(a)
        pb = flint.fmpz_poly(b)
        pc = (pa * pb)
        c = [int(x) for x in pc.coeffs()][: N + 1]
        c += [0] * (N + 1 - len(c))
        return c
    except ImportError:
        c = [0] * (N + 1)
        for i, x in enumerate(a):
            if x:
                for j in range(0, N + 1 - i):
                    c[i + j] += x * b[j]
        return c


def phi_series(N, sgn=1):
    """phi(sgn*q) = sum_n (sgn q)^{n^2} / (-q^2;q^2)_n, integer coefficients."""
    tot = [0] * (N + 1)
    n = 0
    term = series_one(N)          # 1/(-q^2;q^2)_n
    while n * n <= N:
        s = sgn ** (n * n)
        for j in range(n * n, N + 1):
            tot[j] += s * term[j - n * n]
        n += 1
        div_by_1_minus(term, 2 * n, +1)
    return tot


def f_series(N):
    """f(q) = sum q^{n^2}/(-q;q)_n^2."""
    tot = [0] * (N + 1)
    n = 0
    term = series_one(N)
    while n * n <= N:
        for j in range(n * n, N + 1):
            tot[j] += term[j - n * n]
        n += 1
        div_by_1_minus(term, n, +1)
        div_by_1_minus(term, n, +1)
    return tot


def pbar2_series(N):
    """Pbar(q^2) = (-q^2;q^2)/(q^2;q^2)."""
    a = series_one(N)
    for m in range(2, N + 1, 2):
        mul_by_1_minus(a, m, +1)
        div_by_1_minus(a, m, -1)
    return a


def eta_quot_series(N, r):
    """prod_delta (q^delta;q^delta)_oo^{r_delta}, r = {delta: r_delta}."""
    a = series_one(N)
    for d, e in r.items():
        for m in range(d, N + 1, d):
            if e > 0:
                for _ in range(e):
                    mul_by_1_minus(a, m, -1)
            else:
                for _ in range(-e):
                    div_by_1_minus(a, m, -1)
    return a


@lru_cache(maxsize=None)
def c_coeffs(N):
    """c(n), n <= N, for F(q) = Pbar(q^2) phi(q)."""
    return tuple(mul(pbar2_series(N), phi_series(N)))


# ---------------------------------------------------------------- eta multiplier

def dedekind_s(h, k):
    """Dedekind sum s(h,k) as a Fraction."""
    from fractions import Fraction
    h %= k
    s = Fraction(0)
    for r in range(1, k):
        x = Fraction(r, k)
        y = Fraction(h * r % k, k)
        if y == 0:
            continue
        s += (x - Fraction(1, 2)) * (y - Fraction(1, 2))
    return s


@lru_cache(maxsize=None)
def s_hk(h, k):
    return dedekind_s(h, k)


def omega(h, k, mp):
    """omega_{h,k} = exp(pi i s(h,k))."""
    s = s_hk(h % k, k)
    return mp.expjpi(mp.mpf(s.numerator) / s.denominator)


def inv_mod(a, m):
    return pow(a, -1, m)


def hprime(h, k, mod=None):
    """h' with h h' = -1 (mod mod), mod a multiple of k (default k). For k = 1 returns 0."""
    if mod is None:
        mod = k
    if mod == 1:
        return 0
    return (-inv_mod(h, mod)) % mod


# ---------------------------------------------------------------- fast Dedekind sums and principal-part constants
from fractions import Fraction
import cmath


def dedekind_fast(h, k):
    """s(h,k) via reciprocity, exact Fraction; requires gcd(h,k)=1, k>=1."""
    h %= k
    if k == 1 or h == 0:
        return Fraction(0)
    # s(h,k) + s(k,h) = (h/k + k/h + 1/(hk))/12 - 1/4
    return Fraction(h * h + k * k + 1, 12 * h * k) - Fraction(1, 4) - dedekind_fast(k, h)


def omega_c(h, k):
    """omega_{h,k} as a Python complex."""
    s = dedekind_fast(h, k)
    return cmath.exp(1j * math.pi * float(s))


def eta_lead(delta, h, k):
    """Leading behaviour of eta(delta*tau), tau=(h+iz)/k, as z->0:
       eta(delta tau) ~ const * z^{-1/2} * exp(-pi g^2/(12 delta k z)),  g = gcd(delta,k).
       Returns (const, g^2/delta). const = e^{pi i H/(12K)} omega_{H,K}^{-1} (delta/g)^{-1/2}."""
    g = math.gcd(delta, k)
    H, K = delta * h // g, k // g
    c = cmath.exp(1j * math.pi * H / (12 * K)) / omega_c(H, K) * (delta / g) ** (-0.5)
    return c, Fraction(g * g, delta)


def etaq_lead(r, h, k):
    """prod eta(delta tau)^{r_delta} ~ const * z^{-sum r/2} * exp(-pi e/(12 k z)); returns (const, e)."""
    c = 1
    e = Fraction(0)
    for d, m in r.items():
        cd, ed = eta_lead(d, h, k)
        c *= cd ** m
        e += m * ed
    return c, e


R_XI = {4: 1, 2: -2}
R_G2 = {1: 3, 4: 1, 2: -4}


def C_xi(h, k):
    """xi((h+iz)/k) ~ C_xi z^{1/2} e^{pi b/(kz)},  b = 1/16, 1/4, 0 for k odd, 2 mod 4, 0 mod 4."""
    c, e = etaq_lead(R_XI, h, k)
    return c, -e / 12


def C_g2(h, k):
    """g2((h+iz)/k) ~ C_g2 e^{pi b/(kz)} e^{-pi z/(12k)}  (g2 = q^{1/24} eta^3(t)eta(4t)/eta(2t)^4)."""
    c, e = etaq_lead(R_G2, h, k)
    return c * cmath.exp(1j * math.pi * h / (12 * k)), -e / 12


def hp_any(h, k):
    return (-pow(h, -1, k)) % k if k > 1 else 0


def C_f_even(h, k, hp=None):
    """k even: modular part of f is C_f z^{-1/2} e^{pi(1/z - z)/(12k)} f(q1)."""
    if hp is None:
        hp = hp_any(h, k)
    return (-1) ** (k // 2 + 1) * cmath.exp(1j * math.pi * (hp / 2 - 3 * hp * k / 4)) * omega_c(h, k)
