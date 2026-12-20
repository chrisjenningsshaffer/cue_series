"""Closed-form principal parts (Proposition 4 of RESULTS.md) and a fast evaluator of the series.

For k even there is no principal part.  For k odd, with beta = r/c, h2' = -(2h)^{-1} mod k, B = -(2h h2'+1)/k (odd):
  a = {-beta k},  bu = {beta h2'},  theta = (a-1/2)^2/2,
  exponents lam = -theta + E,  E in {0} u {j a : j>=1 (a>0)} u {j(1-a) : j>=1},  lam < 0,
  coefficient  c(E=0) = -e(bu/2)/(2(1-e(bu)))  (a=0),  -e(bu/2)/2  (0<a<1/2),  +e(bu/2)/2  (a>1/2), none (a=1/2),
               c(E=ja) = -e(bu/2) e(j bu)/2,   c(E=j(1-a)) = +e(bu/2) e(-j bu)/2,
  C = c * e(Phi_{h,k}) * e(lam h2'/k) * e(-1/8)/sqrt2,  m = -lam/2,
  Phi_{h,k} = 1/4 - beta/2 - h/(4k) + b/2 + k b^2 h2'/2 + 3 nu(gamma) + (ku - h)(bu - 1/2) + (ku+lu+h+(B-1)/2)/2,
  b = beta + h/k, ku = floor(-beta k), lu = floor(beta h2'), gamma = (h2', B; k, -2h).
"""
from fractions import Fraction as Fr
from math import gcd
import mpmath as mpm
from mpmath import mp, mpf, mpc, pi, sqrt, besseli

def fm(x): return mpf(x.numerator) / x.denominator
def e(x): return mpm.expjpi(2 * fm(x)) if isinstance(x, Fr) else mpm.expjpi(2 * x)

def dedekind_fast(h, k):
    """s(h,k) for k>0, via reciprocity."""
    h %= k
    sgn = 1; s = Fr(0)
    a, b = h, k
    # s(a,b) with 0<=a<b
    while a != 0:
        # s(a,b) = -s(b,a) - 1/4 + (a/b + b/a + 1/(ab))/12
        s += sgn * (Fr(-1, 4) + (Fr(a, b) + Fr(b, a) + Fr(1, a * b)) / 12)
        sgn = -sgn
        a, b = b % a, a
    return s

def eta_mult(A, B, C, D):
    x = (Fr(A + D, 12 * C) - dedekind_fast(D, C)) / 2 - Fr(1, 8)
    return x - (x.numerator // x.denominator)

def ffloor(x): return x.numerator // x.denominator

def principal_fast(beta, h, k):
    if k % 2 == 0: return []
    h2 = 2 * h
    h2p = 0 if k == 1 else (-pow(h2, -1, k)) % k
    B = -(h2 * h2p + 1) // k
    assert B % 2 != 0
    nu = eta_mult(h2p, B, k, -h2)
    ku = ffloor(-beta * k); a = -beta * k - ku
    lu = ffloor(beta * h2p); bu = beta * h2p - lu
    b = beta + Fr(h, k)
    Phi = Fr(1, 4) - beta / 2 - Fr(h, 4 * k) + b / 2 + k * b * b * h2p / 2 + 3 * nu + (ku - h) * (bu - Fr(1, 2)) + Fr(ku + lu + h + (B - 1) // 2, 2)
    th = (a - Fr(1, 2)) ** 2 / 2
    out = []
    eb = e(bu / 2)
    if a == Fr(1, 2): c0 = None
    elif a == 0: c0 = -eb / (2 * (1 - e(bu)))
    elif a < Fr(1, 2): c0 = -eb / 2
    else: c0 = eb / 2
    lst = []
    if c0 is not None: lst.append((-th, c0))
    j = 1
    while a > 0 and j * a < th:
        lst.append((-th + j * a, -eb * e(j * bu) / 2)); j += 1
    j = 1
    while j * (1 - a) < th:
        lst.append((-th + j * (1 - a), eb * e(-j * bu) / 2)); j += 1
    base = e(Phi) * e(Fr(-1, 8)) / sqrt(2)
    for lam, cc in lst:
        out.append((-lam / 2, cc * base * e(lam * h2p / k)))
    return out

def bessel_term(m, n, k):
    mm = fm(m); x = 4 * pi * sqrt(mm * n) / k
    return 2 * pi / k * (mm / n) ** (mpf(1) / 4) * besseli(mpf(1) / 2, x)

def kth_term_fast(beta, k, n):
    tot = mpc(0)
    if k % 2 == 0: return tot
    for h in range(k):
        if gcd(h, k) != 1: continue
        for (m, C) in principal_fast(beta, h, k):
            tot += C * e(Fr(-n * h, k)) * bessel_term(m, n, k)
    return tot

if __name__ == "__main__":
    # compare with the generic algorithm of circle.py
    import circle
    mp.dps = 30; circle.mp.dps = 30
    worst = 0; cnt = 0
    for c in (3, 4, 5, 6, 7, 8, 12, 13, 17):
        for r in range(1, c):
            if gcd(r, c) != 1 or 2 * r == c: continue
            beta = Fr(r, c)
            for k in range(1, 40):
                for h in range(k):
                    if gcd(h, k) != 1: continue
                    t1, _ = circle.principal_part(beta, h, k)
                    t2 = principal_fast(beta, h, k)
                    d1 = {}
                    for m, C in t1: d1[m] = d1.get(m, 0) + C
                    d2 = {}
                    for m, C in t2: d2[m] = d2.get(m, 0) + C
                    keys = set(d1) | set(d2)
                    for kk in keys:
                        diff = abs(d1.get(kk, 0) - d2.get(kk, 0))
                        worst = max(worst, diff)
                    cnt += 1
    print("compared", cnt, "cusps; max coefficient difference", mpm.nstr(worst, 3))
