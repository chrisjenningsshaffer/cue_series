"""Exact integer q-series for the overpartition smallest parts functions.

Normalization (Jennings-Shaffer's papers 1402.5098, 1311.3680): only overpartitions whose
smallest part is NOT overlined are counted, so sptbar(4) = 13.  The functions of
Bringmann-Lovejoy-Osburn (JNT 2009) and Ahlgren-Bringmann-Lovejoy (Adv. Math. 2011)
count both, and are exactly twice ours:  spt1_BLO = 2 sptbar1, etc.

  sptbar(n)   : smallest part any parity
  sptbar1(n)  : smallest part odd
  sptbar2(n)  : smallest part even
  M2spt(n)    : partitions without repeated odd parts, smallest part even
  pbar(n)     : overpartitions
  pdo(n)      : partitions without repeated odd parts  (-q;q^2)_inf/(q^2;q^2)_inf
"""
from fractions import Fraction
from functools import lru_cache
import math

def mul(a, b, N):
    c = [0] * (N + 1)
    for i, x in enumerate(a[:N + 1]):
        if x:
            for j, y in enumerate(b[:N + 1 - i]):
                c[i + j] += x * y
    return c

def div_1mq(a, m, N, times=1):
    """a / (1 - q^m)^times, truncated."""
    a = list(a)
    for _ in range(times):
        for i in range(m, N + 1):
            a[i] += a[i - m]
    return a

def mul_1pq(a, m, N, sign=1):
    """a * (1 + sign q^m)."""
    b = list(a)
    for i in range(N, m - 1, -1):
        b[i] += sign * a[i - m]
    return b

def pbar(N):
    a = [1] + [0] * N
    for m in range(1, N + 1):
        a = mul_1pq(a, m, N, 1)
        a = div_1mq(a, m, N)
    return a

def pdo(N):
    """(-q;q^2)_inf/(q^2;q^2)_inf"""
    a = [1] + [0] * N
    for m in range(1, N + 1, 2):
        a = mul_1pq(a, m, N, 1)
    for m in range(2, N + 1, 2):
        a = div_1mq(a, m, N)
    return a

def sigma(n):
    return sum(d for d in range(1, n + 1) if n % d == 0)

def E2(N, scale=1):
    a = [0] * (N + 1)
    a[0] = 1
    for n in range(1, N // scale + 1):
        a[n * scale] = -24 * sigma(n)
    return a

def spt_family(N):
    """returns dict with sptbar, sptbar1, sptbar2, M2spt (lists, index 0..N)."""
    # T_n = (-q^{n+1})_inf/(q^{n+1})_inf, built downward
    T = [1] + [0] * N
    sb = [0] * (N + 1)
    sb2 = [0] * (N + 1)
    for n in range(N, 0, -1):
        # T currently = T_n
        term = [0] * (N + 1)
        for i in range(0, N + 1 - n):
            term[i + n] = T[i]
        term = div_1mq(term, n, N, 2)
        for i in range(N + 1):
            sb[i] += term[i]
            if n % 2 == 0:
                sb2[i] += term[i]
        T = mul_1pq(T, n, N, 1)
        T = div_1mq(T, n, N)
    sb1 = [x - y for x, y in zip(sb, sb2)]
    # M2spt: sum_n q^{2n}/(1-q^{2n})^2 (-q^{2n+1};q^2)_inf/(q^{2n+2};q^2)_inf
    U = [1] + [0] * N
    m2 = [0] * (N + 1)
    top = N // 2 + 1
    # U_n = (-q^{2n+1};q^2)/(q^{2n+2};q^2); U_{n-1} = U_n (1+q^{2n-1})/(1-q^{2n})
    for n in range(top, 0, -1):
        term = [0] * (N + 1)
        for i in range(0, N + 1 - 2 * n):
            term[i + 2 * n] = U[i]
        term = div_1mq(term, 2 * n, N, 2)
        for i in range(N + 1):
            m2[i] += term[i]
        U = mul_1pq(U, 2 * n - 1, N, 1)
        U = div_1mq(U, 2 * n, N)
    return dict(sptbar=sb, sptbar1=sb1, sptbar2=sb2, M2spt=m2)

def hurwitz(n):
    """Hurwitz class number H(n) as a Fraction (H(0) = -1/12)."""
    if n == 0:
        return Fraction(-1, 12)
    if n % 4 in (1, 2):
        return Fraction(0)
    h = Fraction(0)
    b = n % 2
    while b * b <= n // 3:
        # b^2 + n = 4ac with b <= a <= c
        m = (b * b + n)
        if m % 4 == 0:
            ac = m // 4
            a = max(b, 1)
            while a * a <= ac:
                if ac % a == 0:
                    c = ac // a
                    if a == b or a == c or b == 0:
                        w = Fraction(1)
                        if a == b == c:
                            w = Fraction(1, 3)
                        elif b == 0 and a == c:
                            w = Fraction(1, 2)
                        h += w
                    else:
                        h += 2
                a += 1
        b += 2
    return h

def hurwitz_list(M):
    return [hurwitz(n) for n in range(M + 1)]

def overpartition_rank_diff(N):
    """alpha(n): coefficients of fbar(q) = Pbar * (1 + 8 sum_{n>=1} (-1)^n q^{n^2+n}/(1+q^n)^2)."""
    s = [0] * (N + 1)
    s[0] = 1
    n = 1
    while n * n + n <= N:
        t = [0] * (N + 1)
        t[n * n + n] = 8 * (-1) ** n
        # divide by (1+q^n)^2
        for _ in range(2):
            for i in range(n, N + 1):
                t[i] -= t[i - n]
        s = [x + y for x, y in zip(s, t)]
        n += 1
    return mul(pbar(N), s, N)

if __name__ == "__main__":
    N = 12
    d = spt_family(N)
    print("pbar", pbar(N))
    for k, v in d.items():
        print(k, v)
    print("H", [str(hurwitz(n)) for n in range(20)])
    print("alpha", overpartition_rank_diff(N))
