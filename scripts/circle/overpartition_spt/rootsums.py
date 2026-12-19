"""Fast Salie/Zagier root sums by CRT.

  S(c) = sum_{x mod c, a x^2 + b = 0 (mod c)} e(h x / c)

computed for all c <= K in a given residue class, using a smallest-prime-factor sieve
and square roots modulo prime powers (sympy.sqrt_mod).  Small moduli are returned as
mpmath numbers (high precision), large ones as floats.
"""
import math, cmath
import mpmath as mp
from sympy.ntheory.residue_ntheory import sqrt_mod

def spf_sieve(K):
    spf = list(range(K + 1))
    for i in range(2, int(K ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, K + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf

def factor(c, spf):
    out = []
    while c > 1:
        p = spf[c]
        q = 1
        while c % p == 0:
            c //= p
            q *= p
        out.append(q)
    return out

class RootSums:
    def __init__(self, a, b, K):
        self.a, self.b, self.K = a, b, K
        self.spf = spf_sieve(K)
        self.cache = {}

    def roots(self, q):
        """roots x mod q (prime power) of a x^2 + b = 0."""
        if q in self.cache:
            return self.cache[q]
        a, b = self.a % q, self.b % q
        if math.gcd(a, q) == 1:
            rhs = (-b * pow(a, -1, q)) % q
            r = sqrt_mod(rhs, q, all_roots=True) or []
        else:
            r = [x for x in range(q) if (a * x * x + b) % q == 0]
        self.cache[q] = sorted(set(r))
        return self.cache[q]

    def S(self, c, h, prec=False):
        qs = factor(c, self.spf)
        tot = mp.mpf(1) if prec else 1.0
        for q in qs:
            u = pow(c // q, -1, q) if q != c else 1
            rs = self.roots(q)
            if not rs:
                return 0.0
            if prec:
                tot *= mp.fsum(mp.cos(2 * mp.pi * h * u * x / q) for x in rs) if self._real(rs, q) else \
                    mp.fsum(mp.expjpi(2 * mp.mpf(h * u * x) / q) for x in rs)
            else:
                tot *= sum(cmath.exp(2j * math.pi * h * u * x / q) for x in rs)
        if not prec:
            return tot.real
        return mp.re(tot)

    @staticmethod
    def _real(rs, q):
        s = set(rs)
        return all((-x) % q in s for x in rs)
