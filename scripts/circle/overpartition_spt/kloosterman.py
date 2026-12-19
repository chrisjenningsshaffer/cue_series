"""Overpartition Kloosterman sums and their Salie-type evaluation.

Zuckerman's exact formula for pbar(n) (see Sills, "A Rademacher type formula for
partitions and overpartitions", 2010):

  pbar(n) = (1/2pi) sum_{k odd} sqrt(k) Kb_k(n) d/dn( sinh(pi sqrt(n)/k)/sqrt(n) ),
  Kb_k(n) = sum_{h mod k, (h,k)=1} omega(h,k)^2/omega(2h,k) e(-nh/k),
  omega(h,k) = exp(pi i s(h,k)),  s = Dedekind sum.

This script checks that formula numerically and finds a closed (Salie) form for Kb_k(n).
"""
import cmath, math
from fractions import Fraction
from functools import lru_cache
import mpmath as mp

def dedekind(h, k):
    s = Fraction(0)
    for r in range(1, k):
        x = Fraction(r, k)
        y = Fraction(h * r % k, k)
        if y != 0:
            s += (x - Fraction(1, 2)) * (y - Fraction(1, 2))
    return s

@lru_cache(maxsize=None)
def omega(h, k):
    return cmath.exp(1j * math.pi * float(dedekind(h % k, k)))

def Kb_direct(k, n):
    tot = 0
    for h in range(k):
        if math.gcd(h, k) == 1:
            tot += omega(h, k) ** 2 / omega(2 * h, k) * cmath.exp(-2j * math.pi * n * h / k)
    return tot

def salie_rootsum(k, D, a):
    """sum_{x mod k, x^2 = D mod k} e(a x / k)"""
    return sum(cmath.exp(2j * math.pi * a * x / k) for x in range(k) if (x * x - D) % k == 0)

def jacobi(a, n):
    a %= n
    res = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0

def zuckerman_pbar(n, K=60):
    mp.mp.dps = 30
    tot = mp.mpf(0)
    for k in range(1, K + 1, 2):
        Kk = Kb_direct(k, n)
        a = mp.pi / k
        x = a * mp.sqrt(n)
        deriv = (a / (2 * n)) * mp.cosh(x) - mp.sinh(x) / (2 * mp.mpf(n) ** 1.5)
        tot += mp.sqrt(k) * mp.mpf(Kk.real) * deriv
    return tot / (2 * mp.pi)

if __name__ == "__main__":
    from series import pbar
    P = pbar(60)
    for n in [1, 5, 10, 30, 60]:
        print("n=%d pbar=%d zuckerman(K=41)=%s" % (n, P[n], mp.nstr(zuckerman_pbar(n, 41), 12)))
    # search for the Salie form:  Kb_k(n) = c_k * sum_{x^2 = -n mod k} e(a x/k)
    print("Salie fit:")
    for k in [3, 5, 7, 9, 11, 13, 15, 21, 25, 27, 33, 35, 45, 49]:
        best = None
        for a in range(1, k):
            if math.gcd(a, k) != 1:
                continue
            ratios = []
            ok = True
            for n in range(0, 2 * k):
                K1 = Kb_direct(k, n)
                R = salie_rootsum(k, -n, a)
                if abs(R) < 1e-9:
                    if abs(K1) > 1e-6:
                        ok = False
                        break
                    continue
                ratios.append(K1 / R)
            if ok and ratios and max(abs(r - ratios[0]) for r in ratios) < 1e-8:
                best = (a, ratios[0])
                break
        print(k, best, "sqrt(k)=%.6f" % math.sqrt(k), "a*4 mod k =", (best[0] * 4) % k if best else None)
