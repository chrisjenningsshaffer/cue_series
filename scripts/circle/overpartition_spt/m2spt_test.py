"""M2spt: check ABL's identity and test a Zagier-type sinh series for
gbar(tau) = E(8tau) eta(8tau)/eta(16tau)^2 = q^{-1} + O(q^7),  E = 2E2(2tau) - E2(tau).

G(n) := coefficient of q^{8n-1} in gbar = [E(Q) pdo(-Q)]_n   (Q = q^8).
Candidate: G(n) = beta*H(8n-1) + sum_{c = 0 mod L} S_D(c) sinh(4 pi sqrt(D)/c),
           D = 8n-1,  S_D(c) = sum_{x mod c, x^2 = -D mod c} e(2x/c)  (Zagier's sums).
"""
import sys, math
from fractions import Fraction
import mpmath as mp
from series import pdo, mul, E2, spt_family, hurwitz

N = 40
D_ = pdo(N)
pm = [(-1) ** n * D_[n] for n in range(N + 1)]
E = [2 * a - b for a, b in zip(E2(N, 2), E2(N, 1))]
G = mul(E, pm, N)
fam = spt_family(N)
ok = all(hurwitz(8 * n - 1) - (-1) ** n * fam["M2spt"][n] == Fraction(G[n] + (8 * n - 1) * pm[n], 16)
         for n in range(1, N + 1))
print("ABL: H(8n-1) - (-1)^n M2spt(n) = (G(n) + (8n-1)(-1)^n pdo(n))/16 :", ok)
print("G =", G[:10])

def zagier_sum(D, L, Cmax):
    """sum over c = 0 mod L, c <= Cmax of S_D(c) sinh(4 pi sqrt(D)/c), via x enumeration."""
    # S_D(c) = sum_{x mod c, x^2 = -D (c)} e(2x/c); enumerate x in [0, c) with c | x^2 + D
    from sympy import divisors
    S = {}
    for x in range(0, Cmax + 1):
        for c in map(int, divisors(x * x + D)):
            if c % L == 0 and x < c <= Cmax:
                S[c] = S.get(c, 0.0) + math.cos(4 * math.pi * x / c)
    tot = mp.mpf(0)
    for c, s in S.items():
        tot += s * mp.sinh(4 * mp.pi * mp.sqrt(D) / c)
    return tot

Cmax = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
for L in [16, 8]:
    print("L =", L)
    for n in range(1, 13):
        Dn = 8 * n - 1
        z = zagier_sum(Dn, L, Cmax)
        print("  n=%2d D=%3d G=%8d  sinh-sum=%14.4f  G-sum=%10.4f  -G-sum=%10.4f  H(D)=%s" %
              (n, Dn, G[n], float(z), G[n] - float(z), -G[n] - float(z), hurwitz(Dn)))
