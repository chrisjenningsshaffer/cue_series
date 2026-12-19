"""Test: (-1)^n (8n-1) pdo(n) = sum_{c = 0 mod 16} S_D(c) sqrt(pi x/2) I_{3/2}(x),
x = 4 pi sqrt(D)/c, D = 8n-1, S_D(c) = sum_{x^2 = -D mod c} e(2x/c).
(If true, this is a Rademacher-type formula for partitions without repeated odd parts.)"""
import math, sys
import mpmath as mp
from sympy import divisors
from series import pdo

mp.mp.dps = 25
N = 30
P = pdo(N)
Cmax = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
for n in range(1, 13):
    D = 8 * n - 1
    S = {}
    for x in range(0, Cmax + 1):
        for c in map(int, divisors(x * x + D)):
            if c % 16 == 0 and x < c <= Cmax:
                S[c] = S.get(c, 0.0) + math.cos(4 * math.pi * x / c)
    Y = mp.mpf(0)
    for c, s in S.items():
        X = 4 * mp.pi * mp.sqrt(D) / c
        Y += s * mp.sqrt(mp.pi * X / 2) * mp.besseli(1.5, X)
    print(n, (-1) ** n * D * P[n], mp.nstr(Y, 12))
