"""(1) Salie evaluation:  Kb_k(n) = sqrt(k) * S_n(k)  for odd k, where
      Kb_k(n) = sum_h omega(h,k)^2/omega(2h,k) e(-nh/k)   (Zuckerman's overpartition sum),
      S_n(k)  = sum_{y mod k, 4y^2+n = 0 (k)} e(y/k).
(2) Bessel form of Zuckerman's formula:
      pbar(n) = pi/(4 sqrt 2) n^{-3/4} sum_{k odd} S_n(k) k^{-1/2} I_{3/2}(pi sqrt(n)/k).
(3) Growth of the partial sums  sum_{k <= x, k odd} S_n(k)  and  sum_{k<=x} Kb_k(n)/k.
(4) The same for the Zagier sums S_D(c), c = 0 mod 16, D = 8n-1.
"""
import math
import mpmath as mp
from kloosterman import Kb_direct
from rootsums import RootSums
from series import pbar

print("(1) Salie evaluation, odd k <= 99, 0 <= n < 2k:")
worst = 0
for k in range(1, 100, 2):
    R = RootSums(4, 0, k)
    for n in range(0, 2 * k):
        R.b = n; R.cache = {}
        s = R.S(k, 1) if k > 1 else 1.0
        kd = Kb_direct(k, n)
        worst = max(worst, abs(kd - math.sqrt(k) * s))
print("   max |Kb_k(n) - sqrt(k) S_n(k)| =", worst)

print("(2) Bessel form of Zuckerman, K = 4001:")
mp.mp.dps = 30
P = pbar(200)
for n in [1, 2, 7, 50, 200]:
    R = RootSums(4, n, 4001)
    tot = mp.mpf(0)
    for k in range(1, 4002, 2):
        s = R.S(k, 1, prec=True)
        if s:
            tot += s / mp.sqrt(k) * mp.besseli(1.5, mp.pi * mp.sqrt(n) / k)
    val = mp.pi / (4 * mp.sqrt(2)) * mp.mpf(n) ** (-0.75) * tot
    print("   n=%d pbar=%d  series=%s" % (n, P[n], mp.nstr(val, 15)))

print("(3) partial sums A_n(x) = sum_{k<=x odd} S_n(k), and B_n(x) = sum_{k<=x odd} Kb_k(n)/k:")
X = 200000
for n in [1, 2, 3, 5, 23, 100]:
    R = RootSums(4, n, X)
    A = 0.0; B = 0.0
    marks = {1000, 10000, 50000, 100000, 200000}
    row = []
    for k in range(1, X + 1, 2):
        s = R.S(k, 1)
        A += s; B += s / math.sqrt(k)
        if k + 1 in marks:
            row.append("x=%d: A=%.1f (A/sqrt x=%.2f) B=%.3f" % (k + 1, A, A / math.sqrt(k + 1), B))
    print("   n=%d  " % n + " | ".join(row))

print("(4) Zagier sums Z_D(x) = sum_{c<=x, 16|c} S_D(c):")
for n in [1, 2, 3, 10]:
    D = 8 * n - 1
    R = RootSums(1, D, X)
    A = 0.0
    row = []
    for c in range(16, X + 1, 16):
        A += R.S(c, 2)
        if c in (1008, 10000, 50000, 100000, 200000):
            row.append("x=%d: Z=%.1f (Z/sqrt x=%.2f)" % (c, A, A / math.sqrt(c)))
    print("   D=%d  " % D + " | ".join(row))
