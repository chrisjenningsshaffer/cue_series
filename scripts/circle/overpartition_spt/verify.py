"""Numerical verification of the transcendental (Ahlgren-Andersen type) formulas.

(B1) sptbar1(n) = (1/4) sum_{k odd} S_n(k) sinh(pi sqrt(n)/k) - n pbar(n),
     S_n(k) = sum_{y mod k, 4y^2+n = 0 (k)} e(y/k).
(B2) M2spt(n) = (-1)^n [ H(8n-1)/2 + (1/16) sum_{c = 0 (16)} S_D(c) sinh(4 pi sqrt(D)/c) ] - D pdo(n)/16,
     D = 8n-1,  S_D(c) = sum_{x mod c, x^2 = -D (c)} e(2x/c).

Usage: verify.py K n1 n2 [step]
"""
import sys, json, time
import mpmath as mp
from series import pbar, pdo, spt_family, hurwitz
from rootsums import RootSums

K = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
n1 = int(sys.argv[2]) if len(sys.argv) > 2 else 1
n2 = int(sys.argv[3]) if len(sys.argv) > 3 else 40
step = int(sys.argv[4]) if len(sys.argv) > 4 else 1
mp.mp.dps = 60
N = n2
P = pbar(N); Q = pdo(N); fam = spt_family(N)
res = []
t0 = time.time()
for n in range(n1, n2 + 1, step):
    # (B1)
    R = RootSums(4, n, K)
    sq = mp.sqrt(n)
    tot = mp.mpf(0)
    partial = {}
    for k in range(1, K + 1, 2):
        prec = k <= 400
        s = R.S(k, 1, prec=prec)
        if s:
            tot += (s if prec else mp.mpf(s)) * mp.sinh(mp.pi * sq / k)
        if k in (K // 4 - 1, K // 4 + 1, K // 2 - 1, K // 2 + 1, K - 1, K):
            partial[k] = tot
    pred1 = tot / 4 - n * P[n]
    err1 = float(pred1 - fam["sptbar1"][n])
    # (B2)
    D = 8 * n - 1
    R2 = RootSums(1, D, K)
    tot2 = mp.mpf(0)
    sqD = mp.sqrt(D)
    for c in range(16, K + 1, 16):
        prec = c <= 1600
        s = R2.S(c, 2, prec=prec)
        if s:
            tot2 += (s if prec else mp.mpf(s)) * mp.sinh(4 * mp.pi * sqD / c)
    H = hurwitz(D)
    pred2 = (-1) ** n * (mp.mpf(H.numerator) / H.denominator / 2 + tot2 / 16) - mp.mpf(D * Q[n]) / 16
    err2 = float(pred2 - fam["M2spt"][n])
    res.append(dict(n=n, sptbar1=fam["sptbar1"][n], err_B1=err1, M2spt=fam["M2spt"][n], err_B2=err2))
    print("n=%4d  sptbar1=%-36d err(B1)=%+.4f   M2spt=%-28d err(B2)=%+.4f   [%.0fs]" %
          (n, fam["sptbar1"][n], err1, fam["M2spt"][n], err2, time.time() - t0), flush=True)
print("max |err B1| = %.4f, max |err B2| = %.4f  (K = %d)" %
      (max(abs(r["err_B1"]) for r in res), max(abs(r["err_B2"]) for r in res), K))
json.dump(dict(K=K, results=res), open("verify_%d_%d_%d.json" % (K, n1, n2), "w"), indent=1)
