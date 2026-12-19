"""Test an Ahlgren-Andersen / Zagier-type sinh series for the coefficients of the
weakly holomorphic weight-3/2 form

    hbar(tau) = (2E_2(2tau) - E_2(tau)) * eta(2tau)/eta(tau)^2 = sum c(n) q^n
              = 12 q d/dq Pbar + E_2(2tau) Pbar        (level-2 Serre derivative of Pbar, times 12)

Candidate:  c(n) = 2 * sum_{k odd} S_n(k) sinh(pi sqrt(n)/k) + (Eisenstein / class-number part),
            S_n(k) = sum_{y mod k, 4y^2+n = 0 mod k} e(y/k)
"""
import sys, math
import mpmath as mp
from sympy import divisors
from series import pbar, mul, E2, hurwitz

mp.mp.dps = 30

def rootsum_table(n, K):
    """S[k] for odd k <= K, by enumerating y and the odd divisors k > y of 4y^2+n."""
    S = [0.0] * (K + 1)
    for y in range(0, K + 1):
        m = 4 * y * y + n
        for k in divisors(m):
            if k % 2 == 1 and y < k <= K:
                # y and (k - y) are both roots unless y = 0 or 2y = k (k odd => only y=0)
                S[k] += math.cos(2 * math.pi * y / k)
    return S

def T(n, K):
    S = rootsum_table(n, K)
    tot = mp.mpf(0)
    out = {}
    marks = sorted(set([K // 8, K // 4, K // 2, K]))
    for k in range(1, K + 1, 2):
        if S[k]:
            tot += 2 * S[k] * mp.sinh(mp.pi * mp.sqrt(n) / k)
        if k in marks or k + 1 in marks:
            out[k] = tot
    return out

if __name__ == "__main__":
    N = 60
    P = pbar(N)
    c = [12 * n * P[n] + x for n, x in enumerate(mul(P, E2(N, 2), N))]
    K = int(sys.argv[1]) if len(sys.argv) > 1 else 4000
    print("c(n) =", c[:12])
    for n in list(range(1, 17)) + [20, 23, 31, 40]:
        out = T(n, K)
        vals = [float(v) for v in out.values()]
        Dn = [c[n] - v for v in vals]
        print("n=%2d c=%d  D(n) at K/8..K: %s   H(n)=%s" % (n, c[n], " ".join("%.4f" % d for d in Dn), hurwitz(n)))
