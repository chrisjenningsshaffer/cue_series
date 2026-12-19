"""Exact checks (Laurent polynomials in Q = q^{1/2}, python-flint) of the finite identities:
 (B1')  sum_s (-1)^s q^{s^2+s}[2n;n+2s] = q^{C(n,2)}(-q;q)_n
 (B2')  sum_rho (-1)^{rho+1} Q^{rho(rho+3)/2}[2n+1;n-rho] = (-1)^n Q^{n^2-1}(Q;Q^2)_{n+1}
 (F1)   sum_j (-Q;Q^2)_j Q^{j^2} B_j [2n;2j](q)_{2n-2j}/(q)_{n-j} = (-Q;Q^2)_n Q^{n(n-1)} (-q;q)_n,
        B_j = sum_s (-1)^s q^{-s^2+s}[2j;j+2s]                      (finite form of the D1 inner sums)
 (F2)   sum_j (-q;q)_j q^{C(j+1,2)} H_j [2n+1;2j+1](q)_{2n-2j}/(q)_{n-j} = (-1)^{n+1}(-q;q)_n Q^{n^2-1}(Q;Q^2)_{n+1},
        H_j = sum_rho (-1)^rho q^{(rho-rho^2)/4}[2j+1;j-rho]         (finite form of the D2 inner sums)
 (F1), (F2) are (beta^(7) -> beta^(5)) under the half Bailey step; they are proved in RESULTS.md from
 (LA), (LA') and (B1'), (B2'). This script checks them exactly for n <= NMAX.
 Also: the single-sum formulas for B_j and H_j obtained by inverting (F1), (F2)."""
from qlib import tee_output as _tee; _tee(__file__)
import sys, time
from functools import lru_cache
from flint import fmpz_poly
from qlib import LP

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 30
t0 = time.time()
ONE = fmpz_poly([1])
def Qm(e, c=1): return LP(fmpz_poly([c]), e)
@lru_cache(None)
def poch(a, step, n, sign):
    """prod_{i<n}(1 - sign Q^{a+i step}) as LP (a may be 0 or negative)"""
    r = LP(1)
    for i in range(n):
        r = r * (LP(1) - Qm(a + i * step, sign))
    return r
@lru_cache(None)
def qbinQ(n, k):
    """[n;k] in base q = Q^2, as LP in Q"""
    if n < 0 or k < 0 or k > n: return LP(0)
    if k == 0 or k == n: return LP(1)
    return qbinQ(n - 1, k - 1) + qbinQ(n - 1, k) * Qm(2 * k)
def qq(n): return poch(2, 2, n, 1)              # (q;q)_n
def ratio_poly(n, m):
    """(q)_{2m}/(q)_m = (q^{m+1};q)_m ... general: (q)_{2(n-j)}/(q)_{n-j} = prod_{i=m+1}^{2m}(1-q^i)"""
    return poch(2 * (m + 1), 2, m, 1)
ok = True
@lru_cache(None)
def B(j):
    r = LP(0)
    for s in range(-(j // 2), j // 2 + 1):
        r = r + qbinQ(2 * j, j + 2 * s) * Qm(2 * (-s * s + s), (-1) ** (s % 2))
    return r
@lru_cache(None)
def H(j):
    r = LP(0)
    for rho in range(-j - 1, j + 1):
        r = r + qbinQ(2 * j + 1, j - rho) * Qm((rho - rho * rho) // 2, (-1) ** (rho % 2))
    return r
for n in range(0, NMAX + 1):
    # (B1')
    l = LP(0)
    for s in range(-(n // 2), n // 2 + 1):
        l = l + qbinQ(2 * n, n + 2 * s) * Qm(2 * (s * s + s), (-1) ** (s % 2))
    r = Qm(n * (n - 1)) * poch(2, 2, n, -1)
    ok &= (l == r)
    # (B2')
    l = LP(0)
    for rho in range(-n - 1, n + 1):
        l = l + qbinQ(2 * n + 1, n - rho) * Qm(rho * (rho + 3) // 2, (-1) ** ((rho + 1) % 2))
    r = Qm(n * n - 1, (-1) ** (n % 2)) * poch(1, 2, n + 1, 1)
    ok &= (l == r)
    # (F1)
    l = LP(0)
    for j in range(0, n + 1):
        l = l + poch(1, 2, j, -1) * Qm(j * j) * B(j) * qbinQ(2 * n, 2 * j) * ratio_poly(n, n - j)
    r = poch(1, 2, n, -1) * Qm(n * (n - 1)) * poch(2, 2, n, -1)
    ok &= (l == r)
    # (F2)
    l = LP(0)
    for j in range(0, n + 1):
        l = l + poch(2, 2, j, -1) * Qm(j * (j + 1)) * H(j) * qbinQ(2 * n + 1, 2 * j + 1) * ratio_poly(n, n - j)
    r = poch(2, 2, n, -1) * Qm(n * n - 1, (-1) ** ((n + 1) % 2)) * poch(1, 2, n + 1, 1)
    ok &= (l == r)
    if not ok:
        print("FAIL at n =", n); break
print(f"(B1'), (B2'), (F1), (F2) exact for 0 <= n <= {NMAX}:", ok)
# Inverted forms (single sums for the inner sums of D1, D2):
#  B_L = (q)_{2L} q^{-L^2/2}/(-Q;Q^2)_L * sum_n (-1)^{L-n} q^{C(L-n,2)+C(n,2)} (-Q;Q^2)_n (-q;q)_n /((q)_{L-n}(q)_{2n})
#  H_L = (q)_{2L+1} q^{-C(L+1,2)}/(-q;q)_L * sum_n (-1)^{L-n} q^{C(L-n,2)} (-q;q)_n beta5_n (q)... (see RESULTS.md)
# check the first: multiply by (-Q;Q^2)_L Q^{L^2}:  (-Q;Q^2)_L Q^{L^2} B_L = sum_n (-1)^{L-n} Q^{2C(L-n,2)+2C(n,2)} (-Q;Q^2)_n (-q)_n [2L;2n] (q)_{2L-2n}/(q)_{L-n}
ok2 = True
for L in range(0, NMAX + 1):
    l = poch(1, 2, L, -1) * Qm(L * L) * B(L)
    r = LP(0)
    for n in range(0, L + 1):
        m = L - n
        r = r + Qm(m * (m - 1) + n * (n - 1), (-1) ** (m % 2)) * poch(1, 2, n, -1) * poch(2, 2, n, -1) * qbinQ(2 * L, 2 * n) * ratio_poly(L, m)
    ok2 &= (l == r)
print(f"single-sum (positive-denominator) formula for B_L exact for L <= {NMAX}:", ok2)
print(f"time {time.time()-t0:.1f}s")
