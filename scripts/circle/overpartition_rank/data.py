"""Exact data for the overpartition M_2-rank (and Dyson rank).

- brute-force M_2-rank of overpartitions (Lovejoy's definition) for small n;
- exact N2bar(m, n) from the generating function O_2(z;q) for n <= NMAX;
- N2bar(a, c; n) = #{overpartitions of n with M_2-rank = a mod c}.
"""
import sys
from functools import lru_cache
from fractions import Fraction

def overpartitions(n, maxpart=None):
    """Yield overpartitions of n as lists of (part, overlined) with parts nonincreasing.
    For each part size: multiplicity m>=0 and, if m>=1, whether the first occurrence is overlined."""
    if maxpart is None: maxpart = n
    if n == 0:
        yield []
        return
    for p in range(min(n, maxpart), 0, -1):
        for m in range(1, n // p + 1):
            for ov in (False, True):
                for rest in overpartitions(n - m * p, p - 1):
                    yield [(p, ov)] + [(p, False)] * (m - 1) + rest

def m2rank(op):
    if not op: return 0
    l, lov = op[0]
    npar = len(op)
    nodd_nonov = sum(1 for (p, ov) in op if p % 2 == 1 and not ov)
    chi = 1 if (l % 2 == 1 and not lov) else 0
    return -(-l // 2) - npar + nodd_nonov - chi

def dysonrank(op):
    if not op: return 0
    return op[0][0] - len(op)

def gf_O(d, NMAX):
    """Coefficients M_d(m,n) for n<=NMAX as dict n -> {m: count}, from
    O_d(z;q) = (-q)_inf/(q)_inf (1 + 2 sum_{n>=1} (1-z)(1-1/z)(-1)^n q^{n^2+dn}/((1-zq^{dn})(1-q^{dn}/z)))."""
    # Laurent polynomials in z: dict m->int; power series in q: list of dicts
    N = NMAX
    # pbar(n)
    pb = [0] * (N + 1); pb[0] = 1
    # (-q)_inf/(q)_inf = prod (1+q^k)/(1-q^k)
    for k in range(1, N + 1):
        # multiply by 1/(1-q^k)
        for i in range(k, N + 1): pb[i] += pb[i - k]
        # multiply by (1+q^k)
        for i in range(N, k - 1, -1): pb[i] += pb[i - k]
    # S(z,q) = 1 + 2 sum_n (-1)^n q^{n^2+dn} (1-z)(1-1/z) / ((1-zx)(1-x/z)), x=q^{dn}
    # (1-z)(1-1/z) x^0 /((1-zx)(1-x/z)) = sum_{r,s>=0} (1-z)(1-1/z) z^{r-s} x^{r+s}
    S = [dict() for _ in range(N + 1)]
    S[0][0] = 1
    n = 1
    while n * n + d * n <= N:
        base = n * n + d * n
        x = d * n
        sg = (-1) ** n
        # sum over r,s with base + x(r+s) <= N
        tmax = (N - base) // x
        for t in range(tmax + 1):
            e = base + x * t
            # sum_{r+s=t} z^{r-s} times (1-z)(1-1/z) = 2 - z - 1/z
            for r in range(t + 1):
                j = r - (t - r)
                for (dm, cf) in ((0, 2), (1, -1), (-1, -1)):
                    mm = j + dm
                    S[e][mm] = S[e].get(mm, 0) + 2 * sg * cf
        n += 1
    out = [dict() for _ in range(N + 1)]
    for i in range(N + 1):
        if pb[i] == 0: continue
        for j in range(N + 1 - i):
            for mm, cf in S[j].items():
                if cf: out[i + j][mm] = out[i + j].get(mm, 0) + pb[i] * cf
    return pb, out

def counts_mod(table, c):
    """table[n] = {m: count} -> list over n of [N(a,c;n) for a in range(c)]."""
    res = []
    for row in table:
        v = [0] * c
        for mm, cf in row.items(): v[mm % c] += cf
        res.append(v)
    return res

if __name__ == "__main__":
    NB = 14
    from collections import Counter
    pb, O2 = gf_O(2, NB)
    _, O1 = gf_O(1, NB)
    ok = True
    for n in range(NB + 1):
        c2 = Counter(); c1 = Counter(); cnt = 0
        for op in overpartitions(n):
            c2[m2rank(op)] += 1; c1[dysonrank(op)] += 1; cnt += 1
        a2 = {k: v for k, v in O2[n].items() if v}
        a1 = {k: v for k, v in O1[n].items() if v}
        good = (dict(c2) == a2) and (dict(c1) == a1) and cnt == pb[n]
        ok &= good
        print(n, cnt, pb[n], "M2 ok" if dict(c2) == a2 else "M2 MISMATCH", "Dyson ok" if dict(c1) == a1 else "Dyson MISMATCH")
    print("ALL OK" if ok else "FAIL")
