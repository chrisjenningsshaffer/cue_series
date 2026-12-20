# Small exploratory search: for 24P m + b^2 = square, with signs eps_c (-1)^k on the roots c of
# c^2 = b^2 (mod 24P) in (0,6P) (paired so that eps_{6P-c} = -eps_c, as in the JTP reduction),
# test whether sum_n (+/-) q^{a_n} is an infinite product prod (1-q^n)^{e_n} with e_n periodic mod P.
# P prime (power): 4 roots -> 2 theta products (first class).  P = p*r: 8 roots -> 4 products (second class).
import sys
from fractions import Fraction
from math import gcd
from itertools import product

def series(P, b, signs, roots, N):
    f = [0]*(N+1)
    for c, e in zip(roots, signs):
        k = 0
        while True:
            S = 6*P*k + c
            a = (S*S - b*b)//(24*P)
            if a > N: break
            f[a] += e*(-1)**k
            k += 1
    return f

def exponents(f, N):
    # f[0] = 1; find e_n with f = prod (1-q^n)^{e_n}; return list or None if non-integral early
    L = [0]*(N+1)  # q f'/f
    for m in range(1, N+1):
        L[m] = m*f[m] - sum(L[i]*f[m-i] for i in range(1, m))
    e = [0]*(N+1)
    for d in range(1, N+1):
        s = -L[d] - sum(dd*e[dd] for dd in range(1, d) if d % dd == 0)
        if s % d: return None
        e[d] = s//d
    return e

def run(P, extra=20, mult=1):
    N = 2*mult*P + extra
    seen = set(); hits = []
    for b in range(1, 6*P, 2):
        if gcd(b, 6*P) != 1: continue
        roots = tuple(c for c in range(1, 6*P) if (c*c - b*b) % (24*P) == 0)
        if roots in seen: continue
        seen.add(roots)
        b0 = min(roots)                      # normalize so a_0 = 0
        small = [c for c in roots if c < 3*P]
        for sg in product((1, -1), repeat=len(small)-1):
            sgn = dict(zip(small, (1,) + sg))
            signs = [sgn[c] if c < 3*P else -sgn[6*P-c] for c in roots]
            f = series(P, b0, signs, roots, N)
            e = exponents(f, N)
            if e is None: continue
            if max(abs(x) for x in e[1:]) > 3: continue
            if all(e[n] == e[n+mult*P] for n in range(1, N-mult*P+1)):
                hits.append((b0, dict(zip(small, (1,)+sg)), [n for n in range(1, P+1) if e[n]] , [e[n] for n in range(1, P+1) if e[n]]))
    return len(seen), hits

MULT = int(sys.argv[1])
for P in map(int, sys.argv[2:]):
    ncls, hits = run(P, mult=MULT)
    print(f"P={P}: root classes={ncls}, product hits={len(hits)}")
    for h in hits: print("   b0=%d signs=%s  e_n!=0 at n mod P: %s values %s" % h)
