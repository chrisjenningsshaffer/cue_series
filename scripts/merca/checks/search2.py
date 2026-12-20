# General version: 24P m + b^2 = square, any P >= 2 coprime to 3 (P may be even).
# Roots c of c^2 = b^2 (mod 24P) in (0, M), M = 12P; signs eps with eps_{M-c} = eps_c, so the
# left side is a signed sum of bilateral theta series sum_{k in Z} q^{((Mk+c)^2-b^2)/24P}.
# Also the alternating variant: eps_{M-c} = -eps_c with an extra factor (-1)^k.
# Test whether it equals prod (1-q^n)^{e_n} with e_n periodic of period dividing mult*P*... (given).
import sys
from math import gcd
from itertools import product
def series(P, b, sgn, roots, M, N, alt):
    f = [0]*(N+1)
    for c in roots:
        k = 0
        while True:
            S = M*k + c; a = (S*S - b*b)//(24*P)
            if a > N: break
            f[a] += sgn[c]*(-1)**(k*alt); k += 1
    return f
def exponents(f, N):
    L = [0]*(N+1)
    for m in range(1, N+1):
        L[m] = m*f[m] - sum(L[i]*f[m-i] for i in range(1, m))
    e = [0]*(N+1)
    for d in range(1, N+1):
        s = -L[d] - sum(dd*e[dd] for dd in range(1, d) if d % dd == 0)
        if s % d: return None
        e[d] = s//d
        if abs(e[d]) > 3: return None
    return e
def run(P, per):
    M = 12*P; N = 2*per + 20
    seen = set(); hits = []
    for b in range(1, M, 2):
        if gcd(b, 6*P) != 1: continue
        roots = tuple(c for c in range(1, M) if (c*c - b*b) % (24*P) == 0)
        if roots in seen: continue
        seen.add(roots); b0 = min(roots)
        reps = [c for c in roots if c < M//2]
        for alt, sg in product((0, 1), product((1, -1), repeat=len(reps)-1)):
            s = dict(zip(reps, (1,)+sg)); s.update({M-c: (-1)**alt*s[c] for c in reps})
            f = series(P, b0, s, roots, M, N, alt)
            e = exponents(f, N)
            if e is None: continue
            if all(e[n] == e[n+per] for n in range(1, N-per+1)):
                hits.append((b0, alt, {c: s[c] for c in reps}))
    return len(seen), hits
mult = int(sys.argv[1])
for P in map(int, sys.argv[2:]):
    ncls, hits = run(P, mult*P)
    print(f"P={P} (24P={24*P}): classes={ncls}, hits={len(hits)}", [h[0] for h in hits])
