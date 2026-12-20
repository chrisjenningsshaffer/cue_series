"""Sanity check of Theorem A (PROOF.md section 4): partial sums sum_{0<c<=x} S(m~,n~,c)/c for the two representations.

(a) rho_u (Dyson rank, u composite): alpha = beta = x0 = (0,1/u), m~ = -1/24, n~ = n - 1/24, so m~ n~ < 0.
    S(c) = e(-1/8) sum_{d mod c}^* conj(rho_u(g~)_{x0,x0}) e((m~ a + n~ d)/c),  g = (a,b;c,d), principal-branch lift
    (rho_u(g~)_{x0,x0} != 0 iff g in Gamma_1(u)); entries from ../rank_composite/vvmf.rho_entry (exact phases).
    Well-definedness in (a, d) is checked on the fly for small c.
(b) rho_V (overpartition M2-rank): A_{k,lambda}(beta;n), a fixed linear combination of rho_V Kloosterman sums
    (GAPS overpartition (3.1)), from ../overpartition_rank/fast.principal_fast; odd k only.
Reported: P(x) = sum_{c<=x} S(c)/c at x = X/8, X/4, X/2, X, and max_{x<=X} |P(x)| / x^{1/2} and / x^{1/3}.
Theorem A predicts |P(x)| << x^{1/2-delta}; the trivial bound is x.
"""
import sys, time
from fractions import Fraction as Fr
from math import gcd, cos, sin, pi, sqrt
from multiprocessing import Pool
sys.path.insert(0, '../rank_composite'); sys.path.insert(0, '../overpartition_rank')

def ee(t):  # e(t) for a Fraction or float t
    t = float(t) % 1.0
    return complex(cos(2*pi*t), sin(2*pi*t))

def rank_job(args):
    u, n, X = args
    import vvmf
    x0 = (Fr(0), Fr(1, u))
    mt, nt = Fr(-1, 24), Fr(n) - Fr(1, 24)
    P = 0j; rec = {}; mx2 = mx3 = 0.0; checked = 0
    for c in range(u, X+1, u):
        S = 0j
        for d in range(1, c, u) if u > 1 else range(c):
            if gcd(d, c) != 1: continue
            a = pow(d, -1, c); b = (a*d - 1)//c
            y, t = vvmf.rho_entry(x0, (a, b, c, d))
            assert y == x0
            term = ee(-t) * ee(Fr(mt*a + nt*d) / c)
            if c <= 4*u and checked < 40:      # well-definedness: (a,d) -> (a+c, d+c) gives the same term
                a2, d2 = a + c, d + c; b2 = (a2*d2 - 1)//c
                y2, t2 = vvmf.rho_entry(x0, (a2, b2, c, d2))
                term2 = ee(-t2) * ee(Fr(mt*a2 + nt*d2) / c)
                assert abs(term - term2) < 1e-9, (c, d)
                checked += 1
            S += term
        S *= ee(Fr(-1, 8))
        P += S / c
        mx2 = max(mx2, abs(P)/sqrt(c)); mx3 = max(mx3, abs(P)/c**(1/3))
        for xx in (X//8, X//4, X//2, X):
            if c <= xx < c + u: rec[xx] = abs(P)
    return ('rank', u, n, X, rec, mx2, mx3)

def over_job(args):
    r, cc, n, X = args
    import mpmath as mpm
    mpm.mp.dps = 15
    from fast import principal_fast, e
    beta = Fr(r, cc)
    P = {}; rec = {}; mx2 = {}; mx3 = {}
    for k in range(1, X+1, 2):
        A = {}
        for h in range(k):
            if gcd(h, k) != 1: continue
            for (m, C) in principal_fast(beta, h, k):
                A[m] = A.get(m, 0) + complex(C * sqrt(2) * e(Fr(-n*h, k)))
        for m, v in A.items():
            P[m] = P.get(m, 0) + v / k
        for m in P:
            mx2[m] = max(mx2.get(m, 0), abs(P[m])/sqrt(k)); mx3[m] = max(mx3.get(m, 0), abs(P[m])/k**(1/3))
        for xx in (X//8, X//4, X//2, X):
            if k <= xx < k+2: rec[xx] = {m: abs(P[m]) for m in P}
    return ('over', Fr(r, cc), n, X, rec, mx2, mx3)

if __name__ == '__main__':
    t0 = time.time()
    tasks_r = [(8, 1, 8000), (8, 5, 8000), (9, 1, 8000), (10, 3, 8000), (12, 1, 8000)]
    tasks_o = [(1, 3, 1, 3001), (1, 3, 10, 3001), (2, 5, 1, 3001)]
    with Pool(8) as p:
        res_r = p.map(rank_job, tasks_r)
        res_o = p.map(over_job, tasks_o)
    L = ['# kloosterman_partial_sums.py output', '',
         '## (a) rho_u: alpha = beta = (0,1/u), m~ = -1/24, n~ = n - 1/24 (c > 0 only; this is the FORMAL rho_u sum = S+ + S-, a weight-1/2 rho_u^+ sum plus a weight-(-1/2) rho_u^- sum, both covered by Theorem A; formal(-c) != formal(c). The genuine rho_u^+ sums are in rho_u_plus_partial_output.md)', '',
         '| u | n | abs P(X/8) | abs P(X/4) | abs P(X/2) | abs P(X) | max abs P(x)/x^(1/2) | max abs P(x)/x^(1/3) |', '|---|---|---|---|---|---|---|---|']
    for (_, u, n, X, rec, m2, m3) in res_r:
        L.append('| %d | %d | %.3f | %.3f | %.3f | %.3f | %.3f | %.3f |' % (u, n, rec.get(X//8, -1), rec.get(X//4, -1), rec.get(X//2, -1), rec.get(X, -1), m2, m3))
    L += ['', '## (b) rho_V: sum over odd k <= x of A_{k,lambda}(beta;n)/k, for each m = abs(lambda)/2', '',
          '| beta | n | m | abs P(X/8) | abs P(X/4) | abs P(X/2) | abs P(X) | max abs P/x^(1/2) | max abs P/x^(1/3) |', '|---|---|---|---|---|---|---|---|---|']
    for (_, beta, n, X, rec, m2, m3) in res_o:
        for m in sorted(m2):
            vals = [rec.get(xx, {}).get(m, float('nan')) for xx in (X//8, X//4, X//2, X)]
            L.append('| %s | %d | %s | %s | %.3f | %.3f |' % (beta, n, m, ' | '.join('%.3f' % v for v in vals), m2[m], m3[m]))
    L.append('\nX = %s (rank), %s (overpartition). Run time %.0f s.' % (tasks_r[0][2], tasks_o[0][3], time.time()-t0))
    open('kloosterman_partial_sums_output.md', 'w').write('\n'.join(L)+'\n'); print('\n'.join(L))
