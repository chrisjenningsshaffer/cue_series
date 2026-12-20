"""Theorem A sanity check with the genuine rho_u^+ Kloosterman sums S^{rho_u^+}_{Q_m, P e_x0}(m, nu, k) (= GAPS's k-sums
G_k, see rho_u_plus_sums.py), u = 8, 9, 12, n = 1: partial sums P(x) = sum_{k<=x} S_k/k for each principal exponent m."""
import sys, math, time
from fractions import Fraction as Fr
from multiprocessing import Pool
sys.path.insert(0, '../rank_composite')

def job(args):
    u, l, n, X = args
    import vvmf
    from cmath import exp, pi
    x0 = (Fr(0), Fr(l, u)); nu = Fr(24*n - 1, 24)
    PP = {}
    def pp(y):
        if y not in PP: PP[y] = vvmf.principal_part(*y)
        return PP[y]
    ee = lambda t: exp(2j*pi*(float(t) % 1.0))
    P = {}; rec = {}; mx3 = {}
    for k in range(1, X+1):
        G = {}
        for h in range(k):
            if math.gcd(h, k) != 1: continue
            d0 = 0 if k == 1 else pow(h, -1, k)
            beta = (h*d0 - 1)//k
            y, t = vvmf.rho_entry(x0, (h, beta, k, d0))
            for m, c in pp(y):
                if m >= 0: continue
                G[m] = G.get(m, 0) + ee(t)*complex(c)*ee(Fr(-m*d0, k) - nu*Fr(h, k))
        for m, v in G.items():
            P[m] = P.get(m, 0) + v*ee(Fr(1, 8))/k
        for m in P: mx3[m] = max(mx3.get(m, 0), abs(P[m])/k**(1/3))
        if k in (X//8, X//4, X//2, X): rec[k] = {m: abs(P[m]) for m in P}
    return (u, l, n, X, rec, mx3)

if __name__ == '__main__':
    t0 = time.time()
    tasks = [(8, 1, 1, 2000), (9, 2, 1, 2000), (12, 5, 1, 2000), (8, 3, 5, 2000)]
    with Pool(4) as p: res = p.map(job, tasks)
    L = ['# rho_u_plus_partial.py output', '', 'Genuine rho_u^+ sums S_{Q_m, P e_x0}(m, n - 1/24, k) (no factor 2), partial sums P(x) = sum_{k<=x} S_k/k.', '',
         '| u | l | n | m | abs P(X/8) | abs P(X/4) | abs P(X/2) | abs P(X) | max abs P(x)/x^(1/3) |', '|---|---|---|---|---|---|---|---|---|']
    for (u, l, n, X, rec, mx3) in res:
        for m in sorted(mx3):
            L.append('| %d | %d | %d | %s | %s | %.3f |' % (u, l, n, m, ' | '.join('%.3f' % rec[x][m] for x in (X//8, X//4, X//2, X)), mx3[m]))
    L.append('\nX = 2000. Run time %.0f s.' % (time.time() - t0))
    open('rho_u_plus_partial_output.md', 'w').write('\n'.join(L) + '\n'); print('\n'.join(L))
