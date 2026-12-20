"""Leading asymptotics (Corollary B2 of RESULTS.md).

For each l/u: the k-terms whose sinh-argument pi sqrt(24 delta (24n-1))/(6k) is largest give
A(l/u; n) ~ T_dom(n).  We list the dominant (k, delta) and compare T_dom(n)/A(l/u; n).
"""
import sys, math
from fractions import Fraction
sys.path.insert(0, '.')
import mpmath as mp
from rc import kterm, A_exact, principal_parts_data, Nmod

mp.mp.dps = 50


def growth(l, u, k):
    """max over the principal parts at level k of sqrt(24 delta)/k (0 if none)."""
    best = 0.0
    for h in range(k):
        if math.gcd(h, k) != 1:
            continue
        for A, ph, nus, d in principal_parts_data(l, u, h, k):
            best = max(best, math.sqrt(24 * float(d)) / k)
        break  # beta = {k l/u} does not depend on h, so delta's do not either
    return best


def dominant(l, u, kmax=200):
    g = {k: growth(l, u, k) for k in range(1, kmax + 1)}
    m = max(g.values())
    return m, [k for k, v in g.items() if abs(v - m) < 1e-12]


if __name__ == '__main__':
    print('| l/u | dominant k | growth c (A ~ e^{c pi sqrt(24n)/6}) | T_dom/A at n=200 | n=500 | n=1000 |')
    print('|---|---|---|---|---|---|')
    for (l, u) in [(1, 8), (3, 8), (1, 9), (2, 9), (4, 9), (1, 10), (3, 10), (1, 12), (5, 12), (1, 14), (3, 14), (5, 14), (1, 16), (3, 16), (5, 16), (7, 16)]:
        c, ks = dominant(l, u)
        rat = []
        for n in (200, 500, 1000):
            T = sum(kterm(l, u, n, k, mp)[0] for k in ks)
            rat.append(mp.nstr(T / A_exact(l, u, n, mp), 8))
        print(f'| {l}/{u} | {ks} | {c:.6f} | ' + ' | '.join(rat) + ' |')

    # rank differences for u = 8, 10, 12: N(a,u;n) - N(b,u;n) = (2/u) sum_{l<u/2} (cos(2pi a l/u) - cos(2pi b l/u)) A(l/u;n) (+ l=u/2 term)
    print('\nRank differences: leading term from the dominant l/u (here l = 1 at k = 1 for u >= 8):')
    for u, a, b in [(8, 0, 4), (8, 1, 3), (10, 0, 5), (12, 0, 6), (12, 1, 5), (16, 0, 8)]:
        for n in (300, 1000):
            v = Nmod(u, n)
            diff = v[a] - v[b]
            lead = mp.mpf(2) / u * (mp.cos(2 * mp.pi * a / u) - mp.cos(2 * mp.pi * b / u)) * kterm(1, u, n, 1, mp)[0]
            print(f'  u={u}, N({a},{u};{n}) - N({b},{u};{n}) = {diff},  leading term = {mp.nstr(lead, 12)},  ratio = {mp.nstr(diff / lead, 10)}')
