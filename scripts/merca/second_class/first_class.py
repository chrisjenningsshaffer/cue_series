"""Every first-class hit (ntheta = 2) is the quintuple product identity.  Output: first_class.out

Quintuple product:  sum_{S = +-1 (6)} (S/3) z^{(S-1)/2} q^{(S^2-1)/24} = (q, z, q/z; q)(q z^2, q/z^2; q^2).
With q -> q^N, z -> eps q^c and x = N S + 6c the left side is
  sum (S/3) eps^{(S-1)/2} q^{(x^2 - (N+6c)^2)/(24N)},
a sum of a periodic sign over a periodic set of x with quadratic exponents.  For a
hit (K, b=1, psi) we look for (N, c, eps) whose product
  Q_N(eps q^c) = (q^N, eps q^c, eps q^{N-c}; q^N)(q^{N+2c}, q^{N-2c}; q^{2N})
has the hit's exponent pattern, and then compare the two series coefficient by
coefficient past the exponent of the root 2H + b: both are 'periodic sign on the
root set' series, so agreement there (one full period of signs) is agreement
everywhere.  This proves the hit from the quintuple product identity.
"""
import json
import sys
from math import gcd

from engine import search_class, period_U, roots_mod


def quintuple_pattern(N, c, eps):
    """exponent pattern e_n (period 2N) of Q_N(eps q^c), or None if not a pure product."""
    L = 2 * N
    e = [0] * (L + 1)

    def add(a, m, s=1):  # (q^a; q^m), a > 0
        for n in range(a, L + 1, m):
            e[n] += s

    add(N, N)
    if eps == 1:
        add(c, N)
        add(N - c, N)
    else:  # (-x; Q) = (x^2; Q^2)/(x; Q)
        add(2 * c, 2 * N)
        add(c, N, -1)
        add(2 * (N - c), 2 * N)
        add(N - c, N, -1)
    add(N + 2 * c, 2 * N)
    add(N - 2 * c, 2 * N)
    return e[1:]


def series_lhs(K, b, H, pat, nmax):
    RH = roots_mod(K, b, H)
    psi = {S: (pat[S] if 2 * S <= H else pat[H - S]) for S in RH}
    f = [0] * (nmax + 1)
    k = 0
    while True:
        done = True
        for r in RH:
            S = k * H + r
            a = (S * S - b * b) // K
            if a <= nmax:
                done = False
                f[a] += psi[S % H]
        if done:
            return f
        k += 1


def series_quintuple(N, c, eps, nmax):
    """q^{-s} * sum_{S=+-1 (6)} (S/3) eps^{(S-1)/2} q^{N(S^2-1)/24 + c(S-1)/2}, normalised."""
    terms = {}
    for S in range(-6 * 400 - 1, 6 * 400 + 2):
        if S % 6 not in (1, 5):
            continue
        ex = N * (S * S - 1) // 24 + c * (S - 1) // 2
        sg = (1 if S % 6 == 1 else -1) * (eps ** (((S - 1) // 2) % 2))
        terms[ex] = terms.get(ex, 0) + sg
    m = min(k for k, v in terms.items() if v)
    f = [0] * (nmax + 1)
    for k, v in terms.items():
        if 0 <= k - m <= nmax:
            f[k - m] += v
    lead = f[0]
    return [x * lead for x in f]


def match(K, pat, L, e, H):
    for N in sorted({L, L // 2} - {0}):
        if 2 * N % L:
            continue
        n0 = next((n for n in range(1, L + 1) if e[n - 1]), N)
        cands = {n0, N - n0, (N - n0) // 2, n0 // 2}
        cands = sorted(c for c in cands if 0 <= c <= N // 2)
        for c in cands:
            for eps in (1, -1):
                if eps == 1 and c == 0:
                    continue
                q = quintuple_pattern(N, c, eps)
                if q is None:
                    continue
                if all(q[n - 1] == e[(n - 1) % L] for n in range(1, 2 * N + 1)):
                    nmax = ((2 * H + 1) ** 2 - 1) // K + 2
                    if series_lhs(K, 1, H, pat, nmax) == series_quintuple(N, c, eps, nmax):
                        return N, c, eps
    return None


def main():
    tags = sys.argv[1:] or ['A', 'B']
    out = open('first_class.out', 'w')
    for tag in tags:
        rs = [json.loads(l) for l in open(f'search_{tag}.jsonl')]
        tot = ok = 0
        bad = []
        types = {}
        for r in sorted(rs, key=lambda r: r['K']):
            if r['ntheta'] != 2 or not r['hits']:
                continue
            K = r['K']
            res = search_class(K, 1)
            for pat, L, e in res['hits']:
                tot += 1
                m = match(K, pat, L, e, res['H'])
                if m:
                    ok += 1
                    types[m[2]] = types.get(m[2], 0) + 1
                    if K <= 400 or tot % 200 == 0:
                        out.write(f"K={K} L={L}: Q_N(eps q^c) with N={m[0]} c={m[1]} eps={m[2]:+d}\n")
                else:
                    bad.append((K, L))
        line = (f"== search {tag}: first-class hits {tot}; proved to be quintuple specialisations: {ok}; "
                f"by eps: {types}; unmatched: {bad[:20]}")
        print(line)
        out.write(line + '\n')
    out.close()


if __name__ == '__main__':
    main()
