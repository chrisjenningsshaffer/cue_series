"""Numerical verification of the exact formula (Conjecture / Theorem C of RESULTS.md) for A(l/u; n).

For each (l, u): partial sums S_K(n) = sum_{k<=K} T_k(n) against the exact A(l/u; n).
Terms with k <= K0 in mpmath (50 digits); the rest in double precision, with the
h-sums precomputed once per k.

usage: verify.py KMAX NMAX [u ...]
Writes verify_<tag>.json.
"""

from __future__ import annotations

import cmath
import json
import math
import sys
from fractions import Fraction
from multiprocessing import Pool

sys.path.insert(0, '.')
import mpmath as mp  # noqa: E402

from rc import A_exact, dedekind_s, kterm, principal_parts  # noqa: E402

mp.mp.dps = 50
K0 = 8
CUTS = (1, 2, 3, 5, 10, 20, 50, 100, 200, 300, 500, 1000, 2000)


def kdata(l, u, k):
    """{delta: [(h, omega_{h,k} c_h)]} for the cusp sums at level k."""
    out = {}
    for h in range(k):
        if math.gcd(h, k) != 1:
            continue
        pp = principal_parts(l, u, h, k)
        if not pp:
            continue
        om = cmath.exp(1j * math.pi * float(dedekind_s(h, k)))
        for c, d in pp:
            out.setdefault(d, []).append((h, om * c))
    return out


def run(args):
    l, u, KMAX, nlist = args
    data = {k: kdata(l, u, k) for k in range(K0 + 1, KMAX + 1)}
    res = {}
    for n in nlist:
        nn = Fraction(24 * n - 1, 24)
        A = A_exact(l, u, n, mp)
        S = mp.mpf(0)
        Sim = mp.mpf(0)
        row = {}
        for k in range(1, K0 + 1):
            a, b = kterm(l, u, n, k, mp)
            S += a
            Sim += b
            if k in CUTS:
                row[k] = float(S - A)
        Sf = 0.0
        Simf = 0.0
        for k in range(K0 + 1, KMAX + 1):
            tot = 0j
            for d, lst in data[k].items():
                X = 4 * math.pi * math.sqrt(float(d * nn)) / k
                bes = float(d / nn) ** 0.25 * math.sqrt(2 / (math.pi * X)) * math.sinh(X)
                inner = sum(w * cmath.exp(-2j * math.pi * ((n * h) % k) / k) for h, w in lst)
                tot += inner * bes
            v = 2 * math.pi / k * tot
            Sf += v.real
            Simf += v.imag
            if k in CUTS:
                row[k] = float(S - A) + Sf
        res[n] = dict(A=mp.nstr(A, 25), err=row, imag=float(Sim) + Simf)
    return (l, u, res)


def main():
    KMAX = int(sys.argv[1])
    NMAX = int(sys.argv[2])
    us = [int(x) for x in sys.argv[3:]] or [4, 6, 8, 9, 10, 12]
    nlist = list(range(1, NMAX + 1))
    tasks = []
    for u in us:
        for l in range(1, u // 2 + 1):
            if math.gcd(l, u) == 1:
                # split n range for load balance
                for i in range(0, len(nlist), 25):
                    tasks.append((l, u, KMAX, nlist[i:i + 25]))
    with Pool(10) as pool:
        out = pool.map(run, tasks, chunksize=1)
    merged = {}
    for l, u, res in out:
        merged.setdefault(f'{l}/{u}', {}).update({str(n): v for n, v in res.items()})
    tag = f'K{KMAX}_N{NMAX}_' + '_'.join(map(str, us))
    with open(f'verify_{tag}.json', 'w') as f:
        json.dump(merged, f, indent=0)
    # summary
    for key, res in merged.items():
        errs = {K: max(abs(r['err'][K]) for r in res.values() if K in r['err']) for K in CUTS if K <= KMAX}
        worst_n = max(res, key=lambda n: abs(res[n]['err'][max(c for c in CUTS if c <= KMAX)]))
        print(key, 'max_n |S_K - A| :', {K: f'{e:.3g}' for K, e in errs.items()},
              'worst n at Kmax:', worst_n, 'max|imag|', f"{max(abs(r['imag']) for r in res.values()):.2g}")


if __name__ == '__main__':
    main()
