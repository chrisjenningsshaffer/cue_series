"""Numerical check of the Kloosterman bound (Lemma 4 of RESULTS.md).

  K_k(lambda, l) = sum_{h mod k}^* omega_{h,k} e(l h'/k) Ghat_{h,k}(lambda)
                 = sum_{0 < nu < 12k} psi(nu) e(lambda nu/(12k)) S_eta(m_nu, l; k),
  S_eta(m, l; k) = sum_{h mod k}^* omega_{h,k} e((-m h + l h')/k),  m_nu = nhat + (1 - nu^2)/24.

Lemma 4 asserts |K_k(lambda, l)| <= C_eps n^{1/2} k_0 k^{1+eps} uniformly in lambda and l, where
k_0 is the {2,3}-part of k (the trivial bound is ~ k^{3/2}).  We tabulate
max_{lambda, l} |K_k| / k for a sample of k.
"""

from __future__ import annotations

import cmath
import math
import os
import sys
from fractions import Fraction
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from decomposition import psi1, psi3  # noqa: E402


def dedekind_s(h: int, k: int) -> Fraction:
    """s(h, k) by the reciprocity algorithm."""
    h %= k
    if h == 0:
        return Fraction(0)
    # s(h,k) + s(k,h) = (h/k + k/h + 1/(hk))/12 - 1/4
    return (Fraction(h, k) + Fraction(k, h) + Fraction(1, h * k)) / 12 - Fraction(1, 4) - dedekind_s(k, h)


def k0_part(k: int) -> int:
    k0 = 1
    for p in (2, 3):
        while k % p == 0:
            k //= p
            k0 *= p
    return k0


def job(args):
    b, n, k, ells = args
    psi = psi1 if b == 1 else psi3
    N24 = 24 * n + (0 if b == 1 else 8)
    units = [h for h in range(k) if math.gcd(h, k) == 1]
    om = {}
    hp = {}
    for h in units:
        s = dedekind_s(h, k) if k > 1 else Fraction(0)
        om[h] = cmath.exp(1j * math.pi * float(s))
        hp[h] = (-pow(h, -1, k)) % k if k > 1 else 0
    nus = [nu for nu in range(1, 12 * k) if psi(nu)]
    best = 0.0
    for l in ells:
        S = {}
        for nu in nus:
            mres = ((N24 + 1 - nu * nu) // 24) % k
            if mres not in S:
                S[mres] = sum(om[h] * cmath.exp(2j * math.pi * ((-mres * h + l * hp[h]) % k) / k) for h in units)
        for lam in range(12 * k):
            tot = 0j
            for nu in nus:
                mres = ((N24 + 1 - nu * nu) // 24) % k
                tot += psi(nu) * cmath.exp(2j * math.pi * (lam * nu % (12 * k)) / (12 * k)) * S[mres]
            best = max(best, abs(tot))
    return b, n, k, best, best / k, best / (k * math.sqrt(k0_part(k))), best / k**1.5


def main():
    ks = [1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 16, 17, 18, 23, 24, 25, 27, 29, 31, 32, 36, 37, 41, 48, 49, 53, 54, 61, 64, 71, 72, 79, 81, 89, 96, 97, 101, 108, 113, 121, 125, 127, 128, 131]
    tasks = []
    for b, n in ((1, 1), (3, 0), (1, 7)):
        for k in ks:
            ells = sorted({0, 1, 2, 5 % k if k else 0, (k // 2), (k - 1) % max(k, 1)})
            tasks.append((b, n, k, ells))
    with Pool(10) as pool:
        res = pool.map(job, tasks, chunksize=1)
    print("| b | n | k | k_0 | max|K| | max|K|/k | max|K|/(k sqrt(k_0)) | max|K|/k^{3/2} |")
    print("|---|---|---|---|---|---|---|---|")
    for b, n, k, best, r1, r2, r3 in res:
        print(f"| {b} | {n} | {k} | {k0_part(k)} | {best:.3f} | {r1:.3f} | {r2:.3f} | {r3:.3f} |")


if __name__ == "__main__":
    main()
