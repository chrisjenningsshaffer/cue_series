"""Theorem 1 for the five functions A_{j,6} = F_{j,6}/eta, j = 1..5 (the case N = 6 that
Cesana's Theorem 1.1, arXiv:2303.14025, excludes by the hypothesis sqrt(N/6) not in Z).

F_{j,6}(tau) = sum_{n = j mod 12} sgn(n) q^{n^2/24} = Psi[psi_j] with psi_j = 1_{j mod 12} - 1_{-j mod 12}.
A_{j,6} = q^{(j^2-1)/24} (a_j(0) + sum_{n>=1} a_j(n) q^n) in Cesana's normalisation, so Theorem 1
applies with nhat = n + (j^2 - 1)/24.
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import mpmath as mp  # noqa: E402

import exact_formula as ef  # noqa: E402
from rank_data import p  # noqa: E402


def psi_j(j):
    return lambda nu: (1 if nu % 12 == j else 0) - (1 if nu % 12 == (-j) % 12 else 0)


def a_exact(j, n):
    """a_j(n): coefficient of q^{n + (j^2-1)/24} in F_{j,6}/eta."""
    s = 0
    for m in range(1, 200):
        c = psi_j(j)(m)
        if c:
            e = (m * m - j * j) // 24
            if e > n:
                break
            if (m * m - j * j) % 24 == 0:
                s += c * p(n - e)
    return s


def term(psi, N24, k):
    """k-th term of Theorem 1 for general odd 12-periodic psi with constant nu^2 mod 24 on its support."""
    use_mp = k <= ef.KMP
    tab = ef.A_table_mp(k) if use_mp else ef.A_table_fl(k)
    coeffs = []
    for nu in range(1, 6 * k):
        s = psi(nu)
        if s:
            num = N24 + 1 - nu * nu
            assert num % 24 == 0
            coeffs.append((nu, s * tab[(num // 24) % k]))
    if use_mp:
        tot = mp.mpf(0)
        for y, w in ef.gl_nodes_mp():
            phi = mp.fsum(c * mp.sin(mp.pi * y * (1 - mp.mpf(nu) / (6 * k))) for nu, c in coeffs)
            u = 1 - y * y
            B = mp.sqrt(u / N24) * mp.besseli(1, mp.pi * mp.sqrt(N24 * u) / (6 * k))
            tot += w * phi / mp.sin(mp.pi * y) * B
        return 2 * (2 * mp.pi / (k * mp.sqrt(12 * k))) * tot
    import math

    tot = 0.0
    for y, w in ef.gl_nodes_fl():
        phi = math.fsum(c * math.sin(math.pi * y * (1 - nu / (6 * k))) for nu, c in coeffs)
        u = 1 - y * y
        B = math.sqrt(u / N24) * float(mp.besseli(1, math.pi * math.sqrt(N24 * u) / (6 * k)))
        tot += w * phi / math.sin(math.pi * y) * B
    return 2 * (2 * math.pi / (k * math.sqrt(12 * k))) * tot


if __name__ == "__main__":
    print("| j | n | a_j(n) | S_10 - a | S_50 - a | S_200 - a |")
    print("|---|---|---|---|---|---|")
    for j in range(1, 6):
        for n in (1, 10, 100):
            N24 = 24 * n + j * j - 1
            exact = a_exact(j, n)
            s = mp.mpf(0)
            out = {}
            for k in range(1, 201):
                s += term(psi_j(j), N24, k)
                if k in (10, 50, 200):
                    out[k] = s - exact
            print(f"| {j} | {n} | {exact} | {mp.nstr(out[10], 3)} | {mp.nstr(out[50], 3)} | {mp.nstr(out[200], 3)} |")
