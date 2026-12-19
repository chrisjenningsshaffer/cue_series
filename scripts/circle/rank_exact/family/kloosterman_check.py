"""Lemma 4' (Kloosterman bound, general N) -- numerical checks at N = 24, 54, 150.

K_k(lam, l) = sum_{h mod k}^* omega_{h,k} e((l h' - (nhat + 1/24) h)/k) G_{h,k}(lam),
G_{h,k}(lam) = sum_{nu mod 2Nk} psi(nu) e((h nu^2 + 2 lam nu)/(4Nk)).
Since e(-(nhat+1/24)h/k) e(h nu^2/(4Nk)) = e(-h m_nu/k), K_k = sum_h omega e(l h'/k) sum_nu psi(nu) e(lam nu/(2Nk)) e(-h m_nu/k).

Claims tested.
 (a) Structure, k = p prime, p not dividing 6N: the h-summand equals R * e((A h + B hbar)/p) with R independent of h, and
     A = -24bar * (24 n - 1 + 6 j^2 Nbar) mod p   (i.e. A = -24bar * 24 nhat), B = -24bar*(-1) - l + (lam^2 term).
     So K_p is a constant times a *classical* Kloosterman sum S(A, B; p): the Jacobi symbol of the eta multiplier cancels
     the one from the Gauss sum, exactly as for N = 6.  We find (A, B) by brute force and compare A with the prediction.
 (b) Bound: |K_k| <= 2 k0 k tau(k1) (24 nhat N, k1)^{1/2}, where k0 is the part of k supported on primes dividing 6N.
"""

from __future__ import annotations

import cmath
import math
import os
import random
import sys
from fractions import Fraction
from functools import lru_cache

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import family as fam  # noqa: E402


def dedekind(h, k):
    s = Fraction(0)
    for r in range(1, k):
        x = Fraction(h * r, k)
        if x.denominator != 1:
            s += Fraction(r, k) * (x - math.floor(x) - Fraction(1, 2))
    return s


@lru_cache(maxsize=None)
def units(k):
    out = []
    for h in range(k):
        if math.gcd(h, k) == 1:
            hp = next(x for x in range(k) if (h * x + 1) % k == 0) if k > 1 else 0
            out.append((h, hp, cmath.exp(1j * math.pi * float(dedekind(h, k)))))
    return tuple(out)


def e(x):
    return cmath.exp(2j * math.pi * x)


def summands(N, psi, nhat, k, lam, l):
    nus = [nu for nu in range(2 * N * k) if psi.get(nu % (2 * N), 0)]
    b = {}
    for nu in nus:
        r = fam.m_nu(N, nhat, nu) % k
        b[r] = b.get(r, 0) + psi[nu % (2 * N)] * e(lam * nu / (2 * N * k))
    out = []
    for h, hp, om in units(k):
        out.append((h, om * e(l * hp / k) * sum(c * e(-h * r / k) for r, c in b.items())))
    return out


def smooth_split(k, N):
    S = {p for p in range(2, 6 * N + 1) if (6 * N) % p == 0 and all(p % q for q in range(2, int(p**0.5) + 1))}
    k0 = 1
    kk = k
    for p in S:
        while kk % p == 0:
            kk //= p
            k0 *= p
    return k0, kk


def tau(n):
    return sum(1 for d in range(1, n + 1) if n % d == 0)


def structure_test(N, j, n, p, lam, l):
    psi = fam.cesana_psi(j, N)
    nhat = fam.cesana_nhat(j, N, n)
    cs = summands(N, psi, nhat, p, lam, l)
    nz = [(h, c) for h, c in cs if abs(c) > 1e-9]
    if not nz:
        return None
    h1, c1 = nz[0]
    inv = {h: pow(h, -1, p) for h, _ in cs}
    for A in range(p):
        for B in range(p):
            R = c1 / e((A * h1 + B * inv[h1]) / p)
            if all(abs(c - R * e((A * h + B * inv[h]) / p)) < 1e-8 for h, c in cs):
                pred = (-pow(24, -1, p) * (24 * n - 1 + 6 * j * j * pow(N, -1, p))) % p
                return A, B, pred, abs(R)
    return "no fit"


if __name__ == "__main__":
    random.seed(1)
    lines = ["# kloosterman_check.py output", "", "## (a) structure at primes p not dividing 6N", ""]
    lines.append("| N | j | n | p | lam | l | fitted A | predicted A | fitted B | abs(R)/sqrt(p) |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|")
    bad = 0
    for N, j, n in ((24, 1, 3), (24, 7, 10), (54, 5, 2), (54, 27, 9), (150, 11, 4)):
        for p in (7, 11, 13, 17, 19, 23):
            if (6 * N) % p == 0:
                continue
            for lam, l in ((0, 0), (3, 1), (17, 5)):
                r = structure_test(N, j, n, p, lam, l)
                if r is None:
                    continue
                if r == "no fit":
                    bad += 1
                    lines.append(f"| {N} | {j} | {n} | {p} | {lam} | {l} | NO FIT | | | |")
                    continue
                A, B, pred, R = r
                bad += A != pred
                lines.append(f"| {N} | {j} | {n} | {p} | {lam} | {l} | {A} | {pred} | {B} | {R / math.sqrt(p):.4f} |")
    lines += ["", f"structure failures: {bad}", "", "## (b) bound |K_k| <= 2 k0 k tau(k1) (24 nhat N, k1)^(1/2)", ""]
    lines.append("| N | j | n | k | k0 | max abs(K)/k | max abs(K)/bound |")
    lines.append("|---|---|---|---|---|---|---|")
    worst_ratio = 0
    worst_over_k = 0
    for N, j, n in ((24, 1, 3), (24, 7, 10), (54, 5, 2), (54, 27, 9), (150, 11, 4)):
        psi = fam.cesana_psi(j, N)
        nhat = fam.cesana_nhat(j, N, n)
        ks = (2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 16, 18, 25, 27, 35, 36, 49, 55, 64, 77, 81, 91, 100, 121)
        for k in ks:
            k0, k1 = smooth_split(k, N)
            g = math.gcd(int(24 * nhat * N), k1)
            bound = 2 * k0 * k * tau(k1) * math.sqrt(g)
            mx = 0
            samples = [(lam, l) for lam in range(0, min(2 * N * k, 12)) for l in range(min(k, 3))]
            samples += [(random.randrange(2 * N * k), random.randrange(k)) for _ in range(20)]
            for lam, l in samples:
                K = abs(sum(c for _, c in summands(N, psi, nhat, k, lam, l)))
                mx = max(mx, K)
            worst_ratio = max(worst_ratio, mx / bound)
            worst_over_k = max(worst_over_k, mx / k)
            lines.append(f"| {N} | {j} | {n} | {k} | {k0} | {mx / k:.3f} | {mx / bound:.3f} |")
        print(N, j, n, "done", flush=True)
    lines += ["", f"max abs(K)/bound = {worst_ratio:.3f};  max abs(K)/k = {worst_over_k:.3f}"]
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "kloosterman_output.md"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"structure failures: {bad}")
    print(lines[-1])
