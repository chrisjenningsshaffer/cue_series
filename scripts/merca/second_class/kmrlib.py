"""Shared helpers for the KMR second-class study.

A *KMR series* is  F(q) = sum_{S > 0, S^2 = b^2 (mod K)} psi(S) q^{(S^2 - b^2)/K},
where b is the least positive root of x^2 = b^2 (mod K), and psi is an even
(+-1)-valued function on the root set, periodic modulo H (H = h, the period of
the root set, or 2h).  KMR's P is our K.
"""
from __future__ import annotations

import math
from fractions import Fraction
from functools import lru_cache


@lru_cache(maxsize=None)
def root_set(K: int, b: int) -> tuple:
    t = b * b % K
    return tuple(S for S in range(K) if S * S % K == t)


@lru_cache(maxsize=None)
def root_period(K: int, b: int) -> int:
    R = set(root_set(K, b))
    for h in sorted(d for d in range(1, K + 1) if K % d == 0):
        if all(((S + h) % K) in R for S in R):
            return h
    return K


def least_root(K: int, b: int) -> int:
    for S in root_set(K, b):
        if S > 0:
            return S
    return K  # only S=0 (b = 0 mod K)


def series(K: int, b: int, psi: dict, H: int, N: int) -> list:
    """Coefficients 0..N of sum_{S>=b root} psi(S mod H) q^{(S^2-b^2)/K}."""
    R = set(root_set(K, b))
    f = [0] * (N + 1)
    S = b
    while True:
        m = (S * S - b * b)
        if m > K * N:
            break
        if S % K in R:
            f[m // K] += psi[S % H]
        S += 1
    return f


def series_fast(K, b, psi, H, N):
    """Same, iterating only over roots."""
    R = root_set(K, b)
    f = [0] * (N + 1)
    base = 0
    lim = K * N + b * b
    while True:
        done = True
        for r in R:
            S = base + r
            if S < b:
                continue
            if S * S > lim:
                continue
            done = False
            f[(S * S - b * b) // K] += psi[S % H]
        if done and base > b:
            break
        base += K
    return f


def divisor_lists(N: int) -> list:
    D = [[] for _ in range(N + 1)]
    for d in range(1, N // 2 + 1):
        for m in range(2 * d, N + 1, d):
            D[m].append(d)
    return D


def prodmake(f: list, N: int, D=None) -> list:
    """Exact exponents e_1..e_N with f = prod (1-q^n)^{e_n} (f[0] = 1)."""
    assert f[0] == 1
    if D is None:
        D = divisor_lists(N)
    nz = [(j, f[j]) for j in range(1, N + 1) if f[j]]
    L = [0] * (N + 1)
    e = [0] * (N + 1)
    for n in range(1, N + 1):
        s = n * f[n]
        for j, c in nz:
            if j >= n:
                break
            s -= c * L[n - j]
        L[n] = s
        t = -s - sum(d * e[d] for d in D[n])
        assert t % n == 0
        e[n] = t // n
    return e


def least_period(e: list, N: int, cands) -> int | None:
    for L in sorted(cands):
        if L < N and all(e[n] == e[n + L] for n in range(1, N - L + 1)):
            return L
    return None


# ---------------------------------------------------------------- theta products
def poch_E(a: int, m: int, M: int, E: list, power: int = 1):
    """add exponents of (q^a; q^m)_oo into E (period M, m | M)."""
    for r in range(M):
        if r % m == a % m:
            E[r] += power


def product_string(e: list, L: int) -> str:
    """Human-readable form of prod (1-q^n)^{e_n} with e periodic mod L."""
    parts = []
    for r in range(1, L + 1):
        if e[r]:
            parts.append(f"{r}:{e[r]}")
    return f"[mod {L}] " + " ".join(parts)
