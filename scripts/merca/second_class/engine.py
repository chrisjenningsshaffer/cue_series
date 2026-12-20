"""Depth-first search over sign patterns for KMR series that are infinite products.

Setting.  K >= 2, b with gcd(b, K) = 1 (other b reduce to a smaller K, possibly
with q -> q^p), b the least positive root of x^2 = b^2 (mod K).  The roots form
the set bU, U = {u mod K : u^2 = 1}; h = period of U.  Sign patterns psi are
even, (+-1)-valued, and periodic mod H = Hmult*h (Hmult = 2 by default, which
contains the period-h patterns).  Normalisation psi(b) = +1.

    F(q) = sum_{S >= b, S in bU} psi(S) q^{(S^2-b^2)/K}.

Free signs: psi(S) for roots 0 < S <= H/2, assigned in increasing order of S.
The product exponents e_n of F = prod (1-q^n)^{e_n} are computed exactly and
incrementally (q d/dq log F, then Moebius over divisors); e_n for n below the
exponent of the next free root depends only on the signs already assigned.  A
branch is cut as soon as some |e_n| > B.  This cut is exact: a pattern is lost
only if its product has some exponent of absolute value > B.

At a leaf the computation continues; the pattern is a *hit* when e is periodic
with a period L dividing N0 (the level), verified for
n <= max(2L, A_last + L, a_1 + L) + margin.  Leaves that stay bounded up to
2*N0 + margin without a period are returned as 'unresolved'.
"""
from __future__ import annotations

import math
from functools import lru_cache

from array import array

_DIV = None  # (offsets, flat) divisor table: proper divisors of n are flat[off[n]:off[n+1]]
_DIVN = 0


def ensure_divs(N: int):
    """Flat table of proper divisors d < n of every n <= N (memory-light)."""
    global _DIV, _DIVN
    if _DIVN >= N:
        return
    cnt = array('i', [0]) * (N + 2)
    for d in range(1, N // 2 + 1):
        for m in range(2 * d, N + 1, d):
            cnt[m] += 1
    off = array('l', [0]) * (N + 2)
    for n in range(1, N + 2):
        off[n] = off[n - 1] + cnt[n - 1]
    flat = array('i', [0]) * off[N + 1]
    pos = array('l', off)
    for d in range(1, N // 2 + 1):
        for m in range(2 * d, N + 1, d):
            flat[pos[m]] = d
            pos[m] += 1
    _DIV = (off, flat)
    _DIVN = N


@lru_cache(maxsize=64)
def units_sqrt1(K: int) -> tuple:
    return tuple(u for u in range(K) if u * u % K == 1 % K and math.gcd(u, K) == 1)


@lru_cache(maxsize=64)
def period_U(K: int) -> int:
    U = set(units_sqrt1(K))
    for d in range(1, K + 1):
        if K % d == 0 and all(((u + d) % K) in U for u in U):
            return d
    return K


NMAX_CAP = 400000


def level_of(K: int, H: int) -> int:
    """N0 = lam^2 K: sum psi(S) q^{S^2/K} with psi mod H is a theta function for
    the Weil representation of Z/2m, 4m = lam^2 K, when H | lam K / 2."""
    for lam in (1, 2, 4, 8, 16):
        if (lam * lam * K) % 4 == 0 and (lam * K) % (2 * H) == 0:
            return lam * lam * K
    raise ValueError((K, H))


def coprime_classes(K: int) -> list:
    """Least positive roots b of the classes b^2 mod K with gcd(b, K) = 1."""
    U = units_sqrt1(K)
    seen = set()
    out = []
    for b in range(1, K + 1):
        if math.gcd(b, K) != 1 or b in seen:
            continue
        cls = [b * u % K for u in U]
        seen.update(cls)
        out.append(min(c if c else K for c in cls))
    return sorted(out)


def roots_mod(K: int, b: int, H: int) -> list:
    U = units_sqrt1(K)
    R = set(b * u % K for u in U)
    return [S for S in range(1, H) if S % K in R]


def ntheta(K: int) -> int:
    """Number of Jacobi theta products from the triple product: (#roots mod h)/2."""
    h = period_U(K)
    r = len(units_sqrt1(K)) * h // K
    return (r + 1) // 2


def search_class(K: int, b: int, B: int = 6, Hmult: int = 2, margin: int = 80,
                 stats: dict | None = None):
    h = period_U(K)
    H = Hmult * h
    RH = roots_mod(K, b, H)
    free = [S for S in RH if 2 * S <= H]
    assert free[0] == b, (K, b, free[:3])
    N0 = level_of(K, H)
    cands0 = sorted(d for d in range(1, N0 + 1) if N0 % d == 0)
    nmax_leaf = min(2 * N0 + margin, NMAX_CAP)
    ensure_divs(nmax_leaf + 1)
    off, flat = _DIV
    bb = b * b
    A = [(S * S - bb) // K for S in free]
    nf = len(free)
    S1 = RH[1] if len(RH) > 1 else H + b
    afirst = (S1 * S1 - bb) // K
    size = nmax_leaf + 2
    L = [0] * size
    e = [0] * size
    fco = [0] * size
    fco[0] = 1
    nz = []
    psi = {}
    hits = []
    unresolved = []
    nodes = [0]

    def comp(n):
        s = n * fco[n]
        for j, c in nz:
            if j >= n:
                break
            s -= c * L[n - j]
        L[n] = s
        t = -s
        for i in range(off[n], off[n + 1]):
            d = flat[i]
            t -= d * e[d]
        en = t // n
        e[n] = en
        return en

    def sign_of(S):
        r = S % H
        return psi[r] if 2 * r <= H else psi[H - r]

    def gen():
        k = 0
        last = free[-1]
        while True:
            for r in RH:
                S = k * H + r
                if S > last:
                    yield S
            k += 1

    def leaf():
        added = 0
        n = max(A[-1], 1)
        # period candidates must be consistent with every e_m already computed
        cands = [Lc for Lc in cands0
                 if all(e[m] == e[m - Lc] for m in range(Lc + 1, n))]
        g = gen()
        Snext = next(g)
        anext = (Snext * Snext - bb) // K
        result = None
        while n <= nmax_leaf:
            while anext <= n:
                c = sign_of(Snext)
                fco[anext] = c
                nz.append((anext, c))
                added += 1
                Snext = next(g)
                anext = (Snext * Snext - bb) // K
            en = comp(n)
            if en > B or en < -B:
                break
            en_ = en
            cands = [Lc for Lc in cands if Lc >= n or e[n - Lc] == en_]
            if cands:
                L0 = cands[0]
                if n >= max(2 * L0, A[-1] + L0, afirst + L0) + margin:
                    result = ('hit', L0)
                    break
            n += 1
        else:
            result = ('unresolved', None)
        for _ in range(added):
            a, _c = nz.pop()
            fco[a] = 0
        return result

    def record(res):
        if res is None:
            return
        pat = {r: psi[r] for r in free}
        if res[0] == 'hit':
            Lp = res[1]
            hits.append((pat, Lp, [e[i] for i in range(1, Lp + 1)]))
        else:
            unresolved.append(pat)

    def dfs(j):
        nodes[0] += 1
        S = free[j]
        for s in ((1,) if j == 0 else (1, -1)):
            psi[S] = s
            if j > 0:
                fco[A[j]] = s
                nz.append((A[j], s))
            if j + 1 < nf:
                ok = True
                for n in range(max(A[j], 1), A[j + 1]):
                    en = comp(n)
                    if en > B or en < -B:
                        ok = False
                        break
                if ok:
                    dfs(j + 1)
            else:
                record(leaf())
            if j > 0:
                fco[A[j]] = 0
                nz.pop()
        del psi[S]

    dfs(0)
    if stats is not None:
        stats['nodes'] = stats.get('nodes', 0) + nodes[0]
        stats['leaves_possible'] = stats.get('leaves_possible', 0) + 2 ** (nf - 1)
    return dict(K=K, b=b, h=h, H=H, N0=N0, nfree=nf, hits=hits, unresolved=unresolved)
