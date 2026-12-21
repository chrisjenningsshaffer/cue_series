"""Fast exact product criterion for pure-tensor sign patterns (see cusp.py).

Z(K, b, psi) = |PSL2(Z/N0)| (1/24 - mean nu) is the number of zeros of the theta
series in Gamma(N0)\\H.  F can be a (generalized eta) product only if Z = 0
(a convergent product has no zeros in H); the converse is not proved here and is not used:
every Z = 0 case found is confirmed separately to be an explicit product.

Odd primes use the proved local formula (symbolic sets); the 2-part applies the S, T
words of the local Weil representation in exact cyclotomic arithmetic
(exact2.local_classes_exact), cached.  Every step is exact.
"""
from __future__ import annotations

import math
from fractions import Fraction
from functools import lru_cache
from itertools import product

from cusp import theta_data, tensor_decompose, factor, psl2_order, _crt
from exact2 import local_classes_exact

MAX_2ADIC_F = 8


def odd_conds(p: int, f: int, odd: bool):
    M = p ** f
    out = [(Fraction(p, p + 1), ('nz', M) if odd else ('all',))]
    for j in range(1, f + 1):
        pj = p ** j
        Pj = Fraction(p - 1, p + 1) / pj if j < f else Fraction(1, (p + 1) * p ** (f - 1))
        reps = [r for r in range(1, (pj + 1) // 2) if r % p]
        w = Pj / len(reps)
        for r in reps:
            out.append((w, ('pm', pj, r)))
    return out


@lru_cache(maxsize=None)
def two_conds(f: int, Qc: int, vt: tuple):
    M = 2 ** f
    cl = local_classes_exact(M, 2 * M, Qc, list(vt))
    return [(w, ('set', M, tuple(sorted(s)))) for s, w in cl.items()]


def min_sq(m2: int, conds) -> int:
    resid = [0]
    mod = 1
    checks = []
    for c in conds:
        if c[0] == 'pm':
            _, pj, r = c
            rs = (r % pj, (-r) % pj)
            resid = [_crt(r0, mod, x, pj) for r0 in resid for x in rs]
            mod *= pj
        elif c[0] == 'set':
            _, M, s = c
            resid = [_crt(r0, mod, x, M) for r0 in resid for x in s]
            mod *= M
        elif c[0] == 'nz':
            checks.append(c[1])
    best = None
    half = m2 // 2
    for r0 in resid:
        lo, hi = r0 % mod, r0 % mod - mod
        while True:
            hit = None
            for y in (lo, hi):
                if abs(y) > half + mod:
                    continue
                if all(y % M for M in checks):
                    yy = y * y
                    if hit is None or yy < hit:
                        hit = yy
            if hit is not None:
                if best is None or hit < best:
                    best = hit
                break
            lo += mod
            hi -= mod
            if best is not None and min(lo * lo, hi * hi) >= best:
                break
            if lo > m2 and -hi > m2:
                break
    return best


def criterion(K: int, b: int, psi_free: dict, H: int):
    """Returns (mean_nu, Z) or None (not a pure tensor / 2-part too large)."""
    N0, m2, v = theta_data(K, b, psi_free, H)
    comps = tensor_decompose(m2, v)
    if comps is None:
        return None
    fac = factor(m2)
    lists = []
    for p, (M, loc) in sorted(comps.items(), key=lambda kv: -kv[0]):
        f = fac[p]
        if p == 2:
            if f > MAX_2ADIC_F:
                return None
            lists.append(two_conds(f, (m2 // M) % (2 * M), tuple(loc)))
        else:
            supp = [y for y in range(M) if loc[y]]
            beta = supp[0]
            odd = loc[beta] != loc[(-beta) % M]
            lists.append(odd_conds(p, f, odd))
    total = Fraction(0)
    for combo in product(*lists):
        w = Fraction(1)
        conds = []
        for wt, c in combo:
            w *= wt
            conds.append(c)
        total += w * Fraction(min_sq(m2, conds), 2 * m2)
    Z = psl2_order(N0) * (Fraction(1, 24) - total)
    return total, Z
