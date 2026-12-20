"""Exact orders at the cusps of KMR theta series, and the product criterion.

Theta series.  With 4m = N0 = lam^2 K (engine.level_of), put D = Z/2m,
Q(x) = x^2/4m, and v(x) = psi(S) for x = lam*S (mod 2m), S a root.  Then
q^{b^2/K} F(q) = vartheta(tau) = sum_x v(x) theta_x(tau), theta_x = sum_{n = x (2m)} q^{n^2/4m}.
For gamma in SL2(Z), vartheta|gamma = sum_y (v rho(gamma))(y) theta_y with rho the
Weil representation of D, so its leading exponent is
    nu(gamma) = min{ y~^2/4m : (v rho(gamma))(y) != 0 },   y~ least absolute residue.
nu depends on the first column (a, c) of gamma mod N0 only through the double
coset <T> gamma <T> (T fixes v up to a scalar since supp v is one Q-class).

Valence formula on Gamma(N0) (no elliptic points):
    Z = |PSL2(Z/N0)| * (1/24 - mean nu),     mean over primitive (a, c) mod N0,
is the number of zeros of vartheta in Gamma(N0)\\H.  Z = 0 iff vartheta has no
zeros in H, which holds for every (generalized) eta quotient.  Only this necessary
direction (product => Z = 0) is proved and used; Z = 0 => product is not claimed.

Characters.  If psi is a character of the root-preserving group G, then v is a
pure tensor  v = (x)_p v_p  over the primes p | 2m, rho = (x)_p rho_p, and the
support of v rho(gamma) is the CRT product of the local supports.  For odd p,
with D_p = Z/p^f and v_p = e_beta +- e_-beta (beta a unit), the local support is
(proved in RESULTS.md, verified here by brute force):
    p^f | c          : {+-a' beta}                    (a' = a^{+-1})
    p^j || c, 0<j<f  : {x : x = +-a' beta (mod p^j)}
    p ∤ c            : all of D_p  (v_p even)   or  D_p minus {0}  (v_p odd).
The 2-part is computed by brute force from S, T words.
"""
from __future__ import annotations

import cmath
import math
from fractions import Fraction
from functools import lru_cache
from itertools import product

from engine import level_of, period_U, roots_mod


# ------------------------------------------------------------------ SL2 words
def sl2_lift(a: int, c: int, N: int):
    """An integer matrix (a, b; c, d) in SL2(Z) with first column = (a, c) mod N."""
    a %= N
    c %= N
    if c == 0:
        c = N
    # make gcd(a, c) = 1 by adjusting a by multiples of N
    while math.gcd(a, c) != 1:
        a += N
    g, x, y = _xgcd(a, c)  # a x + c y = 1
    return (a, -y, c, x)  # det = a x + c y = 1


def _xgcd(a, b):
    x0, y0, x1, y1 = 1, 0, 0, 1
    while b:
        q = a // b
        a, b = b, a - q * b
        x0, x1 = x1, x0 - q * x1
        y0, y1 = y1, y0 - q * y1
    return a, x0, y0


def sl2_word(m):
    """gamma = T^{q1} S T^{q2} S ... (+-T^k): returns list of ('T', n) / ('S',) and sign."""
    a, b, c, d = m
    word = []
    while c != 0:
        q = round(Fraction(a, c))
        # gamma = T^q * gamma',  gamma' = T^-q gamma
        a, b = a - q * c, b - q * d
        word.append(('T', q))
        # gamma' = S * gamma'',  gamma'' = S^-1 gamma' ; S^-1 = (0 1; -1 0)
        a, b, c, d = c, d, -a, -b
        word.append(('S',))
    # now c = 0: gamma = (a b; 0 d), a = d = +-1
    sign = a
    word.append(('T', b * a))
    return word, sign


# ------------------------------------------------------- local Weil rep action
def apply_word(v: list, word, Qc: int, M: int):
    """Row vector v on Z/M, Q(y) = Qc*y^2/(2M), B(y,z) = Qc*y*z/M.  Returns v*rho(word)
    (up to a scalar)."""
    tab = [cmath.exp(2j * math.pi * k / (2 * M)) for k in range(2 * M)]
    w = list(v)
    for op in word:
        if op[0] == 'T':
            n = op[1]
            w = [w[y] * tab[(n * Qc * y * y) % (2 * M)] for y in range(M)]
        else:
            nw = [0j] * M
            for y in range(M):
                wy = w[y]
                if abs(wy) > 1e-12:
                    step = (-2 * Qc * y) % (2 * M)
                    k = 0
                    for z in range(M):
                        nw[z] += wy * tab[k]
                        k += step
                        if k >= 2 * M:
                            k %= 2 * M
            nrm = max(abs(x) for x in nw) or 1.0
            w = [x / nrm for x in nw]
    return w


def local_classes_bruteforce(M: int, Np: int, Qc: int, v: list, tol=1e-7):
    """Distribution of supports of v*rho(gamma) over primitive first columns (a, c) mod Np.
    Returns dict frozenset -> Fraction weight."""
    out = {}
    total = 0
    cache = {}
    for c in range(Np):
        g = math.gcd(c, Np)
        for a in range(Np):
            if math.gcd(math.gcd(a, c), Np) != 1:
                continue
            total += 1
            key = (c, a % g)
            if key not in cache:
                m = sl2_lift(a, c, Np)
                word, sign = sl2_word(m)
                w = apply_word(v, word, Qc, M)
                cache[key] = frozenset(y for y in range(M) if abs(w[y]) > tol)
            s = cache[key]
            out[s] = out.get(s, 0) + 1
    return {s: Fraction(n, total) for s, n in out.items()}


def local_classes_odd(p: int, f: int, beta: int, odd: bool):
    """Theoretical local support distribution for odd p (see module docstring)."""
    M = p ** f
    out = {}
    # p does not divide c: probability p/(p+1)
    full = frozenset(range(M)) if not odd else frozenset(range(1, M))
    out[full] = Fraction(p, p + 1)
    for j in range(1, f + 1):
        pj = p ** j
        Pj = Fraction(p - 1, p + 1) / pj if j < f else Fraction(p, p + 1) / p ** f
        units = [r for r in range(pj) if r % p]
        # classes +-r: each pair has probability Pj * 2/phi(p^j)
        seen = set()
        reps = []
        for r in units:
            if r in seen:
                continue
            seen.update({r, (-r) % pj})
            reps.append(r)
        w = Pj / len(reps)
        for r in reps:
            s = frozenset(x for x in range(M) if (x - r) % pj == 0 or (x + r) % pj == 0)
            out[s] = out.get(s, 0) + w
    return out


# ------------------------------------------------------------ global criterion
def theta_data(K: int, b: int, psi_free: dict, H: int):
    """Global data: m, D = Z/2m, v (dict x -> value)."""
    N0 = level_of(K, H)
    lam = int(math.isqrt(N0 // K))
    m2 = N0 // 2
    RH = roots_mod(K, b, H)
    v = {}
    for S in RH:
        r = S if 2 * S <= H else H - S
        val = psi_free[r]
        # S mod H determines lam*S mod 2m (H | 2m/lam)
        x = (lam * S) % m2
        if x in v:
            assert v[x] == val
        v[x] = val
    return N0, m2, v


def factor(n):
    out = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def tensor_decompose(m2: int, v: dict):
    """If v (on Z/m2) is a pure tensor over primes, return {p: (M_p, local vector)}."""
    fac = factor(m2)
    x0 = next(iter(v))
    comps = {}
    for p, f in fac.items():
        M = p ** f
        loc = [0] * M
        for x, val in v.items():
            # x with same residue as x0 at every other prime
            if all((x - x0) % (q ** g) == 0 for q, g in fac.items() if q != p):
                loc[x % M] = val * v[x0]
        comps[p] = (M, loc)
    # verify
    for x in range(m2):
        prod_ = 1
        for p, (M, loc) in comps.items():
            prod_ *= loc[x % M]
        if prod_ * v[x0] != v.get(x, 0):
            return None
    return comps


@lru_cache(maxsize=None)
def _local_classes_cached(p, f, Np, Qc, vtuple):
    M = p ** f
    v = list(vtuple)
    if p != 2:
        # theory (v supported on +-beta)
        supp = [y for y in range(M) if v[y]]
        assert len(supp) == 2 and (supp[0] + supp[1]) % M == 0
        beta = supp[0]
        odd = v[beta] != v[(-beta) % M]
        return local_classes_odd(p, f, beta, odd)
    return local_classes_bruteforce(M, Np, Qc, v)


def mean_nu_character(K: int, b: int, psi_free: dict, H: int):
    """Exact mean of nu over cusps of Gamma(N0) for a character pattern.
    Returns (mean_nu, Z) or None if psi is not a pure tensor."""
    N0, m2, v = theta_data(K, b, psi_free, H)
    comps = tensor_decompose(m2, v)
    if comps is None:
        return None
    fac = factor(m2)
    locs = []
    for p, (M, loc) in sorted(comps.items()):
        f = fac[p]
        Np = M if p != 2 else 2 * M
        Qc = m2 // M
        cl = _local_classes_cached(p, f, Np, Qc % (2 * M), tuple(loc))
        locs.append((p, M, list(cl.items())))
    total = Fraction(0)
    # combine: iterate over tuples of local support sets
    # order primes: put restrictive (small sets) first for CRT enumeration
    for combo in product(*[c[2] for c in locs]):
        w = Fraction(1)
        sets = []
        for (p, M, _), (s, wt) in zip(locs, combo):
            w *= wt
            sets.append((M, s))
        mn = min_sq(m2, sets)
        total += w * Fraction(mn, 2 * m2)  # y~^2/(4m) with 4m = 2*m2
    order = psl2_order(N0)
    Z = order * (Fraction(1, 24) - total)
    return total, Z


def psl2_order(N):
    o = N ** 3
    for p in factor(N):
        o = o * (p * p - 1) // (p * p)
    return o // 2 if N > 2 else o


def min_sq(m2: int, sets):
    """min y~^2 over y mod m2 with y mod M_i in s_i (CRT), y~ least absolute residue."""
    # split: small sets enumerated by CRT, large sets checked
    sets = sorted(sets, key=lambda t: len(t[1]) / t[0])
    resid = [0]
    mod = 1
    checks = []
    for M, s in sets:
        if len(s) <= 4 or len(s) * mod <= 2000:
            new = []
            for r0 in resid:
                for r in s:
                    new.append(_crt(r0, mod, r, M))
            resid = new
            mod *= M
        else:
            checks.append((M, s))
    best = None
    for r0 in resid:
        # elements of the class r0 mod `mod` in increasing |y|
        r0 %= mod
        cands = []
        k = 0
        found = None
        # scan y = r0 + mod*t ordered by |y|
        lo, hi = r0, r0 - mod  # nonneg and negative representatives
        while True:
            for y in (lo, hi):
                if best is not None and y * y >= best:
                    continue
                if all((y % M) in s for M, s in checks):
                    if found is None or y * y < found:
                        found = y * y
            if found is not None or (best is not None and min(lo * lo, hi * hi) >= best):
                break
            lo += mod
            hi -= mod
            if lo > m2 and -hi > m2:
                break
        if found is not None and (best is None or found < best):
            best = found
    # least absolute residue mod m2: y and y - m2 ... restricted to |y| <= m2/2
    return best


def _crt(r1, m1, r2, m2):
    g, x, y = _xgcd(m1, m2)
    assert g == 1
    return (r1 + (r2 - r1) * x * m1) % (m1 * m2)
