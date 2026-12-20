"""Shared exact routines for Merca's Conjecture 6.15 (Exp. Math. 30 (2021), Sec. 6).

T_pm(q,k,S,R) = 1/(q^S,q^{R-S};q^R)_inf * sum_{n>=k} q^{n(3n -/+ 1)R/2 +/- 3nS} (1 - q^{S +/- nR}).

All series are Laurent series in q; we store them as (shift, list) meaning
sum_i list[i] q^{i - shift}.  Arithmetic is exact (python ints / flint fmpz_poly).
"""
from flint import fmpz_poly


def exps_plus(n, S, R):
    """T_+ numerator term n: +q^{A_n} - q^{B_n}."""
    A = n * (3 * n - 1) * R // 2 + 3 * n * S
    B = n * (3 * n + 1) * R // 2 + (3 * n + 1) * S
    return A, B


def exps_minus(n, S, R):
    """T_- numerator term n: +q^{C_n} - q^{D_n}."""
    C = n * (3 * n + 1) * R // 2 - 3 * n * S
    D = n * (3 * n - 1) * R // 2 - (3 * n - 1) * S
    return C, D


def numerator(k, S, R, N, which):
    """Dict exponent -> coefficient of the numerator, exponents <= N.
    which in {'+','-','sum'}."""
    t = {}
    n = k
    while True:
        lo = None
        if which in ('+', 'sum'):
            A, B = exps_plus(n, S, R)
            t[A] = t.get(A, 0) + 1
            t[B] = t.get(B, 0) - 1
            lo = A
        if which in ('-', 'sum'):
            C, D = exps_minus(n, S, R)
            t[C] = t.get(C, 0) + 1
            t[D] = t.get(D, 0) - 1
            lo = D if lo is None else min(lo, D)
        if lo > N and n > k + 2:
            break
        n += 1
    return {e: c for e, c in t.items() if e <= N and c != 0}


_inv_cache = {}


def inv_prod(S, R, N, extra=()):
    """Coefficients 0..N of 1/(q^S, q^{R-S}; q^R)_inf (times 1/prod(1-q^e) for e in extra)."""
    key = (S, R, N, tuple(extra))
    if key in _inv_cache:
        return _inv_cache[key]
    c = [0] * (N + 1)
    c[0] = 1
    parts = [m for m in range(1, N + 1) if m % R in (S % R, (R - S) % R)]
    # if S == R - S the residue appears twice: two copies of each part
    if (2 * S) % R == 0:
        parts = parts + parts
    parts += list(extra)
    for m in parts:
        for i in range(m, N + 1):
            c[i] += c[i - m]
    _inv_cache[key] = c
    return c


def series(k, S, R, N, which, sign=1):
    """Return (shift, coeffs) with coeffs[i] = coefficient of q^{i-shift} in sign*T_which,
    for exponents i-shift <= N."""
    num = numerator(k, S, R, N, which)
    shift = max(0, -min(num)) if num else 0
    M = N + shift
    d = inv_prod(S, R, M)
    p = [0] * (M + 1)
    for e, c in num.items():
        p[e + shift] += sign * c
    prod = (fmpz_poly(p) * fmpz_poly(d))
    co = [int(x) for x in prod.coeffs()[: M + 1]]
    co += [0] * (M + 1 - len(co))
    return shift, co
