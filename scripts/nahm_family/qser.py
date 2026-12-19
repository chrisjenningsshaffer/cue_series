"""Exact q-expansions of rank-2 Nahm sums f_{A,b}(q) with rational A, b.

Series are returned as (N, coeffs) meaning sum_k coeffs[k] q^{(k + off)/N} handled by the caller;
we use a common denominator N and truncate at exponent T (in q).
"""
from fractions import Fraction as Fr
from math import lcm
import flint


def inv_poch_table(nmax, L, N):
    """1/(q;q)_n as series in t = q^{1/N}, length L, n = 0..nmax."""
    tab = [None] * (nmax + 1)
    cur = [0] * L
    cur[0] = 1
    tab[0] = cur[:]
    for n in range(1, nmax + 1):
        step = n * N
        cur = cur[:]
        for i in range(step, L):
            cur[i] += cur[i - step]
        tab[n] = cur
    return tab


def nahm(A, b, T, N=None, c=0):
    """f_{A,b,c}(q) truncated below q^T. Returns (N, emin, coeffs) where series = sum coeffs[k] q^{(emin+k)/N}.
    A: 2x2 rational, b: rational pair. Uses fmpz_poly for products."""
    A = [[Fr(x) for x in r] for r in A]
    b = [Fr(x) for x in b]
    c = Fr(c)
    if N is None:
        N = lcm(*[x.denominator for r in A for x in r], *[(x).denominator for x in b], c.denominator, 2)
    # exponent function * N
    def E(n1, n2):
        return (Fr(1, 2) * (A[0][0] * n1 * n1 + 2 * A[0][1] * n1 * n2 + A[1][1] * n2 * n2) + b[0] * n1 + b[1] * n2 + c) * N
    # minimum exponent: scan small region
    emin = min(E(n1, n2) for n1 in range(0, 40) for n2 in range(0, 40))
    assert emin.denominator == 1
    emin = int(emin)
    L = T * N - emin
    if L <= 0:
        return N, emin, []
    nmax = 0
    while True:
        # find maximal n with any exponent < T
        ok = False
        for n1 in range(nmax + 1):
            for n2 in (nmax,):
                if E(n1, n2) - emin < L or E(n2, n1) - emin < L:
                    ok = True
        if not ok and nmax > 5:
            break
        nmax += 1
    tab = inv_poch_table(nmax + 1, L, N)
    polys = [flint.fmpz_poly(t) for t in tab]
    out = flint.fmpz_poly([])
    for n1 in range(nmax + 2):
        for n2 in range(nmax + 2):
            e = E(n1, n2) - emin
            if e.denominator != 1:
                raise ValueError("non-integral exponent; increase N")
            e = int(e)
            if e >= L:
                continue
            p = (polys[n1] * polys[n2])
            # truncate
            coeffs = p.coeffs()[: L - e]
            out += flint.fmpz_poly([0] * e + coeffs)
    co = out.coeffs()[:L]
    co += [0] * (L - len(co))
    return N, emin, [int(x) for x in co]


def combo(A, terms, T, N):
    """terms: list of (coef, b, cshift). returns (N, emin, coeffs) common grid."""
    sers = [(coef, nahm(A, b, T, N, cs)) for coef, b, cs in terms]
    emin = min(s[1] for _, s in sers)
    L = T * N - emin
    out = [0] * L
    for coef, (NN, e, co) in sers:
        assert NN == N
        for i, x in enumerate(co):
            if x:
                out[e - emin + i] += coef * x
    return N, emin, out


def show(ser, k=40):
    N, emin, co = ser
    terms = []
    for i, x in enumerate(co):
        if x:
            terms.append(f"{x}q^{Fr(emin + i, N)}")
        if len(terms) >= k:
            break
    return " + ".join(terms)


def prodmake_list(a, nmax=None):
    """a[0]=1; returns {k: e_k} with sum a_n x^n = prod (1-x^k)^{e_k} up to x^nmax."""
    from fractions import Fraction as Fr
    if nmax is None:
        nmax = len(a) - 1
    assert a[0] == 1
    # log derivative: b_n with x f'/f = sum b_n x^n
    # f * L = x f'  -> L_n = n a_n - sum_{k=1}^{n-1} L_k a_{n-k}
    L = [0] * (nmax + 1)
    for n in range(1, nmax + 1):
        L[n] = n * a[n] - sum(L[k] * a[n - k] for k in range(1, n))
    # x f'/f = -sum_n (sum_{d|n} d e_d) x^n
    e = {}
    partial = [0] * (nmax + 1)
    for n in range(1, nmax + 1):
        w = -L[n] - partial[n]
        if w == 0:
            continue
        ee = Fr(w, n)
        e[n] = ee
        for m in range(2 * n, nmax + 1, n):
            partial[m] += w
    return e


def split_classes(ser):
    """split series by exponent class mod 1; returns dict frac -> (start exponent, list in integer steps)."""
    N, emin, co = ser
    out = {}
    for i, x in enumerate(co):
        if x == 0:
            continue
        e = Fr(emin + i, N)
        fr = e - (e.numerator // e.denominator)
        out.setdefault(fr, []).append((e, x))
    res = {}
    for fr, lst in out.items():
        e0 = lst[0][0]
        L = int(max(e for e, _ in lst) - e0) + 1
        arr = [0] * L
        for e, x in lst:
            arr[int(e - e0)] = x
        res[fr] = (e0, arr)
    return res
