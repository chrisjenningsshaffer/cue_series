"""Write the errata to the author's own papers, for the separate document
article/errata_supplement.tex.

Run from the repository root:

    .venv/bin/python article/make_errata_section.py              # from the cache
    .venv/bin/python article/make_errata_section.py --recompute  # recompute everything

The prose is in article/errata_template.tex. Every number in it (counterexamples,
values, ranges, counts) is a placeholder <<name>>, filled here. The counterexamples
and the checks of the corrections are recomputed by this script, with cue_series,
python-flint, mpmath and sympy; nothing is copied from the reports in errata/. Where
THE_MANY_ERRORS_OF_JENNINGS_SHAFFER.md or a report states a value, the recomputed
value is compared with it, and a mismatch is printed and marked [CHECK] in the
LaTeX. The per-paper counts of findings are parsed from the summary table of
THE_MANY_ERRORS_OF_JENNINGS_SHAFFER.md.

There is one task per paper (named by its arXiv id); the tasks run as separate
processes, in parallel. Each task's result is cached in article/errata_data.json
under a key made from the source of the task (its functions in this file) and of
the library modules it uses. Display widths are measured in TeX with
make_modular_equations.measure (cache article/errata_widths.json).
"""

from __future__ import annotations

import argparse
import hashlib
import inspect
import json
import re
import subprocess
import sys
import tempfile
import time
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ARTICLE = ROOT / "article"
TEMPLATE = ARTICLE / "errata_template.tex"
OUT = ARTICLE / "sections" / "errata.tex"
CACHE = ARTICLE / "errata_data.json"
SUMMARY = ROOT / "THE_MANY_ERRORS_OF_JENNINGS_SHAFFER.md"
REPORTS = ROOT / "errata" / "reports"

VERSION = 1  # bump to invalidate the cache after changing a computation
LIBRARY = sorted(str(p.relative_to(ROOT)) for p in (ROOT / "src" / "cue_series").glob("*.py"))


# =============================================================================
# The tasks, one per paper. A task task_<id> returns a JSON-serializable dict; its
# helpers are the functions named _h<id>_*. values_<id> turns the result into the
# placeholders <<p<id>.*>> of the template (id = the arXiv id with "_" for ".").
# =============================================================================


def qs(coeffs):
    """A QSeries from a list of integer coefficients (q^0, q^1, ...), exact."""
    from cue_series import QSeries
    return QSeries(coeffs)


# >>> the papers


# --- 1306.1521: Hecke-type congruences for Andrews' spt-function modulo 16 and 32


def _h1306_1521_spt(N):
    """spt(n) for n <= N, from Andrews' generating function
    (1/(q)_oo) [sum n q^n/(1-q^n) + sum_{n>=1} (-1)^n q^{n(3n+1)/2} (1+q^n)/(1-q^n)^2]."""
    from cue_series import QSeries, qpochhammer_series
    A = [0] * (N + 1)
    for d in range(1, N + 1):
        for m in range(d, N + 1, d):
            A[m] += d
    n = 1
    while n * (3 * n + 1) // 2 <= N:
        e, s, k = n * (3 * n + 1) // 2, (-1) ** n, 0
        while e + n * k <= N:
            A[e + n * k] += s * (2 * k + 1)
            k += 1
        n += 1
    S = QSeries(A, prec=N + 1) * qpochhammer_series(1, 1, prec=N + 1).inverse()
    return [int(S[i]) for i in range(N + 1)]


def _h1306_1521_val2(x):
    x = abs(x)
    return (x & -x).bit_length() - 1 if x else None


def _h1306_1521_mul(a, b, N):
    """The product of two integer lists (q^0, q^1, ...) to q^N."""
    from flint import fmpz_poly
    c = [int(x) for x in fmpz_poly(list(a[:N + 1])).mul_low(fmpz_poly(list(b[:N + 1])), N + 1).coeffs()]
    return c + [0] * (N + 1 - len(c))


def _h1306_1521_pow(a, k, N):
    r = [1] + [0] * N
    for _ in range(k):
        r = _h1306_1521_mul(r, a, N)
    return r


def _h1306_1521_forms(N):
    """E_2, E_4, E_6 and (q;q)_oo to q^N (integer lists)."""
    from cue_series import qpochhammer_series

    def eis(k, c):
        s = [0] * (N + 1)
        for d in range(1, N + 1):
            for m in range(d, N + 1, d):
                s[m] += d ** (k - 1)
        return [1] + [c * x for x in s[1:]]
    eta = qpochhammer_series(1, 1, prec=N + 1)
    return eis(2, -24), eis(4, 240), eis(6, -504), [int(eta[i]) for i in range(N + 1)]


def _h1306_1521_partitions(N):
    from cue_series import partition_series
    p = partition_series(N + 1)
    return [int(p[i]) for i in range(N + 1)]


def _h1306_1521_hecke(ell, M, f):
    """ell G(z) eta(z) Delta(z)^s from q^0 to q^M, s = (ell^2-1)/24, for
    G(z) = sum_{n >= -s} (f(ell^2 n - s) + chi12(ell) jac(1-24n, ell) f(n)
    + ell f((n+s)/ell^2) - kappa f(n)) q^{n-1/24}, with kappa = chi12(ell)(1+ell) and
    kappa = chi12(ell) ell (1+ell); f(n) = 0 for n < 0."""
    import sympy
    _, _, _, eta = _h1306_1521_forms(M)
    s = (ell * ell - 1) // 24
    chi = {1: 1, 11: 1, 5: -1, 7: -1}[ell % 12]
    P = _h1306_1521_pow(eta, 24 * s + 1, M)   # eta(z) Delta(z)^s / q^(s + 1/24)
    out = []
    for kappa in (chi * (1 + ell), chi * ell * (1 + ell)):
        G = []
        for n in range(-s, M - s + 1):
            v = f(ell * ell * n - s) + (chi * int(sympy.jacobi_symbol((1 - 24 * n) % ell, ell)) - kappa) * f(n)
            if (n + s) % (ell * ell) == 0:
                v += ell * f((n + s) // (ell * ell))
            G.append(v)
        out.append([ell * x for x in _h1306_1521_mul(G, P, M)])
    return out


def _h1306_1521_level1(ell, M, F):
    """F (from q^0 to q^M) minus its projection on the basis E_4^{3n-1} E_6 Delta^{s-n},
    1 <= n <= s, of M_{2+12s}(SL_2(Z)), fitted on q^0, ..., q^{s-1}. Returns the
    residual and whether the coefficients b_{n,ell} are integers."""
    from fractions import Fraction as Fr
    _, E4, E6, eta = _h1306_1521_forms(M)
    s = (ell * ell - 1) // 24
    D = [0] + _h1306_1521_pow(eta, 24, M)[:M]
    R = [Fr(x) for x in F]
    integral = True
    for n in range(s, 0, -1):        # E_4^{3n-1} E_6 Delta^{s-n} starts at q^{s-n}
        B = _h1306_1521_mul(_h1306_1521_mul(_h1306_1521_pow(E4, 3 * n - 1, M), E6, M),
                            _h1306_1521_pow(D, s - n, M), M)
        b = R[s - n] / B[s - n]
        integral = integral and b.denominator == 1
        R = [r - b * x for r, x in zip(R, B)]
    return R, integral


def _h1306_1521_garvan(ell, M):
    """Theorem 2.3 of the paper for this ell, to q^M. The c_{n,ell} are found by writing
    Z_ell(z) eta(z) as a polynomial in j(z) (Atkin, Ono). Returns whether that
    succeeded with leading coefficient 1, and ell Xi_ell eta Delta^s minus the right side
    with last coefficient chi12(ell)(1+ell) (printed) and chi12(ell) ell (1+ell)."""
    import sympy
    E2, E4, E6, eta = _h1306_1521_forms(M + 30)
    s = (ell * ell - 1) // 24
    chi = {1: 1, 11: 1, 5: -1, 7: -1}[ell % 12]
    p = _h1306_1521_partitions(ell * ell * (M + 1))

    def P(m):
        return p[m] if m >= 0 else 0

    def d(m):
        return (24 * m - 1) * P(m) if m >= 0 else 0
    L = M + s                         # Laurent series from q^{-s}: index i <-> q^{i-s}
    Z = []
    for n in range(-s, M + 1):
        v = ell ** 3 * P(ell * ell * n - s) + ell * chi * int(sympy.jacobi_symbol((1 - 24 * n) % ell, ell)) * P(n)
        if (n + s) % (ell * ell) == 0:
            v += P((n + s) // (ell * ell))
        Z.append(v)
    res = _h1306_1521_mul(Z, eta, L)  # Z_ell eta
    inv = _h1306_1521_partitions(L)
    J = _h1306_1521_mul(_h1306_1521_pow(E4, 3, L), _h1306_1521_pow(inv, 24, L), L)   # q j(z)
    c = [0] * (s + 1)
    for k in range(s, -1, -1):        # c_k j^k, with j^k = q^{-k} J^k
        c[k] = res[s - k]
        Jk = _h1306_1521_pow(J, k, L)
        for t in range(L + 1):
            if t - k + s <= L:
                res[t - k + s] -= c[k] * Jk[t]
    ono_ok = all(x == 0 for x in res) and c[s] == 1
    Xi, _ = _h1306_1521_hecke(ell, M, d)
    D = [0] + _h1306_1521_pow(eta, 24, M)[:M]
    Ds = _h1306_1521_pow(D, s, M)
    E2Ds = _h1306_1521_mul(E2, Ds, M)
    rhs = [-c[0] * x for x in E2Ds]   # the n = 0 term: E_4^{-1} E_4 E_2 Delta^s
    E4E2 = _h1306_1521_mul(E4, E2, M)
    for n in range(1, s + 1):
        t = [24 * n * a + b for a, b in zip(E6[:M + 1], E4E2)]
        term = _h1306_1521_mul(_h1306_1521_mul(_h1306_1521_pow(E4, 3 * n - 1, M), t, M),
                               _h1306_1521_pow(D, s - n, M), M)
        rhs = [r - c[n] * x for r, x in zip(rhs, term)]
    diffs = [[x - r - kappa * e for x, r, e in zip(Xi, rhs, E2Ds)]
             for kappa in (chi * (1 + ell), chi * ell * (1 + ell))]
    return ono_ok, diffs


def task_1306_1521() -> dict:
    import sympy
    N = 20000
    spt = _h1306_1521_spt(N)
    assert spt[1:8] == [1, 3, 5, 10, 14, 26, 35]

    def chi12(ell):
        return {1: 1, 11: 1, 5: -1, 7: -1}[ell % 12]

    def S(m):
        return spt[m] if m >= 1 else 0

    rows = []
    for ell in map(int, sympy.primerange(5, 140)):
        s = (ell * ell - 1) // 24
        vals = []
        for n in range(1, (N + s) // (ell * ell) + 1):
            third = ell * S((n + s) // (ell * ell)) if (n + s) % (ell * ell) == 0 else 0
            v = S(ell * ell * n - s) + chi12(ell) * int(sympy.jacobi_symbol(1 - 24 * n, ell)) * S(n) + third \
                - chi12(ell) * (1 + ell) * S(n)
            vals.append(v)
        vs = [_h1306_1521_val2(v) for v in vals if v]
        rows.append({"ell": int(ell), "nmax": len(vals), "minval": min(vs) if vs else None})
    no9 = [p for p in sympy.primerange(5, 10**5) if p % 24 == 9]
    # Ono's operator: ell A_ell eta Delta^s is a level one modular form with
    # T(ell^2) - chi12(ell)(1+ell), and is not with T(ell^2) - chi12(ell) ell (1+ell)
    p = _h1306_1521_partitions(4000)

    def a(m):   # a(n) = 12 spt(n) + (24n-1) p(n)
        return 12 * S(m) + (24 * m - 1) * p[m] if m >= 0 else 0
    ono = []
    for ell in (5, 7, 11, 13):
        s = (ell * ell - 1) // 24
        good, bad = _h1306_1521_hecke(ell, s + 12, a)
        rg, ig = _h1306_1521_level1(ell, s + 12, good)
        rb, _ = _h1306_1521_level1(ell, s + 12, bad)
        ono.append({"ell": ell, "good": all(x == 0 for x in rg) and ig, "bad": any(x != 0 for x in rb)})
    # Theorem 2.3 (Garvan's formula for Xi_ell)
    garvan = []
    for ell in (5, 7, 11, 13, 17):
        ok, (dp, dc) = _h1306_1521_garvan(ell, 30)
        garvan.append({"ell": ell, "ono": ok, "printed_ok": all(x == 0 for x in dp),
                       "corrected_ok": all(x == 0 for x in dc)})
    return {"N": N, "rows": rows, "primes9": no9, "ono": ono, "garvan": garvan}


def values_1306_1521(d, V):
    def beta(ell):  # the corrected definition
        r = ell % 24
        return 3 if r in (5, 7) else 4 if r in (13, 23) else 5
    ok = all(r["minval"] is None or r["minval"] >= beta(r["ell"]) for r in d["rows"])
    five = [r for r in d["rows"] if r["ell"] % 24 == 5]
    sharp = all(r["minval"] == 3 for r in five)  # beta = 3 is the right value for 5 mod 24
    V["p1306_1521.chk"] = checked(ok and sharp and not d["primes9"], "1306.1521: Thm 1.4 with l = 5, 7 (mod 24)")
    V["p1306_1521.onochk"] = checked(all(r["good"] and r["bad"] for r in d["ono"]),
                                     "1306.1521: Ono's operator T - chi(1+l)")
    V["p1306_1521.garvanchk"] = checked(all(r["ono"] and r["corrected_ok"] and not r["printed_ok"]
                                            for r in d["garvan"]), "1306.1521: Thm 2.3 with chi l (1+l)")


# --- 1311.3680: The spt-crank for overpartitions


def _h1311_3680_eta(a, e, M):
    """(q^a; q^a)_oo^e to O(q^(M+1)), e of either sign."""
    from cue_series import qpochhammer_series
    x = qpochhammer_series(a, a, prec=M + 1)
    return x ** e if e >= 0 else x.inverse() ** (-e)


def _h1311_3680_prod(spec, M):
    """prod over (a, e) in spec of (q^a; q^a)_oo^e, times the sign/constant spec[0]."""
    c, facs = spec
    r = _h1311_3680_eta(1, 0, M) * c
    for a, e in facs:
        r = r * _h1311_3680_eta(a, e, M)
    return r


def _h1311_3680_rat(z, N):
    """Section 6: the two sides of the overpartition-pair identity at the rational z, to
    O(q^(N+1)): 4/((1+z)(1+1/z)) + sum_{n>=1} (-1,-1;q)_n q^n/(zq,q/z;q)_n and
    4 (-q;q)_oo^2/(zq,q/z;q)_oo."""
    from fractions import Fraction as Fr

    from cue_series import QSeries
    z = Fr(z)
    one = QSeries([1], prec=N + 1)

    def lin(c, e):           # 1 - c q^e
        return one - QSeries([c], e, prec=N + 1)
    lhs = one * (4 / ((1 + z) * (1 + 1 / z)))
    term = one
    for n in range(1, N + 1):
        term = term * lin(-1, n - 1) * lin(-1, n - 1) * QSeries([1], 1, prec=N + 1) \
            * (lin(z, n) * lin(1 / z, n)).inverse()
        lhs = lhs + term
    den = one
    num = one
    for n in range(1, N + 1):
        den = den * lin(z, n) * lin(1 / z, n)
        num = num * lin(-1, n) * lin(-1, n)
    return lhs, num * 4 * den.inverse()


def _h1311_3680_sptbar2(n):
    """sptbar_2(n): the number of smallest parts in the overpartitions of n whose smallest
    part is even and not overlined."""
    from cue_series import partitions
    tot = 0
    for lam in partitions(n):
        s = min(lam)
        if s % 2:
            continue
        tot += lam.count(s) * 2 ** (len(set(lam)) - 1)
    return tot


def task_1311_3680() -> dict:
    from cue_series import QSeries, qpochhammer_series
    M = 100
    N = 3 * M + 2
    # Theorem 2.11: sum M2(m,n) zeta_3^m q^n = (-q;q^2)_oo (q^2;q^2)_oo^2/(q^6;q^6)_oo,
    # since (zeta q^2, zeta^{-1} q^2; q^2)_oo = (q^6;q^6)_oo/(q^2;q^2)_oo
    F = qpochhammer_series(1, 2, c=-1, prec=N + 1) * _h1311_3680_eta(2, 2, N) * _h1311_3680_eta(6, -1, N)
    m2 = [(1, [(6, 10), (4, 1), (1, 1), (12, -4), (3, -4), (2, -3)]),       # M2_{0,3}
          (1, [(6, 4), (12, -1), (3, -1), (2, -1)]),                          # M2_{1,3}
          (-2, [(12, 2), (3, 2), (2, 1), (6, -2), (4, -1), (1, -1)])]         # M2_{2,3}
    mbar = [(1, [(3, 4), (2, 1), (1, -2), (6, -2)]),                           # Mbar_{0,3}
            (-1, [(6, 1), (3, 1), (1, -1)]),                                   # Mbar_{1,3}
            (-2, [(6, 4), (3, -2), (2, -1)])]                                  # Mbar_{2,3}
    comp = [QSeries([F[3 * n + i] for n in range(M + 1)], prec=M + 1) for i in range(3)]
    corr = [(comp[i] - _h1311_3680_prod(m2[i], M)).is_zero() for i in range(3)]
    printed = [(comp[i] - _h1311_3680_prod(mbar[i], M)).is_zero() for i in range(3)]
    # Section 6, the overpartition-pair identity, at three rational z
    from fractions import Fraction as Fr
    N6 = 30
    pair = []
    for z in ("2", "3", "-5/7"):
        lhs, rhs = _h1311_3680_rat(z, N6)
        zz = Fr(z)
        pair.append({"printed": (lhs - rhs).is_zero(),
                     "corrected": (lhs - rhs * (1 / ((1 + zz) * (1 + 1 / zz)))).is_zero()})
    return {"M": 3 * M + 2, "corr": corr, "printed": printed, "N6": N6, "pair": pair,
            "zs_tex": ["2", "3", "-\\frac57"],
            "sptbar2_8": _h1311_3680_sptbar2(8)}


def values_1311_3680(d, V):
    P = "p1311_3680."
    V[P + "N"] = str(d["M"])
    V[P + "chk"] = checked(all(d["corr"]) and not any(d["printed"]), "1311.3680: Thm 2.11 with M2_{i,3}")
    V[P + "spt8"] = str(d["sptbar2_8"])
    V[P + "spt8chk"] = checked(d["sptbar2_8"] == 15, "1311.3680: sptbar_2(8) = 15")
    V[P + "zs"] = ", ".join(d["zs_tex"])
    V[P + "N6"] = str(d["N6"])
    V[P + "pairchk"] = checked(all(r["corrected"] and not r["printed"] for r in d["pair"]),
                               "1311.3680: Section 6 overpartition-pair identity")


# --- 1402.5098: Higher order spt functions for overpartitions, ...


def _h1402_5098_moments(N):
    """The second residual crank moments M2bar_2(n), M2bar2_2(n) for n <= N. By the
    product formulas (1.3) and (1.7), (z d/dz)^2 at z = 1 gives
    Pbar(q) * 2 sum sigma(m) q^m and Pbar(q) * 2 sum sigma(m) q^(2m), with
    Pbar = (-q)_oo/(q)_oo."""
    from cue_series import QSeries, qpochhammer_series
    pbar = qpochhammer_series(1, 1, c=-1, prec=N + 1) * qpochhammer_series(1, 1, prec=N + 1).inverse()
    sig = [0] * (N + 1)
    for d in range(1, N + 1):
        for m in range(d, N + 1, d):
            sig[m] += d
    A = QSeries([2 * s for s in sig], prec=N + 1)
    B = QSeries([2 * sig[m // 2] if m % 2 == 0 else 0 for m in range(N + 1)], prec=N + 1)
    M, M2 = pbar * A, pbar * B
    return [int(M[i]) for i in range(N + 1)], [int(M2[i]) for i in range(N + 1)]


def _h1402_5098_brute(Nb):
    """The same moments from the two-variable products, expanded directly (n <= Nb)."""
    from collections import defaultdict

    def lmul(a, b):
        c = defaultdict(int)
        for (e1, z1), x in a.items():
            for (e2, z2), y in b.items():
                if e1 + e2 <= Nb:
                    c[(e1 + e2, z1 + z2)] += x * y
        return c

    def geo(e, z):  # 1/(1 - z^z q^e)
        return {(k * e, k * z): 1 for k in range(Nb // e + 1)}

    def lin(e, s=1):
        return {(0, 0): 1, (e, 0): s}

    F, G = {(0, 0): 1}, {(0, 0): 1}
    for j in range(1, Nb + 1):
        F = lmul(lmul(lmul(lmul(F, lin(j)), lin(j, -1)), geo(j, 1)), geo(j, -1))
        G = lmul(G, lin(j))
        G = lmul(G, geo(j, 0)) if j % 2 else lmul(lmul(lmul(G, lin(j, -1)), geo(j, 1)), geo(j, -1))
    return ([sum(z * z * x for (e, z), x in F.items() if e == n) for n in range(Nb + 1)],
            [sum(z * z * x for (e, z), x in G.items() if e == n) for n in range(Nb + 1)])


def _h1402_5098_over(n):
    """The overpartitions of n, as (partition, number of overlined part values) pairs
    counted: returns (pbar(n), pbar2(n)), pbar2 = those with smallest part even."""
    from cue_series import partitions
    a = b = 0
    for lam in partitions(n):
        w = 2 ** len(set(lam))
        a += w
        if lam and min(lam) % 2 == 0:
            b += w
    return a, b


def _h1402_5098_multisum(k, N, step):
    """sum_{n_k >= ... >= n_1 >= 1} q^{step(n_1+...+n_k)}/prod (1-q^{step n_i})^2
    * (-q^{step n_1 + 1};q)_oo/(q^{step n_1 + 1};q)_oo to O(q^(N+1)): the generating
    function of sptbar_k (step 1) and of sptbar2_k (step 2) in the introduction."""
    from cue_series import QSeries, qpochhammer_series
    one = QSeries([1], prec=N + 1)
    tot = QSeries([], prec=N + 1)
    for n1 in range(1, N // step + 1):
        tail = qpochhammer_series(step * n1 + 1, 1, c=-1, prec=N + 1) \
            * qpochhammer_series(step * n1 + 1, 1, prec=N + 1).inverse()
        # sum over n_k >= ... >= n_2 >= n_1 of prod_{i>=2} x_i/(1-x_i)^2, x = q^{step n}
        chains = {n1: one}
        for _ in range(k - 1):
            nxt = {}
            for last, val in chains.items():
                for m in range(last, N // step + 1):
                    x = QSeries([1], step * m, prec=N + 1)
                    nxt[m] = nxt.get(m, QSeries([], prec=N + 1)) + val * x * ((one - x) ** 2).inverse()
            chains = nxt
        inner = sum(chains.values(), QSeries([], prec=N + 1))
        x1 = QSeries([1], step * n1, prec=N + 1)
        tot = tot + x1 * ((one - x1) ** 2).inverse() * inner * tail
    return [int(tot[i]) for i in range(N + 1)]


def _h1402_5098_omega(k, f):
    """Garvan's weight omega_k for the frequencies f = (f_1, f_2, ...) of pi_1."""
    from math import comb

    def compositions(n):
        if n == 0:
            yield ()
            return
        for first in range(1, n + 1):
            for rest in compositions(n - first):
                yield (first,) + rest

    def chooses(ms, start):   # sum over start <= j_2 < j_3 < ... of prod binom(f_j + m, 2m)
        if not ms:
            return 1
        return sum(comb(f[j] + ms[0], 2 * ms[0]) * chooses(ms[1:], j + 1) for j in range(start, len(f)))
    tot = 0
    for ms in compositions(k):
        tot += comb(f[0] + ms[0] - 1, 2 * ms[0] - 1) * chooses(ms[1:], 1)
    return tot


def _h1402_5098_thm31(k, n):
    """sum of omega_k over the overpartitions of n with smallest part not overlined, as
    pairs (pi_1, pi_2): pi_2 the overlined parts (distinct, all larger than s(pi_1))."""
    from itertools import combinations

    from cue_series import partitions
    tot = 0
    for lam in partitions(n):
        vals = sorted(set(lam))
        for r in range(len(vals)):
            for over in combinations(vals[1:], r):   # values with one copy overlined
                pi1 = list(lam)
                for v in over:
                    pi1.remove(v)
                f = [pi1.count(v) for v in sorted(set(pi1))]
                tot += _h1402_5098_omega(k, f)
    return tot


def task_1402_5098() -> dict:
    N = 10000
    M, M2 = _h1402_5098_moments(N)
    bm, bm2 = _h1402_5098_brute(14)
    out = {"N": N, "brute_ok": bm == M[:15] and bm2 == M2[:15]}
    for c in (2, 3):
        out[f"bad{c}"] = [n for n in range(N + 1) if ((2 * n * n + n + 2) * M[n] + (n * n + 4 * n + c) * M2[n]) % 5]
    out["nbad2_150"] = sum(1 for n in out["bad2"] if n <= 150)
    out["bad2"] = out["bad2"][:5]
    out["pbar4"], out["pbar2_4"] = _h1402_5098_over(4)
    # sptbar2(n) (k = 1 of the multisum) against sptbar2_2(n) (k = 2)
    Ns = 12
    s1, s2 = _h1402_5098_multisum(1, Ns, 2), _h1402_5098_multisum(2, Ns, 2)
    direct = [0] + [_h1402_5098_sptbar2(n) for n in range(1, Ns + 1)]
    out["sptbar2_k1"] = s1 == direct
    out["sptbar2_k2_first"] = next(n for n in range(Ns + 1) if s2[n] != direct[n])
    # Theorem 3.1 for sptbar_k, k = 1, 2, 3, with |pi| = n
    Nt = 10
    out["thm31_N"] = Nt
    out["thm31"] = all(_h1402_5098_multisum(k, Nt, 1)[n] == _h1402_5098_thm31(k, n)
                       for k in (1, 2, 3) for n in range(1, Nt + 1))
    return out


def _h1402_5098_sptbar2(n):
    """sptbar2(n), the smallest parts in overpartitions of n with smallest part even and
    not overlined."""
    from cue_series import partitions
    tot = 0
    for lam in partitions(n):
        s = min(lam)
        if s % 2 == 0:
            tot += lam.count(s) * 2 ** (len(set(lam)) - 1)
    return tot


def values_1402_5098(d, V):
    V["p1402_5098.n"] = str(d["bad2"][0]) + chk_eq("1402.5098 first failure", d["bad2"][0], 2) \
        + chk_eq("1402.5098 failures n<=150", d["nbad2_150"], 93)
    V["p1402_5098.N"] = str(d["N"])
    V["p1402_5098.chk"] = checked(d["brute_ok"] and not d["bad3"], "1402.5098: corrected (4.3)")
    V["p1402_5098.pbar"] = checked(d["pbar4"] == 14, "1402.5098: pbar(4) = 14")
    V["p1402_5098.pbartwo"] = checked(d["pbar2_4"] == 4, "1402.5098: pbar2(4) = 4")
    V["p1402_5098.k2"] = str(d["sptbar2_k2_first"])
    V["p1402_5098.sptchk"] = checked(d["sptbar2_k1"], "1402.5098: sptbar2 = mu2_2 - eta2_2")
    V["p1402_5098.thm31N"] = str(d["thm31_N"])
    V["p1402_5098.thm31"] = checked(d["thm31"], "1402.5098: Theorem 3.1 with |pi| = n")


# --- 1404.1883: Rank and crank moments for partitions without repeated odd parts


def _h1404_1883_m2spt(N):
    """M2spt(n) for n <= N: the number of smallest parts in the partitions of n
    without repeated odd parts whose smallest part is even, from
    sum_{s even} q^s/(1-q^s)^2 * prod_{j>s even} 1/(1-q^j) * prod_{j>s odd} (1+q^j)."""
    from flint import fmpz_poly
    L = N + 1
    tail = fmpz_poly([1])            # the product over j > s, built from the top down
    tot = fmpz_poly([])
    for s in range(N - N % 2, 0, -2):
        num = fmpz_poly([1] + [0] * s + [1]) if s + 1 <= N else fmpz_poly([1])   # 1 + q^(s+1)
        tail = tail.mul_low(num, L)
        if s + 2 <= N:                # divide by 1 - q^(s+2)
            c = [int(x) for x in tail.coeffs()] + [0] * L
            c = c[:L]
            for k in range(s + 2, L):
                c[k] += c[k - s - 2]
            tail = fmpz_poly(c)
        sm = [0] * L                  # q^s/(1-q^s)^2 = sum_f f q^(s f)
        for f in range(1, N // s + 1):
            sm[s * f] = f
        tot += fmpz_poly(sm).mul_low(tail, L)
    c = [int(x) for x in tot.coeffs()] + [0] * L
    return c[:L]


def _h1404_1883_moments(N):
    """N2_2(n) and M2_2(n) for n <= N: with R2_0 = (-q;q^2)_oo/(q^2;q^2)_oo, applying
    (z d/dz)^2 at z = 1 to the Lambert series of the M2-rank and to the M2-crank product
    gives -2 R2_0 sum_{n>=1} (-1)^n q^{2n^2+n}(1+q^{2n})/(1-q^{2n})^2 and
    2 R2_0 sum_{m>=1} sigma(m) q^{2m}."""
    from cue_series import QSeries, qpochhammer_series
    R0 = qpochhammer_series(1, 2, c=-1, prec=N + 1) * qpochhammer_series(2, 2, prec=N + 1).inverse()
    one = QSeries([1], prec=N + 1)
    L = QSeries([], prec=N + 1)
    n = 1
    while 2 * n * n + n <= N:
        x = QSeries([1], 2 * n, prec=N + 1)
        L = L + QSeries([(-1) ** n], 2 * n * n + n, prec=N + 1) * (one + x) * ((one - x) ** 2).inverse()
        n += 1
    sig = [0] * (N + 1)
    for d in range(1, N // 2 + 1):
        for m in range(d, N // 2 + 1, d):
            sig[2 * m] += d
    N2 = R0 * L * (-2)
    M2 = R0 * QSeries(sig, prec=N + 1) * 2
    return [int(N2[i]) for i in range(N + 1)], [int(M2[i]) for i in range(N + 1)]


def _h1404_1883_brute_rank(N):
    """N2_2(n) for n <= N by enumerating the partitions without repeated odd parts, with
    M2-rank = ceil(largest part/2) - number of parts."""
    from cue_series import partitions
    out = []
    for n in range(N + 1):
        t = 0
        for lam in partitions(n):
            odd = [p for p in lam if p % 2]
            if len(odd) == len(set(odd)) and lam:
                t += ((max(lam) + 1) // 2 - len(lam)) ** 2
        out.append(t)
    return out


def task_1404_1883() -> dict:
    N = 3000
    v = _h1404_1883_m2spt(N)
    bad3 = [n for n in range((N - 3) // 5 + 1) if v[5 * n + 3] % 3]
    bad5 = [n for n in range((N - 3) // 5 + 1) if v[5 * n + 3] % 5]
    out = {"N": N, "nmax": (N - 3) // 5, "head": v[:12], "bad3": bad3[:5], "nbad3": len(bad3),
           "bad5": bad5, "val8": v[8]}
    # Theorem 4.2, first line: N2_2(3n+1) = M2_2(3n+1) (mod 3), not an equality
    Nm = 600
    N2, M2 = _h1404_1883_moments(Nm)
    out["mom_brute"] = N2[:21] == _h1404_1883_brute_rank(20)
    out["mom_N"] = Nm
    out["mom_cong"] = all((N2[m] - M2[m]) % 3 == 0 for m in range(1, Nm + 1, 3))
    out["mom_eq_first"] = next(m for m in range(1, Nm + 1, 3) if N2[m] != M2[m])
    out["mom_N4"], out["mom_M4"] = N2[4], M2[4]
    # the overpartitions of 4
    from cue_series import partitions
    out["pbar4"] = sum(2 ** len(set(lam)) for lam in partitions(4))
    return out


def values_1404_1883(d, V):
    n0 = d["bad3"][0]
    V["p1404_1883.n"] = str(n0)
    V["p1404_1883.arg"] = str(5 * n0 + 3)
    V["p1404_1883.val"] = str(d["head"][5 * n0 + 3]) + chk_eq("1404.1883 M2spt(8)", d["val8"], 10)
    V["p1404_1883.chk"] = checked(not d["bad5"], "1404.1883: M2spt(5n+3) = 0 mod 5")
    V["p1404_1883.pbar"] = str(d["pbar4"])
    V["p1404_1883.pbarchk"] = checked(d["pbar4"] == 14, "1404.1883: pbar(4) = 14")
    V["p1404_1883.momN"] = str(d["mom_N"])
    V["p1404_1883.momchk"] = checked(d["mom_brute"] and d["mom_cong"] and d["mom_eq_first"] == 4,
                                     "1404.1883: N2_2(3n+1) = M2_2(3n+1) mod 3, not equal") \
        + chk_eq("1404.1883 N2_2(4)", d["mom_N4"], 2) + chk_eq("1404.1883 M2_2(4)", d["mom_M4"], 8)
    V["p1404_1883.momeq"] = str(d["mom_eq_first"])


# --- 1406.5458: Another proof of two modulo 3 congruences and another SPT crank for the number of smallest parts in overpartitions with even smallest part


def _h1406_5458_coeff(N):
    """The coefficients of q^0..q^N of S(z,q) = sum_{n>=1} q^{2n} (-q^{2n+1};q)_oo
    (q^{2n+1};q)_oo / ((z q^{2n}, z^{-1} q^{2n}; q^2)_oo (q^{2n+1};q^2)_oo^2), as
    dicts {power of z: coefficient}."""
    from collections import defaultdict

    def mul(a, b):
        c = defaultdict(int)
        for (e1, m1), x in a.items():
            for (e2, m2), y in b.items():
                if e1 + e2 <= N:
                    c[(e1 + e2, m1 + m2)] += x * y
        return c

    def geo(e, m):            # 1/(1 - z^m q^e)
        return {(k * e, k * m): 1 for k in range(N // e + 1)}
    tot = defaultdict(int)
    for n in range(1, N // 2 + 1):
        t = {(2 * n, 0): 1}
        for j in range(2 * n + 1, N + 1):
            t = mul(t, {(0, 0): 1, (j, 0): 1})        # (-q^{2n+1};q)_oo
            t = mul(t, {(0, 0): 1, (j, 0): -1})       # (q^{2n+1};q)_oo
        for j in range(2 * n, N + 1, 2):
            t = mul(mul(t, geo(j, 1)), geo(j, -1))
        for j in range(2 * n + 1, N + 1, 2):
            t = mul(mul(t, geo(j, 0)), geo(j, 0))
        for k, v in t.items():
            tot[k] += v
    return [{m: v for (e, m), v in tot.items() if e == k and v} for k in range(N + 1)]


def task_1406_5458() -> dict:
    c8 = _h1406_5458_coeff(8)[8]
    res = [sum(v for m, v in c8.items() if m % 5 == r) for r in range(5)]
    return {"c8": {str(k): v for k, v in sorted(c8.items())}, "res": res}


def values_1406_5458(d, V):
    c8 = {int(k): v for k, v in d["c8"].items()}
    printed = {3: 1, 2: 1, 1: 3, 0: 5, -1: 3, -2: 1, -3: 1}    # the polynomial in the Remark
    V["p1406_5458.chk"] = checked(c8 == printed and d["res"] == [5, 3, 2, 2, 3],
                                  "1406.5458: [q^8] S(z,q) and N_S(k,5,8)")


# --- 1408.5061: Congruences for partition pairs with conditions


def _h1408_5061_sigma(a, b, c, M):
    """Sigma(a,b,c) = sum_n q^{2cn(n+1)+bn}/(1-q^{a+cn}) as a QSeries to O(q^(M+1))."""
    from cue_series import QSeries
    d = {}
    for n in range(-M - 1, M + 2):
        e0, a2 = 2 * c * n * (n + 1) + b * n, a + c * n
        if a2 > 0:
            e, step, sgn = e0, a2, 1
        else:  # 1/(1-y) = -y^{-1}/(1-y^{-1})
            e, step, sgn = e0 - a2, -a2, -1
        while e <= M:
            d[e] = d.get(e, 0) + sgn
            e += step
    return QSeries.from_dict(d, prec=M + 1)


def _h1408_5061_jac(e, b, P):
    """[q^e; q^b]_oo = (q^e, q^{b-e}; q^b)_oo for any e not divisible by b, as a Laurent
    QSeries to O(q^(P+1)), from [Q^k z; Q] = (-1)^k z^{-k} Q^{-k(k-1)/2} [z; Q]."""
    from cue_series import QSeries, qpochhammer_series
    r = e % b
    assert r
    k = (e - r) // b
    v = -r * k - b * k * (k - 1) // 2
    pr = P + 1 + max(0, -v)
    base = qpochhammer_series(r, b, prec=pr) * qpochhammer_series(b - r, b, prec=pr)
    return base * QSeries([-1 if k % 2 else 1], v)


def _h1408_5061_lsigma(a, w, c, P):
    """Sigma(q^a, q^w, q^c) = sum_n q^{2cn(n+1)+wn}/(1-q^{a+cn}) to O(q^(P+1)), with any
    integer a (not divisible by c) and w."""
    from cue_series import QSeries
    d = {}
    lo = None
    for n in range(-P - 40, P + 41):
        e0, a2 = 2 * c * n * (n + 1) + w * n, a + c * n
        if a2 > 0:
            e, step, sgn = e0, a2, 1
        else:
            e, step, sgn = e0 - a2, -a2, -1
        while e <= P:
            d[e] = d.get(e, 0) + sgn
            lo = e if lo is None else min(lo, e)
            e += step
    return QSeries.from_dict(d, prec=P + 1)


def _h1408_5061_lemma42(sixth, P):
    """Lemma 4.2 with q -> q^31, a = q^(3, 8, 13, 5, 21, 17), b = q^(2, 6, 11, 15, 9): the
    left side minus the right side, to O(q^(P+1)), with the second argument of the third
    Sigma equal to a_1...a_6 b_2^4 (sixth = 2) or a_1...a_6 b_3^4 (sixth = 3, printed)."""
    from cue_series import qpochhammer_series
    Q = 31
    A = [3, 8, 13, 5, 21, 17]
    B = [2, 6, 11, 15, 9]
    sa = sum(A)

    def J(*es):
        r = None
        for e in es:
            x = _h1408_5061_jac(e, Q, P)
            r = x if r is None else r * x
        return r
    lhs = J(*A) * qpochhammer_series(Q, Q, prec=P + 1) ** 2 * J(*[s * b for b in B for s in (1, -1)]).inverse()
    rhs = None
    for i, bi in enumerate(B):
        others = [b for j, b in enumerate(B) if j != i]
        arg1 = sa + 4 * bi if not (i == 1 and sixth == 3) else sa + 4 * B[2]
        t1 = J(*[a - bi for a in A]) * J(*([b - bi for b in others] + [-bi - b for b in others] + [-2 * bi])).inverse() \
            * _h1408_5061_lsigma(bi, arg1, Q, P)
        t2 = J(*[a + bi for a in A]) * J(*([bi + b for b in others] + [bi - b for b in others] + [2 * bi])).inverse() \
            * _h1408_5061_lsigma(bi, 4 * bi - sa - 3 * Q, Q, P)
        from cue_series import QSeries
        t2 = t2 * QSeries([1], bi, prec=P + 1)
        term = t1 - t2
        rhs = term if rhs is None else rhs + term
    return (lhs - rhs).O(P + 1)


def _h1408_5061_eq42(P, printed):
    """(4.2) of Proposition 4.3: left minus right side to O(q^(P+1)), with [q;q^15]^2
    (printed) or [q;q^5]^2 in the last denominator."""
    from cue_series import QSeries, qpochhammer_series

    def S(a, b):
        return _h1408_5061_lsigma(a, b, 15, P + 40)

    def q(e):
        return QSeries([1], e, prec=P + 41)
    lhs = S(1, -26) + q(1) * S(1, -11) + q(2) * S(4, -14) + q(6) * S(4, 1)
    j1 = _h1408_5061_jac(1, 15, P + 40) if printed else _h1408_5061_jac(1, 5, P + 40)
    rhs = -_h1408_5061_jac(2, 5, P + 40) * _h1408_5061_jac(1, 5, P + 40).inverse() \
        * (q(13) * S(10, 10) + q(23) * S(10, 25)) \
        + qpochhammer_series(3, 3, prec=P + 41) ** 3 \
        * (qpochhammer_series(5, 5, prec=P + 41) * j1 ** 2).inverse()
    return (lhs - rhs).O(P + 1)


def _h1408_5061_6psi6():
    """Bailey's 6psi6 sum ((2.1) of Slater, as quoted in the proof of Proposition 2.1) at
    q = 0.2, a = 0.3, b = 1.5, c = 2.1, d = 1.7, e = 2.6: the bilateral sum minus the
    product with and without the numerator factor (aq/ce;q)_oo."""
    import mpmath as mp
    mp.mp.dps = 40
    q, a, b, c, d, e = map(mp.mpf, ("0.2", "0.3", "1.5", "2.1", "1.7", "2.6"))

    def poch(x, n):            # (x;q)_n for any integer n
        if n >= 0:
            return mp.qp(x, q, n)
        return 1 / mp.qp(x * q ** n, q, -n)
    s = mp.nsum(lambda n: (1 - a * q ** (2 * n)) * poch(b, int(n)) * poch(c, int(n)) * poch(d, int(n))
                * poch(e, int(n)) * a ** (2 * n) * q ** n
                / ((1 - a) * poch(a * q / b, int(n)) * poch(a * q / c, int(n)) * poch(a * q / d, int(n))
                   * poch(a * q / e, int(n)) * (b * c * d * e) ** n), [-mp.inf, mp.inf])

    def P(*xs):
        r = mp.mpf(1)
        for x in xs:
            r *= mp.qp(x, q)
        return r
    den = P(q / b, q / c, q / d, q / e, a * q / b, a * q / c, a * q / d, a * q / e, a ** 2 * q / (b * c * d * e))
    full = P(q, q / a, q * a, a * q / (b * c), a * q / (b * d), a * q / (b * e), a * q / (c * d), a * q / (c * e),
             a * q / (d * e)) / den
    printed = full / mp.qp(a * q / (c * e), q)
    return float(abs(s - full)), float(abs(s - printed))


def _h1408_5061_pairs(N, printed):
    """The number of smallest parts of pi_1 in the partition pairs (pi_1, pi_2) of m <= N
    with every part of pi_2 strictly between s(pi_1) and 2 s(pi_1) (or, as printed,
    2 s(pi_2))."""
    from cue_series import partitions
    out = [0] * (N + 1)
    for m in range(1, N + 1):
        for k in range(1, m + 1):
            for p1 in partitions(k):
                s = min(p1)
                for p2 in partitions(m - k):
                    top = 2 * s if not printed else (2 * min(p2) if p2 else None)
                    if all(s < x and (top is None or x < top) for x in p2):
                        out[m] += p1.count(s)
    return out


def task_1408_5061() -> dict:
    from cue_series import CyclotomicSeries, QSeries, qpochhammer_series, zeta
    N = 1000                    # ST(zeta_5, q) to O(q^(N+1))
    M = N // 5                  # the B_j to O(q^(M+1))
    z = zeta(5)
    s = z + z ** 4
    one = QSeries([1], prec=N + 1)
    # R_n = (q^{2n})_oo / ((zeta q^n)_oo (zeta^{-1} q^n)_oo), from the top down
    R = CyclotomicSeries.from_qseries(one, 5)
    ST = CyclotomicSeries.from_qseries(QSeries([], prec=N + 1), 5)
    for n in range(N, 0, -1):
        num = (one - QSeries([1], 2 * n, prec=N + 1)) * (one - QSeries([1], 2 * n + 1, prec=N + 1))
        den = CyclotomicSeries.from_qseries(one + QSeries([1], 2 * n, prec=N + 1), 5) \
            - s * QSeries([1], n, prec=N + 1)
        R = R * num / den
        ST = ST + R * QSeries([1], n, prec=N + 1)
    inv5 = qpochhammer_series(5, 5, prec=M + 1).inverse()
    q = lambda e: QSeries([1], e, prec=M + 1)  # noqa: E731
    sg = _h1408_5061_sigma
    B1 = -inv5 * (q(13) * sg(10, 10, 15, M) + q(23) * sg(10, 25, 15, M)) \
        + qpochhammer_series(3, 3, prec=M + 1) ** 3 / (qpochhammer_series(1, 1, prec=M + 1) * qpochhammer_series(5, 5, prec=M + 1))
    B2 = (1 + s) * (inv5 * (sg(1, -20, 15, M) + q(4) * sg(4, -5, 15, M)))
    out = {"N": N}
    for e in (15, 12):
        B0 = -s * (inv5 * (q(e) * sg(7, 10, 15, M) + q(25) * sg(13, 25, 15, M)))
        rhs = B0.dilate(5) + B1.dilate(5) * QSeries([1], 1) + B2.dilate(5) * QSeries([1], 2)
        diff = (ST - rhs).O(5 * M + 1)
        out[f"first{e}"] = None if diff.is_zero() else int(diff.valuation)
    out["prec"] = 5 * M
    # Lemma 4.2 with generic exponents
    P = 300
    out["l42_P"] = P
    out["l42_corr"] = _h1408_5061_lemma42(2, P).is_zero()
    out["l42_printed"] = _h1408_5061_lemma42(3, P).is_zero()
    # (4.2)
    P2 = 400
    out["e42_P"] = P2
    out["e42_corr"] = _h1408_5061_eq42(P2, False).is_zero()
    dp = _h1408_5061_eq42(P2, True)
    out["e42_printed"] = None if dp.is_zero() else int(dp.valuation)
    # Bailey's 6psi6
    out["psi_full"], out["psi_printed"] = _h1408_5061_6psi6()
    # the partition-pair description of sT(m) in the introduction
    Np = 16
    st = qpochhammer_series(1, 1, prec=Np + 1) * 0
    for n in range(1, Np + 1):
        st = st + QSeries([1], n, prec=Np + 1) * qpochhammer_series(2 * n, 1, prec=Np + 1) \
            * (qpochhammer_series(n, 1, prec=Np + 1) ** 2).inverse()
    st = [int(st[i]) for i in range(Np + 1)]
    out["pairs_N"] = Np
    out["pairs_corr"] = _h1408_5061_pairs(Np, False) == st
    pr = _h1408_5061_pairs(Np, True)
    out["pairs_printed"] = next((m for m in range(Np + 1) if pr[m] != st[m]), None)
    return out


def values_1408_5061(d, V):
    P = "p1408_5061."
    V[P + "e"] = str(d["first15"]) + chk_eq("1408.5061 first failure", d["first15"], 50)
    V[P + "N"] = str(d["prec"])
    V[P + "chk"] = checked(d["first12"] is None, "1408.5061: Thm 1.3 with q^12")
    V[P + "l42"] = checked(d["l42_corr"] and not d["l42_printed"], "1408.5061: Lemma 4.2 with b_2^4")
    V[P + "e42"] = str(d["e42_printed"])
    V[P + "e42chk"] = checked(d["e42_corr"] and d["e42_printed"] is not None, "1408.5061: (4.2) with [q;q^5]^2") \
        + chk_eq("1408.5061 (4.2) first failure", d["e42_printed"], 4)
    V[P + "psi"] = checked(d["psi_full"] < 1e-30 and d["psi_printed"] > 1e-3, "1408.5061: Bailey's 6psi6")
    V[P + "pairs"] = str(d["pairs_printed"])
    V[P + "pairschk"] = checked(d["pairs_corr"] and d["pairs_printed"] is not None, "1408.5061: partition pairs, 2s(pi_1)")


# --- 1408.5395: Exotic Bailey-Slater SPT-Functions I: Group A


def _h1408_5395_jac(es, N, P):
    """prod_e [q^e; q^N]_oo = prod_e (q^e, q^(N-e); q^N)_oo for the exponents e in es, as a
    Laurent series to O(q^P). A factor 1 - q^x with x < 0 is -q^x (1 - q^-x)."""
    from cue_series import QSeries
    sign, shift, ms = 1, 0, []
    for e in es:
        for x in (e, N - e):
            assert x % N, "singular product"
            while x < 2 * P + 2 * N:
                if x < 0:
                    sign, shift = -sign, shift + x
                    ms.append(-x)
                else:
                    ms.append(x)
                x += N
    L = P - shift + 1
    c = [0] * (L + 1)
    c[0] = 1
    for m in ms:
        for i in range(L, m - 1, -1):
            c[i] -= c[i - m]
    return QSeries([sign * x for x in c], shift, prec=shift + L + 1)


def _h1408_5395_geo(E, d, P, c=1):
    """q^E / (1 - c q^d) to O(q^P) (d != 0), with c rational."""
    from fractions import Fraction

    from cue_series import QSeries
    c = Fraction(c)
    if d < 0:  # 1/(1 - c q^d) = -c^-1 q^-d / (1 - c^-1 q^-d)
        return -1 / c * _h1408_5395_geo(E - d, -d, P, 1 / c)
    if E >= P:
        return QSeries([], 0, prec=P)
    co = {}
    k = 0
    while E + d * k < P:
        co[E + d * k] = c ** k
        k += 1
    return QSeries([co.get(i, 0) for i in range(E, P)], E, prec=P)


def _h1408_5395_S(a, b, c, P):
    """S(a,b,c) = sum_n q^(2c n(n+1) + b n) / (1 - q^(a + c n)) to O(q^P)."""
    from cue_series import QSeries
    tot = QSeries([], 0, prec=P)
    n = 0
    while True:
        Es = []
        for m in (n, -n - 1):
            E = 2 * c * m * (m + 1) + b * m
            Es.append(E)
            if E < P:
                tot = tot + _h1408_5395_geo(E, a + c * m, P)
        if min(Es) >= P and 4 * c * n > abs(b) + 4 * c:
            return tot
        n += 1


def _h1408_5395_mono(e, P):
    """q^e to O(q^P)."""
    from cue_series import QSeries
    return QSeries([1], e, prec=P)


def _h1408_5395_rootsum(m, P, terms):
    """sum_{n in Z} sign q^A(n) / ((1 - zeta_m q^e(n)) (1 - zeta_m^-1 q^e(n))) over the terms
    (sign, A, e), as a CyclotomicSeries in Q(zeta_m) to O(q^P). For e < 0 the summand is
    q^(A - 2e) / ((1 - zeta q^-e)(1 - zeta^-1 q^-e)); for e = 0 it is q^A/((1 - zeta)(1 - zeta^-1))."""
    from cue_series import CyclotomicSeries, QSeries, zeta
    z = zeta(m)
    cnt = []          # 1/((1 - z x)(1 - x/z)) = sum_k x^k sum_{i=0}^k z^(k-2i)
    for k in range(P + 1):
        row = list(cnt[k - 2]) if k >= 2 else [0] * m
        row[k % m] += 1
        if k:
            row[(-k) % m] += 1
        cnt.append(row)
    parts = [[0] * P for _ in range(m)]
    out = 0
    for sign, A, e in terms:
        for n in range(-P, P + 1):
            a, x = A(n), e(n)
            if x < 0:
                a, x = a - 2 * x, -x
            if a >= P:
                continue
            if x == 0:
                out = out + sign / ((1 - z) * (1 - z ** (m - 1))) * QSeries([1], a, prec=P)
                continue
            k = 0
            while a + x * k < P:
                for j in range(m):
                    parts[j][a + x * k] += sign * cnt[k][j]
                k += 1
    return CyclotomicSeries([QSeries(p, prec=P) for p in parts], m) + out


def _h1408_5395_thm17(P, wrong):
    """LHS - RHS of Theorem 1.7 to O(q^P), with A_376(q^6) (wrong) or A_376(q^7)."""
    from cue_series import zeta
    z = zeta(7)
    s1, s2 = z + z ** 6, z ** 2 + z ** 5
    lhs = _h1408_5395_rootsum(7, P, [(1, lambda n: 3 * n * n + 2 * n, lambda n: 3 * n),
                                     (-1, lambda n: 3 * n * n + 4 * n + 1, lambda n: 3 * n + 1)])
    from cue_series import qpochhammer_series
    lhs = lhs * qpochhammer_series(1, 1, prec=P).inverse()
    p = P // 6 + 2
    J = _h1408_5395_jac

    A = [None] * 7
    A[0] = (6 + 3 * s1 + s2) / 7 * J([3], 7, p) * J([1, 2], 7, p).inverse() \
        - (1 + s1) * _h1408_5395_mono(2, p) * J([6, 7, 8], 21, p).inverse()
    A[1] = (-1 + 3 * s1 + s2) / 7 * J([1], 7, p).inverse()
    A[2] = (5 - s1 + 2 * s2) / 7 * J([2], 7, p) * J([1, 3], 7, p).inverse() \
        - (1 + s2) * _h1408_5395_mono(1, p) * J([3, 7, 10], 21, p).inverse()
    A[3] = (-3 + 2 * s1 - 4 * s2) / 7 * J([2], 7, p).inverse()
    A[4] = (2 + s1 + 5 * s2) / 7 * J([3], 7, p).inverse()
    A[5] = s1 * J([5], 21, p) * J([3, 4, 7, 7], 21, p).inverse() \
        + s1 * _h1408_5395_mono(2, p) * J([2], 21, p) * J([3, 7, 7, 10], 21, p).inverse()
    A[6] = (-4 - 2 * s1 - 3 * s2) / 7 * J([1], 7, p) * J([2, 3], 7, p).inverse() \
        + (1 + (1 + s2)) * J([2, 7, 9], 21, p).inverse()
    rhs = 0
    for i in range(7):
        rhs = rhs + _h1408_5395_mono(i, P) * A[i].dilate(6 if (wrong and i == 6) else 7)
    rhs = rhs * qpochhammer_series(49, 49, prec=P)
    return (lhs - rhs).O(P)


def _h1408_5395_thm14(P):
    """LHS - RHS of Theorem 1.4 to O(q^P), with the stray z deleted from the LHS."""
    from cue_series import qpochhammer_series, zeta
    z = zeta(5)
    s = z + z ** 4
    lhs = _h1408_5395_rootsum(5, P, [(1, lambda n: 6 * n * n + n, lambda n: 3 * n),
                                     (-1, lambda n: 6 * n * n + 5 * n + 1, lambda n: 3 * n + 1)])
    lhs = lhs * qpochhammer_series(1, 1, prec=P).inverse()
    p = P // 5 + 2
    pp = p + 40          # the S terms carry negative powers of q
    J, S, M = _h1408_5395_jac, _h1408_5395_S, _h1408_5395_mono
    e5, e15 = qpochhammer_series(5, 5, prec=pp), qpochhammer_series(15, 15, prec=pp)
    i15 = e15.inverse()
    A = [None] * 5
    A[0] = (-1 * M(-3, pp) * i15 * J([1], 15, pp).inverse() * (S(-3, -28, 15, pp) - M(28, pp) * S(11, 28, 15, pp))
            + s * M(2, pp) * i15 * J([7], 15, pp).inverse() * (S(3, -14, 15, pp) - M(14, pp) * S(10, 14, 15, pp))
            + (3 + s) / 5 * e5 * J([2], 5, pp) * J([1, 1], 5, pp).inverse()
            - e15 * J([2], 5, pp) * (J([2, 3], 15, pp) * J([1], 5, pp)).inverse()
            - s * M(2, pp) * e15 * J([1], 15, pp) * J([3, 4, 5], 15, pp).inverse())
    A[1] = (-2 + s) / 5 * e5 * J([1], 5, pp).inverse()
    A[2] = (1 - 3 * s) / 5 * e5 * J([2], 5, pp).inverse()
    A[3] = (s * M(-2, pp) * i15 * J([2], 15, pp).inverse() * (S(-3, -34, 15, pp) - M(34, pp) * S(14, 34, 15, pp))
            + (-1 + 3 * s) / 5 * e5 * J([1], 5, pp) * J([2, 2], 5, pp).inverse()
            - s * M(-1, pp) * e15 * J([4, 6], 15, pp) * J([1, 3, 3, 7], 15, pp).inverse())
    A[4] = (M(2, pp) * i15 * J([4], 15, pp).inverse() * (S(3, -8, 15, pp) - M(8, pp) * S(7, 8, 15, pp))
            + e15 * J([3, 4], 15, pp).inverse())
    rhs = 0
    for i in range(5):
        assert A[i].prec >= p
        rhs = rhs + M(i, P) * A[i].O(p).dilate(5)
    return (lhs - rhs).O(P)


def _h1408_5395_lemma25(l, b, P, printed):
    """LHS - RHS of Lemma 2.5 to O(q^P); the first term on the right is g(q^m, q^(3l^2)) with
    m = 3l^2 - 3bl - 2l (corrected) or g(m, q^(3l^2)) (printed). g is the Lambert form of
    Lemma 2.6, g(z,Q) = 1 - sum_{n>=0} z^2 Q^n/(1 - z^2 Q^n) + sum_{n>=1} z^-2 Q^n/(1 - z^-2 Q^n)."""
    from fractions import Fraction

    from cue_series import QSeries, qpochhammer_series
    G, J, S, M = _h1408_5395_geo, _h1408_5395_jac, _h1408_5395_S, _h1408_5395_mono
    N = 3 * l * l
    pp = P + 8 * N
    lhs = QSeries([], 0, prec=pp)
    for n in range(-P, P + 1):
        if n and 6 * n * n + (6 * b + 4) * n - 3 * abs(n) * l < pp:
            lhs = lhs + G(6 * n * n + (6 * b + 4) * n, 3 * n * l, pp)
        E = 2 * b + 2 + 6 * n * n + (6 * b + 8) * n
        if E - abs(l * (3 * n + 1)) < pp:
            lhs = lhs - G(E, l * (3 * n + 1), pp)
    m = N - 3 * b * l - 2 * l
    g = QSeries([1], 0, prec=pp)
    if printed:
        c = Fraction(m * m)
        g = g - c / (1 - c)
        for n in range(1, pp // N + 2):
            g = g - c * G(N * n, N * n, pp, c) + G(N * n, N * n, pp, 1 / c) / c
    else:
        for n in range(0, pp // N + 2 + 2 * abs(m) // N):
            g = g - G(2 * m + N * n, 2 * m + N * n, pp) + G(N * (n + 1) - 2 * m, N * (n + 1) - 2 * m, pp)
    e2 = qpochhammer_series(N, N, prec=pp) ** 2
    rhs = g
    for k in range(2, l):
        rhs = rhs + M(6 * k * k + 4 * k + 6 * b * k, pp) * e2 \
            * J([-3 * k * l + 3 * l, N - 3 * b * l - 3 * k * l - 5 * l, N - 3 * b * l - 6 * k * l - 2 * l], N, pp) \
            * J([3 * l, N - 3 * b * l - 5 * l, 3 * k * l, N - 3 * k * l - 3 * b * l - 2 * l], N, pp).inverse()
    rhs = rhs - e2 * J([N - 3 * b * l + l, 2 * N - 6 * b * l - 7 * l], N, pp) \
        * J([3 * l, N - 3 * b * l - 5 * l, 2 * N - 6 * b * l - 4 * l], N, pp).inverse()
    ex = 4 * l + (3 * b * l - 3 * b * b) // 2 - 2 * b - (3 * l * l + 5) // 8
    assert (3 * b * l - 3 * b * b) % 2 == 0 and (3 * l * l + 5) % 8 == 0
    rhs = rhs + (1 - 2 * (((l - 1) // 2 + b) % 2)) * M(ex, pp) * qpochhammer_series(1, 1, prec=pp) \
        * (qpochhammer_series(N, N, prec=pp) * J([3 * b * l + 8 * l], N, pp)).inverse() \
        * (S(3 * l, 6 * b * l + 16 * l - 6 * l * l, N, pp)
           - M(6 * l * l - 6 * b * l - 16 * l, pp) * S(N - 3 * b * l - 5 * l, 6 * l * l - 6 * b * l - 16 * l, N, pp))
    return (lhs - rhs).O(P)


def _h1408_5395_h(c, a, P):
    """h(z,q) = T*(z^-1,q) - z T(z,z,q) at z = c q^a (c rational), to O(q^P), where
    T(z,w,q) = sum_n q^(n(n+1)) w^n/(1 - z q^n) and T*(w,q) = sum_{n != 0} q^(n(n+1)) w^n/(1 - q^n)."""
    from fractions import Fraction

    from cue_series import QSeries
    G = _h1408_5395_geo
    c = Fraction(c)
    tot = QSeries([], 0, prec=P)
    for n in range(-P - abs(a) - 2, P + abs(a) + 3):
        E = n * (n + 1)
        if n and E - a * n - abs(n) < P:                    # T*(z^-1): w^n = c^-n q^(-a n)
            tot = tot + c ** -n * G(E - a * n, n, P)
        F = E + a * n + a                                  # z T(z,z): z^(n+1) / (1 - c q^(a+n))
        if F - abs(a + n) < P:
            t = c ** (n + 1) * (G(F, a + n, P, c) if a + n else QSeries([1], F, prec=P) / (1 - c))
            tot = tot - t
    return tot


def task_1408_5395() -> dict:
    from fractions import Fraction as Fr
    out = {}
    # Theorem 1.4 with the stray z deleted from the left-hand side
    P14 = 300
    out["t14_N"] = P14
    d14 = _h1408_5395_thm14(P14)
    out["t14_ok"] = d14.is_zero() and d14.prec >= P14
    # Theorem 1.7 with A_376(q^6) (printed) and A_376(q^7)
    P17 = 400
    d6 = _h1408_5395_thm17(P17, True)
    out["t17_N"] = P17
    out["t17_printed_first"] = None if d6.is_zero() else int(d6.valuation)
    d7 = _h1408_5395_thm17(P17, False)
    out["t17_ok"] = d7.is_zero() and d7.prec >= P17
    # Lemma 2.5 for l = 3, 5, 7 and -2 <= b <= 3 (non-singular cases), with g(q^m, .) and g(m, .)
    rows = []
    for l in (3, 5, 7):
        N = 3 * l * l
        for b in range(-2, 4):
            m = N - 3 * b * l - 2 * l
            dens = [2 * m, 3 * b * l + 8 * l, N - 3 * b * l - 5 * l, 2 * N - 6 * b * l - 4 * l] \
                + [x for k in range(2, l) for x in (3 * k * l, N - 3 * k * l - 3 * b * l - 2 * l)]
            if any(x % N == 0 for x in dens):
                continue
            dc = _h1408_5395_lemma25(l, b, 200, False)
            dp = _h1408_5395_lemma25(l, b, 200, True)
            rows.append({"l": l, "b": b, "prec": int(dc.prec), "ok": dc.is_zero(), "printed_fails": not dp.is_zero()})
    out["l25"] = rows
    # Lemma 2.7, the last identity, at z = c q^a
    P = 60
    l27 = []
    for c, a in ((2, 0), (3, 1), (Fr(-1, 3), 0), (Fr(5, 2), -1)):
        hz = _h1408_5395_h(c, a, P)
        l27.append({"z": [str(c), a],
                    "printed_fails": not (hz + _h1408_5395_h(c, a - 1, P)).is_zero(),
                    "corrected_ok": (hz + _h1408_5395_h(1 / Fr(c), 1 - a, P)).is_zero(),
                    "third_ok": (hz - _h1408_5395_h(c, a + 1, P) - 1).is_zero()})
    out["l27"] = l27
    return out


def values_1408_5395(d, V):
    P = "p1408_5395."
    V[P + "chk1"] = checked(d["t14_ok"], "1408.5395: Theorem 1.4 without z")
    V[P + "first17"] = str(d["t17_printed_first"]) + checked(d["t17_printed_first"] is not None,
                                                            "1408.5395: Theorem 1.7 as printed fails")
    V[P + "chk2"] = checked(d["t17_ok"], "1408.5395: Theorem 1.7 with A_376(q^7)")
    V[P + "chk3"] = checked(len(d["l25"]) == 18 and all(r["ok"] and r["printed_fails"] and r["prec"] >= 200
                                                        for r in d["l25"]), "1408.5395: Lemma 2.5 with q^")
    V[P + "chk4"] = checked(all(r["printed_fails"] and r["corrected_ok"] and r["third_ok"] for r in d["l27"]),
                            "1408.5395: Lemma 2.7, h(z) + h(q/z) = 0")


# --- 1501.06843: Exotic Bailey-Slater SPT-functions II


def _h1501_06843_q(e, prec):
    from cue_series import QSeries
    return QSeries([1], e, prec=prec)


def _h1501_06843_eta(a, p, prec):
    """(q^a;q^a)_oo^p."""
    from cue_series import qpochhammer_series
    return qpochhammer_series(a, a, prec=prec) ** p


def _h1501_06843_sum(N, step, a, m=1, sign=False):
    """sum_{n>=1} (-1)^n q^{a(n)} U_n (without (-1)^n if not sign) to O(q^(N+1)),
    with U_n built from the top down by
    U_n = U_{n+1} * step(n) (U_n -> 1 as n -> oo); over Q(zeta_m) if m > 1."""
    from cue_series import CyclotomicSeries, QSeries
    one = QSeries([1], prec=N + 1)
    U = CyclotomicSeries.from_qseries(one, m) if m > 1 else one
    S = U * 0
    for n in range(N, 0, -1):
        U = step(n, U)
        if a(n) <= N:
            S = S + U * ((-1) ** n if sign else 1) * _h1501_06843_q(a(n), N + 1)
    return S


def _h1501_06843_jac(es, N, P):
    """prod_e [q^e; q^N]_oo = prod_e (q^e, q^(N-e); q^N)_oo, 0 < e < N, to O(q^P)."""
    from cue_series import QSeries, qpochhammer_series
    out = QSeries([1], prec=P)
    for e in es:
        out = out * qpochhammer_series(e, N, prec=P) * qpochhammer_series(N - e, N, prec=P)
    return out


def _h1501_06843_C5(P):
    """(1 - zeta_5)(1 - zeta_5^-1) S_C5(zeta_5, q) from the definition, and the right-hand side of
    its dissection in Theorem 2.8 with the sign of the term 2(zeta_5 + zeta_5^-1) q^2 [...] as printed
    (-1) and corrected (+1); returns (lhs - printed, lhs - corrected)."""
    from cue_series import CyclotomicSeries, zeta
    q, J, E = _h1501_06843_q, _h1501_06843_jac, _h1501_06843_eta
    one = q(0, P + 1)
    z = zeta(5)
    s = z + z ** 4

    def step(n, U):  # U_n = (q^{2n+1};q^2)_oo (q^{n+1})_oo / (z q^n, z^-1 q^n)_oo
        den = CyclotomicSeries.from_qseries(one + q(2 * n, P + 1), 5) - s * q(n, P + 1)
        return U * ((one - q(2 * n + 1, P + 1)) * (one - q(n + 1, P + 1))) / den
    lhs = (1 - z) * (1 - z ** 4) * _h1501_06843_sum(P, step, lambda n: n * (n + 1) // 2, 5)
    p = P + 1
    e50 = E(50, 1, p)
    t = (e50 * J([20], 50, p) * J([10, 10], 50, p).inverse()
         - e50 * J([25], 50, p) * J([5], 25, p).inverse()
         - 2 * s * q(5, p) * e50 * J([5], 50, p) * J([10], 25, p).inverse()
         - s * q(6, p) * e50 * J([10], 50, p) * J([20, 20], 50, p).inverse()
         + 2 * q(1, p) * e50 * J([15], 50, p) * J([5], 25, p).inverse()
         - s * q(1, p) * e50 * J([25], 50, p) * J([10], 25, p).inverse()
         + (s - 1) * q(2, p) * e50 * J([10], 50, p).inverse()
         - (s + 1) * q(4, p) * e50 * J([20], 50, p).inverse()
         - 2 * q(4, p) * e50 * J([5], 50, p) * J([5], 25, p).inverse())
    u = 2 * s * q(2, p) * e50 * J([15], 50, p) * J([10], 25, p).inverse()
    return (lhs - (t - u)).O(p), (lhs - (t + u)).O(p)


def _h1501_06843_geo(E, d, P, c):
    """q^E / (1 - c q^d) to O(q^P), d > 0, c rational."""
    from cue_series import QSeries
    co = [0] * max(P - E, 0)
    k = 0
    while E + d * k < P:
        co[d * k] = c ** k
        k += 1
    return QSeries(co, E, prec=P)


def _h1501_06843_orank(N, z):
    """The overpartition Dyson rank generating function at the rational z to O(q^(N+1)): by
    enumeration (an overpartition of lambda for each choice of overlined distinct parts, all
    with rank largest part - number of parts), and Lovejoy's formula with the denominator
    (1 - z q^n)^2 (printed) and (1 - z q^n)(1 - z^-1 q^n) (corrected)."""
    from fractions import Fraction

    from cue_series import QSeries, partitions, qpochhammer_series
    z = Fraction(z)
    brute = [sum(2 ** len(set(lam)) * z ** (max(lam) - len(lam)) for lam in partitions(n)) if n else 1
             for n in range(N + 1)]
    P = N + 1
    pre = qpochhammer_series(1, 1, c=-1, prec=P) * qpochhammer_series(1, 1, prec=P).inverse()
    out = []
    for c2 in (z, 1 / z):
        S = QSeries([1], prec=P)
        n = 1
        while n * n + n <= N:
            S = S + 2 * (1 - z) * (1 - 1 / z) * (-1) ** n * _h1501_06843_geo(n * n + n, n, P, z) \
                * _h1501_06843_geo(0, n, P, c2)
            n += 1
        f = pre * S
        out.append([f[i] for i in range(P)])
    return brute, out[0], out[1]


def _h1501_06843_a57(N, z):
    """S_A5 and S_A7 at the rational z from the definitions and from Corollary 2.7; returns the
    two differences to O(q^(N+1))."""
    from fractions import Fraction

    from cue_series import qpochhammer_series as qp
    z = Fraction(z)
    q = _h1501_06843_q
    one = q(0, N + 1)
    P = N + 1

    def step(n, U):  # U_n = (q^{2n+1})_oo / (z q^n, z^-1 q^n)_oo
        return U * (one - q(2 * n + 1, P)) * (one - q(2 * n + 2, P)) \
            / (one - (z + 1 / z) * q(n, P) + q(2 * n, P))
    A5 = _h1501_06843_sum(N, step, lambda n: n * n + n)
    A7 = _h1501_06843_sum(N, step, lambda n: n * n)
    den = (1 + z) * qp(0, 1, c=z, prec=P) * qp(0, 1, c=1 / z, prec=P)
    a = qp(2, 3, c=z, prec=P) * qp(1, 3, c=1 / z, prec=P) * qp(3, 3, prec=P) / den
    b = qp(1, 3, c=z, prec=P) * qp(2, 3, c=1 / z, prec=P) * qp(3, 3, prec=P) / den
    c = qp(1, 1, prec=P) * (1 + z) / den
    return (A5 - (z * a + b - c)).O(P), (A7 - (z * b + a - c)).O(P)


def task_1501_06843() -> dict:
    from fractions import Fraction

    from cue_series import CyclotomicSeries, zeta
    q = _h1501_06843_q
    out = {}
    # spt_A3(n): S_A3(1,q) = sum q^{2n} (q^{2n+1})_oo/(q^n)_oo^2,
    # U_n = U_{n+1} (1-q^{2n+1})(1-q^{2n+2})/(1-q^n)^2
    N = 3000
    one = q(0, N + 1)
    A3 = _h1501_06843_sum(
        N, lambda n, U: U * (one - q(2 * n + 1, N + 1)) * (one - q(2 * n + 2, N + 1)) / (one - q(n, N + 1)) ** 2,
        lambda n: 2 * n)
    A3 = [int(A3[i]) for i in range(N + 1)]
    out["A3_N"] = N
    out["A3_3"] = A3[3]
    out["A3_8"] = A3[8]
    out["A3_bad3"] = [i for i in range(3, N + 1, 5) if A3[i] % 5][:5]
    out["A3_bad1"] = [i for i in range(1, N + 1, 5) if A3[i] % 5]
    # S_C1(zeta_5,q) = sum q^n (q^{2n+1};q^2)_oo (q^{n+1})_oo / (z q^n, z^{-1} q^n)_oo
    N5 = 1000
    one = q(0, N5 + 1)
    s = zeta(5) + zeta(5) ** 4

    def stepC1(n, U):
        den = CyclotomicSeries.from_qseries(one + q(2 * n, N5 + 1), 5) - s * q(n, N5 + 1)
        return U * ((one - q(2 * n + 1, N5 + 1)) * (one - q(n + 1, N5 + 1))) / den
    C1 = _h1501_06843_sum(N5, stepC1, lambda n: n, 5)
    out["C1_N"] = N5
    out["C1_4"] = str(C1[4])
    out["C1_4_cx"] = str(complex(C1[4]))
    out["C1_bad4"] = [i for i in range(4, N5 + 1, 5) if C1[i] != 0][:3]
    out["C1_bad3"] = [i for i in range(3, N5 + 1, 5) if C1[i] != 0]
    # zeta = zeta_3: (1 - zeta x)(1 - zeta^{-1} x) = 1 + x + x^2, so the series are rational
    N3 = 3000
    one = q(0, N3 + 1)
    # S_E2(zeta_3,q) = sum (-1)^n q^n (q^{2n+2};q^2)_oo / (z q^n, z^{-1} q^n)_oo
    E2 = _h1501_06843_sum(
        N3, lambda n, U: U * (one - q(2 * n + 2, N3 + 1)) / (one + q(n, N3 + 1) + q(2 * n, N3 + 1)),
        lambda n: n, sign=True)
    # R_1(zeta_3,q) = (-q)_oo/(q)_oo (1 + 2 sum 3 (-1)^n q^n/(1+q^n+q^{2n}))
    lam = one
    for n in range(1, N3 + 1):
        lam = lam + 6 * (-1) ** n * q(n, N3 + 1) / (one + q(n, N3 + 1) + q(2 * n, N3 + 1))
    from cue_series import qpochhammer_series
    R1 = qpochhammer_series(1, 1, c=-1, prec=N3 + 1) / qpochhammer_series(1, 1, prec=N3 + 1) * lam
    e = _h1501_06843_eta
    T0 = e(9, 4, N3 + 1) * e(6, 1, N3 + 1) / (e(3, 2, N3 + 1) * e(18, 2, N3 + 1))
    T1 = e(18, 1, N3 + 1) * e(9, 1, N3 + 1) / e(3, 1, N3 + 1)
    T2 = e(18, 4, N3 + 1) / (e(9, 2, N3 + 1) * e(6, 1, N3 + 1))

    def first(d):
        d = d.O(N3 + 1)
        return None if d.is_zero() else int(d.valuation)
    out["E2_N"] = N3
    out["E2_q2"] = int(E2[2])
    out["R1_q2"] = int(R1[2])
    for c in (1, 4):
        out[f"R1_first{c}"] = first(R1 - (T0 - 4 * q(1, N3 + 1) * T1 + c * q(2, N3 + 1) * T2))
    for c in (1, 2):
        out[f"E2_first{c}"] = first(E2 - (-q(1, N3 + 1) * T1 + c * q(2, N3 + 1) * T2))
    # Proposition 5.1 for z = zeta_3: 3 S_E2 = R_1 - (-q)_oo C(zeta_3,q), C(zeta_3,q) = (q)_oo^2/(q^3;q^3)_oo
    C = e(1, 2, N3 + 1) / e(3, 1, N3 + 1)
    out["E2_prop51"] = first(3 * E2 - (R1 - qpochhammer_series(1, 1, c=-1, prec=N3 + 1) * C))
    # Theorem 2.8, S_C5(zeta_5, q): the sign of the q^2 term 2(zeta_5 + zeta_5^-1) q^2 [...]
    NC5 = 400
    dp, dc = _h1501_06843_C5(NC5)
    out["C5_N"] = NC5
    out["C5_printed_first"] = None if dp.is_zero() else int(dp.valuation)
    out["C5_corrected_zero"] = dc.is_zero()
    # Lovejoy's overpartition rank generating function, at z = 2 and z = -1/3
    out["orank"] = []
    for zz in (2, Fraction(-1, 3)):
        brute, printed, corrected = _h1501_06843_orank(14, zz)
        out["orank"].append({"N": 14, "printed_first": next((i for i in range(15) if printed[i] != brute[i]), None),
                             "corrected_ok": corrected == brute})
    # Corollary 2.7: the product formulas for S_A5 and S_A7 (the functions meant before it)
    out["a57_ok"] = all(x.is_zero() for zz in (2, Fraction(-3, 5)) for x in _h1501_06843_a57(40, zz))
    # M2spt(6): smallest parts of the partitions of 6 without repeated odd parts, smallest part even
    from cue_series import partitions
    out["m2spt6"] = sum(lam.count(min(lam)) for lam in partitions(6)
                        if min(lam) % 2 == 0 and all(lam.count(x) == 1 for x in lam if x % 2))
    return out


def values_1501_06843(d, V):
    import re
    P = "p1501_06843."
    V[P + "a3"] = str(d["A3_3"]) + chk_eq("1501.06843 spt_A3(3)", d["A3_3"], 2) \
        + checked(d["A3_bad3"] and d["A3_bad3"][0] == 3, "1501.06843: spt_A3(5n+3) first failure")
    if d["A3_8"] != 53:  # the report gives spt_A3(8) = 53
        FLAGS.append(f"1501.06843 report: spt_A3(8) stated 53, computed {d['A3_8']}")
    V[P + "a3arg"] = str(d["A3_bad3"][0])
    V[P + "a3n"] = str((d["A3_bad3"][0] - 3) // 5)
    V[P + "a3N"] = str(d["A3_N"])
    V[P + "a3chk"] = checked(not d["A3_bad1"], "1501.06843: spt_A3(5n+1) = 0 mod 5")
    # the q^4 coefficient of S_C1(zeta_5,q), e.g. 'zeta5^2 + ...' -> LaTeX
    c4 = re.sub(r"zeta5\^(\d+)", r"\\zeta_5^{\1}", d["C1_4"]).replace("zeta5", "\\zeta_5").replace("*", "")
    V[P + "c1e"] = str(d["C1_bad4"][0])
    V[P + "c1v"] = c4 + checked(complex(d["C1_4_cx"]) != 0, "1501.06843: [q^4] S_C1(zeta_5,q) nonzero")
    if abs(complex(d["C1_4_cx"]) - (-1.382)) > 1e-3:  # the report gives -1.382... as evidence
        NOTES.append(f"1501.06843 report: [q^4] S_C1(zeta_5,q) stated -1.382..., computed {d['C1_4']}")
    V[P + "c1N"] = str(d["C1_N"])
    V[P + "c1chk"] = checked(not d["C1_bad3"], "1501.06843: no q^{5n+3} in S_C1(zeta_5,q)")
    V[P + "e2"] = str(d["E2_q2"]) + chk_eq("1501.06843 [q^2] S_E2", d["E2_q2"], 2) \
        + checked(d["E2_first1"] == 2, "1501.06843: printed S_E2 fails at q^2")
    V[P + "r1"] = str(d["R1_q2"]) + chk_eq("1501.06843 [q^2] R_1", d["R1_q2"], 4) \
        + checked(d["R1_first1"] == 2, "1501.06843: printed R_1 fails at q^2")
    V[P + "N3"] = str(d["E2_N"])
    V[P + "e2chk"] = checked(d["E2_first2"] is None and d["E2_prop51"] is None, "1501.06843: corrected S_E2")
    V[P + "r1chk"] = checked(d["R1_first4"] is None, "1501.06843: corrected R_1")
    V[P + "c5first"] = str(d["C5_printed_first"]) + checked(d["C5_printed_first"] == 2,
                                                         "1501.06843: printed S_C5 fails at q^2")
    V[P + "c5chk"] = checked(d["C5_corrected_zero"], "1501.06843: corrected S_C5 dissection")
    V[P + "a57chk"] = checked(d["a57_ok"], "1501.06843: Corollary 2.7 for S_A5, S_A7")
    V[P + "orchk"] = checked(all(r["printed_first"] is not None and r["corrected_ok"] for r in d["orank"]),
                             "1501.06843: Lovejoy's overpartition rank generating function")
    V[P + "m2spt6"] = str(d["m2spt6"]) + checked(d["m2spt6"] == 5, "1501.06843: M2spt(6) = 5 as printed")


# --- 1504.05120: Exotic Bailey-Slater SPT-Functions III: Bailey Pairs from Groups B, F, G, and J


def _h1504_05120_poch(fs, N, P):
    """prod over (c, e) in fs of (c q^e; q^N)_oo to O(q^P), c rational, e any integer; a factor
    1 - c q^x with x < 0 is -c q^x (1 - c^-1 q^-x)."""
    from fractions import Fraction

    from cue_series import QSeries
    const, shift, facs = Fraction(1), 0, []
    for c, e in fs:
        c, x = Fraction(c), e
        while x < 2 * P + 2 * N:
            if x < 0:
                const, shift = -const * c, shift + x
                facs.append((1 / c, -x))
            elif x == 0:
                const *= 1 - c
            else:
                facs.append((c, x))
            x += N
    L = P - shift + 1
    co = [Fraction(0)] * (L + 1)
    co[0] = const
    for c, m in facs:
        for i in range(L, m - 1, -1):
            co[i] -= c * co[i - m]
    return QSeries(co, shift, prec=shift + L + 1)


def _h1504_05120_jac(es, N, P, c=1):
    """prod_e [c q^e; q^N]_oo = prod_e (c q^e, q^(N-e)/c; q^N)_oo to O(q^P)."""
    from fractions import Fraction
    c = Fraction(c)
    return _h1504_05120_poch([f for e in es for f in ((c, e), (1 / c, N - e))], N, P)


def _h1504_05120_rank(m, P, printed):
    """(q;q^2)_oo/(q^2;q^2)_oo (1 + sum_{n>=1} (1-z)(1-z^-1) q^n (1+q^{2n}) / D_n) at z = zeta_m
    to O(q^P), with D_n = (1 - z q^{2n})(1 - z^-1 q^{2n}), or (1 - z q^{2n})^2 if printed."""
    from cue_series import CyclotomicSeries, QSeries, qpochhammer_series, zeta
    z = zeta(m)
    if printed:
        cnt = [[(k + 1) if j == k % m else 0 for j in range(m)] for k in range(P + 1)]
    else:
        cnt = []
        for k in range(P + 1):
            row = list(cnt[k - 2]) if k >= 2 else [0] * m
            row[k % m] += 1
            if k:
                row[(-k) % m] += 1
            cnt.append(row)
    parts = [[0] * P for _ in range(m)]
    for n in range(1, P):
        for a in (n, 3 * n):
            k = 0
            while a + 2 * n * k < P:
                for j in range(m):
                    parts[j][a + 2 * n * k] += cnt[k][j]
                k += 1
    S = (1 - z) * (1 - z ** (m - 1)) * CyclotomicSeries([QSeries(p, prec=P) for p in parts], m) + 1
    return S * qpochhammer_series(1, 2, prec=P) * qpochhammer_series(2, 2, prec=P).inverse()


def _h1504_05120_prop52(P, printed):
    """LHS - RHS of (5.7) and of (5.8) to O(q^P)."""
    from cue_series import QSeries, qpochhammer_series, zeta
    J = _h1504_05120_jac

    def E(a, b=None):  # (q^a; q^b)_oo
        return qpochhammer_series(a, b or a, prec=P)

    def M(e):
        return QSeries([1], e, prec=P)
    z = zeta(5)
    s = z + z ** 4
    r57 = (E(25) * J([15], 50, P) / J([5], 25, P) + (1 - s) * M(1) * E(25) / J([10], 50, P)
           + M(2) * E(50) * J([15], 50, P) / (E(25, 50) * J([10], 50, P))
           - s * M(7) * E(50) * J([5], 50, P) / (E(25, 50) * J([20], 50, P))
           + (1 + s) * M(3) * E(25) / J([20], 50, P)
           - s * M(4) * E(25) * J([5], 50, P) / J([10], 25, P))
    w = zeta(7)
    s1, s2 = w + w ** 6, w ** 2 + w ** 5
    r58 = (E(49) / J([14], 98, P) + M(1) * E(98) * J([35], 98, P) / (E(49, 98) * J([14], 98, P))
           - s1 * M(1) * E(14) / E(7, 14)
           - s2 * M(8) * E(98) * J([21], 98, P) / (E(49, 98) * J([28], 98, P))
           + M(2) * E(49) * J([14], 49, P) / (J([7], 49, P) * J([28], 98, P))
           - s2 * M(3) * E(49) * J([7], 49, P) / (J([21], 49, P) * J([14], 98, P))
           + (1 + s2) * M(4) * E(49) / J([28], 98, P)
           + (1 + s2) * M(5) * E(49) * J([21], 49, P) / (J([14], 49, P) * J([42], 98, P))
           - s2 * M(6) * E(49) / J([42], 98, P))
    return ((_h1504_05120_rank(5, P, printed) - r57).O(P), (_h1504_05120_rank(7, P, printed) - r58).O(P))


def _h1504_05120_gf(kind, P):
    """S_F3(q), S_G4(q), S_AG4(q) of Section 2 (the first form of each) to O(q^P)."""
    from cue_series import QSeries
    from cue_series import qpochhammer_series as qp
    one = QSeries([1], prec=P)
    S = QSeries([], prec=P)
    for n in range(1, P):
        if kind == "F3":
            t = QSeries([1], n, prec=P) * qp(2 * n + 1, 2, prec=P) \
                * ((one - QSeries([1], 2 * n, prec=P)) ** 2 * qp(2 * n + 2, 2, prec=P)).inverse()
        else:
            e = n * n + 2 * n if kind == "G4" else n * n
            if e >= P:
                break
            t = (-1) ** n * QSeries([1], e, prec=P) * qp(2 * n + 1, 2, c=-1, prec=P) \
                * ((one - QSeries([1], 2 * n, prec=P)) ** 2 * qp(2 * n + 2, 2, n + 1, prec=P)
                   * qp(2 * n + 2, 2, prec=P) * qp(4 * n + 6, 4, prec=P)).inverse()
        S = S + t
    return [int(S[i]) for i in range(P)]


def _h1504_05120_count(kind, n):
    """The weighted count of the pairs (pi_1, pi_2) of n in F3, G4 or AG4 as described in Section 2,
    with s(pi_1) for s(pi). pi_2 is an overpartition: distinct overlined parts D and parts R."""
    from cue_series import partitions

    def distinct(m, mx):
        if m == 0:
            return [()]
        return [(p,) + r for p in range(min(m, mx), 0, -1) for r in distinct(m - p, p - 1)]
    tot = 0
    for a in range(1, n + 1):
        for p1 in partitions(a):
            p1 = tuple(p1)
            s = min(p1)
            spt = p1.count(s)
            if kind == "F3":
                if spt % 2 == 0 or any(x >= 2 * s and x % 2 for x in p1):
                    continue
                w = (spt + 1) // 2
            else:
                if spt < (s + 2 if kind == "G4" else s) or (spt + s) % 2:
                    continue
                if any(x > 2 * s and x % 2 for x in p1) or any(x > 4 * s and x % 4 != 2 for x in p1):
                    continue
                w = (spt - s) // 2 if kind == "G4" else (spt - s + 2) // 2
            for b in range(n - a + 1):
                for D in distinct(b, b):
                    if (D and min(D) < s + 1) or (kind != "F3" and any(x >= 2 * s + 1 and x % 2 == 0 for x in D)):
                        continue
                    for R in (partitions(n - a - b) if n - a - b else [()]):
                        if any(x % 2 for x in R) or (R and min(R) < 2 * s + 2):
                            continue
                        if kind == "F3":
                            tot += (-1) ** len(D) * w
                        else:
                            tot += (-1) ** (s + sum(1 for x in D if x < 2 * s + 1)) * w
    return tot


def _h1504_05120_lemma53(M, A, c, P):
    """LHS - RHS of Lemma 5.3 at z = c (rational) with the residue set A, to O(q^P)."""
    from fractions import Fraction

    from cue_series import qpochhammer_series
    J = _h1504_05120_jac
    c = Fraction(c)
    N = 2 * M * M
    pp = P + 4 * N
    lhs = qpochhammer_series(2 * M, 2 * M, prec=pp) ** 2 * J([M], 2 * M, pp, c) \
        / (qpochhammer_series(M, 2 * M, prec=pp) ** 2 * J([0], 2 * M, pp, c))
    rhs = 0
    for k in A:
        rhs = rhs + c ** k * J([M * (2 * k + 1)], N, pp, c ** M) / J([M * (2 * k + 1)], N, pp)
    rhs = rhs * qpochhammer_series(N, N, prec=pp) ** 2 / J([0], N, pp, c ** M)
    return (lhs - rhs).O(P)


def _h1504_05120_h(T):
    """h(-t, t^4) = T*(-t^-1, t^4) - t T(t^2, -t, t^4) to O(t^T), with T, T* and h of Section 6."""
    from cue_series import QSeries
    co = [0] * T
    for n in range(-T, T + 1):
        if n:  # T*(w,Q) = sum_{n != 0} (-1)^n Q^{n(n+1)/2} w^n / (1 - Q^n), w = -1/t, Q = t^4
            a, d, sg = 2 * n * (n + 1) - n, 4 * n, 1
            if d < 0:
                a, d, sg = a - d, -d, -1
            k = 0
            while a + d * k < T:
                if a + d * k >= 0:
                    co[a + d * k] += sg
                k += 1
        # z T(z^2, z, Q) with z = -t: -t sum (-1)^n Q^{n(n+1)/2} (-t)^n / (1 - t^2 Q^n)
        a, d, sg = 1 + 2 * n * (n + 1) + n, 4 * n + 2, -1
        if d < 0:
            a, d, sg = a - d, -d, 1
        k = 0
        while a + d * k < T:
            if a + d * k >= 0:
                co[a + d * k] += sg
            k += 1
    return QSeries(co, prec=T)


def task_1504_05120() -> dict:
    from fractions import Fraction

    from cue_series import QSeries, qpochhammer_series
    out = {}
    # Proposition 5.2, (5.7) and (5.8)
    P = 300
    out["p52_N"] = P
    out["p52_printed_fail"] = [not d.is_zero() for d in _h1504_05120_prop52(P, True)]
    out["p52_ok"] = [d.is_zero() and d.prec >= P for d in _h1504_05120_prop52(P, False)]
    # Section 2: S_AG4(q) is not sum spt_G4(n) q^n, and the descriptions of F3, G4, AG4 with s(pi_1)
    Nc = 13
    gf = {k: _h1504_05120_gf(k, Nc + 1) for k in ("F3", "G4", "AG4")}
    out["sg4"], out["sag4"] = gf["G4"][:6], gf["AG4"][:6]
    out["comb_N"] = Nc
    out["comb_ok"] = all([_h1504_05120_count(k, n) for n in range(1, Nc + 1)] == gf[k][1:] for k in gf)
    # Section 8: S_{G**}(z,-q) = S_G4(z,q) with q^{2n} beta^{G**}_n, not with q^{2n} beta^{G*}_n
    z, Pz = Fraction(2), 40
    one = QSeries([1], prec=Pz)
    zz = _h1504_05120_poch([(z, 0), (1 / z, 0)], 2, Pz)
    pre = qpochhammer_series(4, 4, prec=Pz) * qpochhammer_series(1, 2, c=-1, prec=Pz) / zz
    g4, gss, gs = 0 * one, 0 * one, 0 * one
    n = 1
    while n * n < Pz:
        num = qpochhammer_series(0, 2, n, c=z, prec=Pz) * qpochhammer_series(0, 2, n, c=1 / z, prec=Pz)
        den = qpochhammer_series(4, 4, n, prec=Pz) * qpochhammer_series(1, 2, n, c=-1, prec=Pz)
        sg = (-1) ** n
        g4 = g4 + num * sg * QSeries([1], n * n + 2 * n, prec=Pz) / den       # S_G4(z,q)
        gss = gss + num * sg * QSeries([1], n * n + 2 * n, prec=Pz) / den     # right side at -q
        gs = gs + num * sg * QSeries([1], n * n, prec=Pz) / den               # q^{2n} beta^{G*}_n at -q
        n += 1
    out["gss_ok"] = (pre * (gss - g4)).O(Pz).is_zero() and not (pre * (gs - g4)).O(Pz).is_zero()
    # Lemma 5.3 for M = 3, 5 with A = {0, ..., M-1} and A = {1, ..., M}
    out["l53_ok"] = all(_h1504_05120_lemma53(M, A, c, 60).is_zero()
                        for M in (3, 5) for A in (range(M), range(1, M + 1))
                        for c in (Fraction(2), Fraction(-1, 3)))
    # Section 6: h(-q^25, q^100), in t = q^25
    T = 60
    h = _h1504_05120_h(T)
    t1 = qpochhammer_series(1, 1, prec=T)
    printed = t1 ** 4 * qpochhammer_series(4, 4, prec=T) ** -2
    printed2 = qpochhammer_series(4, 4, prec=T) ** 2 * _h1504_05120_jac([2], 4, T) ** 4 \
        / _h1504_05120_jac([1], 4, T, -1) ** 4
    corrected = (t1 ** 4 * qpochhammer_series(2, 2, prec=T) ** -2 - 1) / 4
    out["h_T"] = T
    out["h_first"] = [int(h[i]) for i in range(4)]
    out["h_printed_fail"] = not (h - printed).is_zero() and (printed - printed2).is_zero()
    out["h_ok"] = (h - corrected).is_zero()
    return out


def values_1504_05120(d, V):
    P = "p1504_05120."
    V[P + "chk1"] = checked(all(d["p52_printed_fail"]) and all(d["p52_ok"]), "1504.05120: (5.7), (5.8) with zeta^-1")
    V[P + "chk2"] = checked(d["sg4"] != d["sag4"], "1504.05120: S_AG4 differs from S_G4")
    V[P + "Nc"] = str(d["comb_N"])
    V[P + "chk3"] = checked(d["comb_ok"], "1504.05120: F3, G4, AG4 descriptions with s(pi_1)")
    V[P + "chk4"] = checked(d["l53_ok"], "1504.05120: Lemma 5.3 with residues mod M")
    V[P + "hN"] = str(25 * (d["h_T"] - 1))
    V[P + "chk5"] = checked(d["h_printed_fail"] and d["h_ok"], "1504.05120: h(-q^25, q^100)")
    V[P + "chk6"] = checked(d["gss_ok"], "1504.05120: S_{G**} with beta^{G**}")
    if d["sag4"][1:6] != [-1, 0, -2, 0, -5] or d["sg4"][1:6] != [0, 0, -1, 0, -2]:
        NOTES.append(f"1504.05120 report: spt_G4, spt_AG4 computed {d['sg4']}, {d['sag4']}")


# --- 1505.06467: Two partition functions with congruences modulo 3, 5, 7, and 13


def _h1505_06467_P(a, l, N, p=None):
    """P(a) = [q^{l a}; q^{l^2}]_oo to O(q^N), as an nmod_poly mod p (or a QSeries if p is None),
    for l a not divisible by l^2; a Laurent series (QSeries) if l a < 0 or l a > l^2."""
    from cue_series import QSeries
    M = l * l
    sign, shift, ms = 1, 0, []
    for x in (l * a, M - l * a):
        assert x % M
        while x < N + 2 * M:
            if x < 0:
                sign, shift = -sign, shift + x
                ms.append(-x)
            else:
                ms.append(x)
            x += M
    L = N - shift
    c = [0] * L
    c[0] = 1
    for m in ms:
        for i in range(L - 1, m - 1, -1):
            c[i] -= c[i - m]
    if p is None:
        return QSeries([sign * x for x in c], shift, prec=N)
    from flint import nmod_poly
    assert shift == 0
    return nmod_poly(c, p)


def _h1505_06467_E(a, N, p):
    """E(a) = (q^a; q^a)_oo mod p to O(q^N)."""
    from flint import nmod_poly
    c = [0] * N
    k = 0
    while True:  # Euler's pentagonal number theorem
        done = True
        for e in (a * k * (3 * k - 1) // 2, a * k * (3 * k + 1) // 2):
            if e < N:
                c[e] = (-1) ** k
                done = False
        if done:
            return nmod_poly(c, p)
        k += 1


def _h1505_06467_U(N, p):
    """(q;q)_oo^3 U(q) mod p to O(q^N): sum_{n>=1} t_n with t_1 = q/((1-q)(1-q^2)) and
    t_{n+1} = t_n q (1-q^n)^4 / ((1-q^{2n+1})(1-q^{2n+2})), where t_n = q^n (q)_{n-1}^3/(q^n;q)_{n+1}."""
    from flint import nmod_poly

    def geo(m):  # 1/(1 - q^m)
        return nmod_poly([1 if i % m == 0 else 0 for i in range(N)], p)

    one_minus = {}

    def om(m):  # 1 - q^m
        if m not in one_minus:
            one_minus[m] = nmod_poly([1] + [0] * (m - 1) + [p - 1], p) if m < N else nmod_poly([1], p)
        return one_minus[m]
    t = nmod_poly([0, 1], p).mul_low(geo(1), N).mul_low(geo(2), N)
    S = nmod_poly([], p)
    n = 1
    while t != 0:
        S = S + t
        t = (t * nmod_poly([0, 1], p)).mul_low(om(n) ** 4, N).mul_low(geo(2 * n + 1), N).mul_low(geo(2 * n + 2), N)
        n += 1
    return S


def _h1505_06467_A139(N, p, printed):
    """q^9 E(169)^4/E(13) A_{13,9}(q^13) mod p to O(q^N), as printed (the factor (6) read as 6)
    or with the factor dropped (printed == "drop"), or with P(6) (corrected). A term is (coefficient, power of q, {a: exponent of P(a)})."""
    from flint import nmod_poly
    T = [(10, 0, {4: 2, 3: 8, 1: -2, 6: -1, 2: -2, 5: -2}), (10, 13, {4: 2, 3: 6, 1: -1, 6: -1, 2: -1, 5: -2}),
         (3, 13, {3: 10, 1: -2, 6: -1, 4: -1, 2: -1, 5: -2}), (10, 26, {4: 2, 3: 4, 6: -1, 5: -2}),
         (3, 26, {3: 8, 1: -1, 6: -1, 4: -1, 5: -2}),
         (11, 39, {2: 4, 3: 3, 1: -1, 6: -1, 5: -2}), (11, 39, {2: 1, 3: 6, 6: -1, 4: -1, 5: -2}),
         (11, 52, {2: 5, 3: 1, 6: -1, 5: -2}), (9, 52, {1: 1, 2: 2, 3: 4, 6: -1, 4: -1, 5: -2}),
         (7, 52, {2: 8, 3: 2, 1: -2, 6: -1, 4: -2, 5: -2}), (6, 65, {1: 1, 2: 6, 6: -1, 5: -2, 3: -1}),
         (10, 65, {1: 2, 2: 3, 3: 2, 6: -1, 4: -1, 5: -2}), (10, 65, {1: 3, 3: 5, 6: -1, 4: -2, 5: -2}),
         (6, 65, {2: 9, 1: -1, 6: -1, 4: -2, 5: -2}), (5, 78, {1: 3, 2: 4, 6: -1, 4: -1, 5: -2}),
         (3, 78, {1: 4, 2: 1, 3: 3, 6: -1, 4: -2, 5: -2}), (2, 91, {1: 5, 2: 2, 3: 1, 6: -1, 4: -2, 5: -2})]
    P = {a: _h1505_06467_P(a, 13, N, p) for a in range(1, 7)}
    Pinv = {a: P[a].inverse_series_trunc(N) for a in P}
    tot = nmod_poly([], p)
    for i, (c, e, ex) in enumerate(T):
        if e >= N:
            continue
        f = nmod_poly([0] * e + [c], p)
        for a, k in ex.items():
            if printed and i == 4 and a == 6:   # the denominator "P(1) (6) P(4) P(5)^2"
                if printed != "drop":
                    f = f * nmod_poly([pow(6, p - 2, p)], p)
                continue
            f = f.mul_low((P[a] if k > 0 else Pinv[a]) ** abs(k), N)
        tot = tot + f
    pre = (_h1505_06467_E(169, N, p) ** 4).mul_low(_h1505_06467_E(13, N, p).inverse_series_trunc(N), N)
    return (tot.mul_low(pre, N) * nmod_poly([0] * 9 + [1], p)).truncate(N)


def _h1505_06467_mu(tau):
    """The left side of the mu example in Section 1, q^2/(E(9)P(1)) sum (-1)^n q^{(9n^2+15n)/2}/(1 - q^{9n+3}),
    with P(1) = [q^3; q^9], and q^{1/8} mu(3 tau, 3 tau; 9 tau) with Zwegers' mu and theta."""
    import mpmath as mp
    mp.mp.dps = 40
    tau = mp.mpc(*tau)

    def e(x):
        return mp.exp(2j * mp.pi * x)
    q = e(tau)

    def poch(a, b):  # (a; b)_oo
        return mp.qp(a, b)
    lhs = q ** 2 / (poch(q ** 9, q ** 9) * poch(q ** 3, q ** 9) * poch(q ** 6, q ** 9)) \
        * mp.nsum(lambda n: (-1) ** n * q ** ((9 * n * n + 15 * n) / 2) / (1 - q ** (9 * n + 3)), [-mp.inf, mp.inf])

    def theta(z, t):  # sum over nu in 1/2 + Z of e^{pi i nu^2 t + 2 pi i nu (z + 1/2)}
        return mp.nsum(lambda k: mp.exp(mp.pi * 1j * (k + 0.5) ** 2 * t + 2j * mp.pi * (k + 0.5) * (z + 0.5)),
                       [-mp.inf, mp.inf])

    def mu(u, v, t):
        return mp.exp(mp.pi * 1j * u) / theta(v, t) * mp.nsum(
            lambda n: (-1) ** n * mp.exp(mp.pi * 1j * (n * n + n) * t + 2j * mp.pi * n * v)
            / (1 - mp.exp(2j * mp.pi * n * t + 2j * mp.pi * u)), [-mp.inf, mp.inf])
    m = e(tau / 8) * mu(3 * tau, 3 * tau, 9 * tau)
    return lhs, m


def task_1505_06467() -> dict:
    from cue_series import QSeries, qpochhammer_series
    out = {}
    # Lemma 4 of Atkin and Swinnerton-Dyer as quoted in the proof of (1.5), P(a) = [q^{7a}; q^49]
    Np = 300

    def P(a):
        return _h1505_06467_P(a, 7, Np)
    rows = []
    for b, c, dd in ((3, 2, 1), (5, 3, 1), (4, 2, 1), (6, 3, 2), (9, 3, 1)):
        common = P(b) ** 2 * P(c + dd) * P(c - dd) - P(c) ** 2 * P(b + dd) * P(b - dd)
        qq = QSeries([1], 7 * (c - dd), prec=Np)
        rows.append({"bcd": [b, c, dd],
                     "printed": (common + qq * P(dd) ** 2 * P(b + c) * P(b - dd)).O(Np).is_zero(),
                     "corrected": (common + qq * P(dd) ** 2 * P(b + c) * P(b - c)).O(Np).is_zero()})
    out["as_N"] = Np
    out["as"] = rows
    # (1.7): the q^{13n+9} part of U(q) mod 13 against q^9 E(169)^4/E(13) A_{13,9}(q^13)
    N, p = 1300, 13
    U = _h1505_06467_U(N, p).mul_low(_h1505_06467_E(1, N, p).inverse_series_trunc(N) ** 3, N)
    Ux = QSeries([int(c) for c in U.coeffs()], prec=N)
    ex = QSeries([], prec=40)   # U(q) from its definition, exactly, to O(q^40)
    for n in range(1, 40):
        ex = ex + QSeries([1], n, prec=40) * (qpochhammer_series(n, 1, prec=40) ** 3
                                               * qpochhammer_series(n, 1, n + 1, prec=40)).inverse()
    out["U_ok"] = all((int(ex[i]) - int(Ux[i])) % p == 0 for i in range(40))
    nine = [int(c) for c in U.coeffs()] + [0] * N
    nine = [nine[i] if i % 13 == 9 else 0 for i in range(N)]
    res = {}
    for key, pr in (("printed", True), ("dropped", "drop"), ("corrected", False)):
        A = _h1505_06467_A139(N, p, pr)
        a = [int(c) for c in A.coeffs()] + [0] * N
        bad = [i for i in range(N) if (a[i] - nine[i]) % p]
        res[key] = bad[0] if bad else None
    out["u13_N"] = N
    out["u13"] = res
    # the remark after (3.11): the q^{13n+5} combination against (4) q^5 E(13)^10/E(169)^2 mod 13
    N2 = 1300
    from flint import nmod_poly
    Q = {a: _h1505_06467_P(a, 13, N2, p) for a in range(1, 7)}

    def mono(e, c=1):
        return nmod_poly([0] * e + [c], p)
    lhs = (mono(5, 11) * Q[2] * Q[3]).mul_low(Q[4] * Q[6], N2) + (mono(5, 6) * Q[1] * Q[4]).mul_low(Q[5] * Q[6], N2) \
        + (mono(18, 5) * Q[1] * Q[2]).mul_low(Q[3] * Q[5], N2)
    rhs = (_h1505_06467_E(13, N2, p) ** 10).mul_low((_h1505_06467_E(169, N2, p) ** 2).inverse_series_trunc(N2), N2)
    out["rem_N"] = N2
    out["rem_printed"] = (lhs - rhs).truncate(N2) == 0
    out["rem_corrected"] = (lhs - (rhs * mono(5, 4)).truncate(N2)).truncate(N2) == 0
    # the mu example in Section 1
    lhs_mu, m = _h1505_06467_mu(("0.13", "0.31"))
    out["mu_minus"] = float(abs(lhs_mu + 1j * m))
    out["mu_plus"] = float(abs(lhs_mu - 1j * m))
    out["mu_size"] = float(abs(lhs_mu))
    return out


def values_1505_06467(d, V):
    P = "p1505_06467."
    V[P + "chk1"] = checked(all(r["corrected"] for r in d["as"]) and not d["as"][0]["printed"],
                            "1505.06467: Atkin-Swinnerton-Dyer Lemma 4 with P(b-c)")
    V[P + "first"] = str(d["u13"]["printed"]) + checked(d["u13"]["printed"] is not None
                                                       and d["u13"]["dropped"] is not None,
                                                       "1505.06467: (1.7) as printed fails")
    V[P + "chk2"] = checked(d["U_ok"] and d["u13"]["corrected"] is None, "1505.06467: (1.7) with P(6)")
    V[P + "N2"] = str(d["u13_N"] - 1)
    V[P + "chk3"] = checked(not d["rem_printed"] and d["rem_corrected"], "1505.06467: remark after (3.11)")
    V[P + "N3"] = str(d["rem_N"] - 1)
    V[P + "chk4"] = checked(d["mu_minus"] < 1e-30 * d["mu_size"] and d["mu_plus"] > 0.1 * d["mu_size"],
                            "1505.06467: the mu example with -i")
    if d["u13"]["dropped"] != 113:  # the report: fails from q^113 (with the factor (6) dropped)
        NOTES.append(f"1505.06467 report: (1.7) without the factor first fails at q^113, computed {d['u13']['dropped']}")


# --- 1506.05344: Some smallest parts functions from variations of Bailey's lemma


def _h1506_05344_spt(N):
    """spt(n) for n <= N, from Andrews' generating function
    (1/(q)_oo) [sum n q^n/(1-q^n) + sum_{n>=1} (-1)^n q^{n(3n+1)/2} (1+q^n)/(1-q^n)^2]."""
    from cue_series import QSeries, qpochhammer_series
    A = [0] * (N + 1)
    for d in range(1, N + 1):
        for m in range(d, N + 1, d):
            A[m] += d
    n = 1
    while n * (3 * n + 1) // 2 <= N:
        e, s, k = n * (3 * n + 1) // 2, (-1) ** n, 0
        while e + n * k <= N:
            A[e + n * k] += s * (2 * k + 1)
            k += 1
        n += 1
    S = QSeries(A, prec=N + 1) * qpochhammer_series(1, 1, prec=N + 1).inverse()
    return [int(S[i]) for i in range(N + 1)]


def _h1506_05344_lovejoy17(R):
    """(1.7) of Lovejoy as quoted in Lemma 2.5 (2.21), for a Bailey pair relative to
    (a^2 q^2, q^2). Both sides are linear in alpha, and beta_n = sum_r alpha_r /
    ((q^2;q^2)_{n-r} (a^2q^4;q^2)_{n+r}), so the identity holds for every pair iff the
    coefficients of each alpha_r agree:
        sum_{n>=r} (aq;q)_{X(n)} q^{2n} / ((q^2;q^2)_{n-r} (a^2q^4;q^2)_{n+r})
          = (aq;q)_oo / ((a^2q^4;q^2)_oo [(q^2;q^2)_oo]) sum_{n>=0} q^{n(n+1)/2+2nr+2r+n} a^n / (1 - a q^{2r+1}).
    Printed: X(n) = n and no (q^2;q^2)_oo; corrected: X(n) = 2n and the extra factor.
    Returns the largest relative error of each variant over r <= R and three (a, q)."""
    import mpmath as mp
    mp.mp.dps = 40
    pts = [(mp.mpf("0.6"), mp.mpf("0.35")), (mp.mpc("-0.45", "0.3"), mp.mpc("0.3", "0.2")),
           (mp.mpf("1.7"), mp.mpf("0.25"))]
    err = {"printed": 0, "only2n": 0, "corrected": 0}
    for a, q in pts:
        for r in range(R + 1):
            rhs = mp.fsum(q ** (n * (n + 1) // 2 + 2 * n * r + 2 * r + n) * a ** n for n in range(150))
            rhs = rhs / (1 - a * q ** (2 * r + 1)) * mp.qp(a * q, q) / mp.qp(a * a * q ** 4, q * q)
            for name, two, extra in (("printed", 1, False), ("only2n", 2, False), ("corrected", 2, True)):
                lhs = mp.fsum(mp.qp(a * q, q, two * n) * q ** (2 * n)
                              / (mp.qp(q * q, q * q, n - r) * mp.qp(a * a * q ** 4, q * q, n + r))
                              for n in range(r, r + 150))
                R_ = rhs / mp.qp(q * q, q * q) if extra else rhs
                err[name] = max(err[name], abs(lhs - R_) / abs(R_))
    return {k: float(v) for k, v in err.items()}


def _h1506_05344_l9(N, Nb):
    """spt_L9(n), n <= N, from S_L9(q) = sum q^n (q^{2n+1};q^2)_oo / (q^n;q)_oo^2, and the
    weighted counts (weight spt(pi_1)) of the pairs (pi_1, pi_2) of n <= Nb with
    s(pi_1) < s(pi_2) and every part of pi_2 larger than 2 s(pi_j) even, j = 2 (printed)
    or j = 1 (corrected)."""
    from cue_series import QSeries, partitions, qpochhammer_series
    S = QSeries([], prec=N + 1)
    for n in range(1, N + 1):
        S = S + QSeries([1], n, prec=N + 1) * qpochhammer_series(2 * n + 1, 2, prec=N + 1) \
            / qpochhammer_series(n, 1, prec=N + 1) ** 2
    gf = [int(S[i]) for i in range(N + 1)]
    P = {m: list(partitions(m)) for m in range(Nb + 1)}
    counts = {1: [0] * (Nb + 1), 2: [0] * (Nb + 1)}
    for tot in range(1, Nb + 1):
        for m1 in range(1, tot + 1):
            for p1 in P[m1]:
                s1 = min(p1)
                w = p1.count(s1)
                for p2 in P[tot - m1]:
                    s2 = min(p2) if p2 else 10 ** 9
                    if s1 >= s2:
                        continue
                    for j, s in ((1, s1), (2, s2)):
                        if all(x % 2 == 0 for x in p2 if x > 2 * s):
                            counts[j][tot] += w
    return gf, counts


def _h1506_05344_f1(N):
    """S_F1(q) = sum_{n>=1} q^{n(n-1)/2} (q^{2n+1})_oo / (q^n, q^n, -q^{n+1})_oo, and the
    constant term of S_F1(z,q) = (q)_oo / (z, 1/z, -q)_oo sum_{n>=1} (z, 1/z, -q)_n q^{n(n-1)/2} / (q)_{2n}
    at z = 2."""
    from fractions import Fraction as Fr

    from cue_series import QSeries
    from cue_series import qpochhammer_series as qp
    S = QSeries([], prec=N + 1)
    Sz = QSeries([], prec=N + 1)
    z = Fr(2)
    for n in range(1, N + 2):
        if n * (n - 1) // 2 > N:
            break
        t = QSeries([1], n * (n - 1) // 2, prec=N + 1)
        S = S + t * qp(2 * n + 1, prec=N + 1) / (qp(n, prec=N + 1) ** 2 * qp(n + 1, c=-1, prec=N + 1))
        # (z,1/z;q)_n / (z,1/z;q)_oo = 1/(z q^n, q^n/z; q)_oo, (-q)_n/(-q)_oo = 1/(-q^{n+1})_oo
        Sz = Sz + t * qp(1, prec=N + 1) / (qp(n, c=z, prec=N + 1) * qp(n, c=1 / z, prec=N + 1)
                                            * qp(n + 1, c=-1, prec=N + 1) * qp(1, 1, 2 * n))
    return [int(S[i]) for i in range(N + 1)], str(Sz[0])


def task_1506_05344() -> dict:
    N = 30000
    spt = _h1506_05344_spt(N)
    assert spt[1:9] == [1, 3, 5, 10, 14, 26, 35, 57]

    def leg(a, ell):
        a %= ell
        return 0 if a == 0 else (1 if pow(a, (ell - 1) // 2, ell) == 1 else -1)

    printed, corrected = [], []
    for ell in (5, 7, 11, 13):
        for m in (1, 2, 3):
            for L, out in ((ell * ell, printed), (ell ** (2 * m), corrected)):
                for n in range(1, 24 * N // L + 2):
                    if (L * n + 1) % 24 == 0 and leg(-n, ell) == 1 and (L * n + 1) // 24 <= N:
                        a = (L * n + 1) // 24
                        out.append([ell, m, n, a, spt[a] % ell ** m])
    bad = sorted((r for r in printed if r[4]), key=lambda r: (r[1], r[0], r[3]))
    seven = [r for r in bad if r[0] == 7 and r[1] == 2][0]
    out = {"N": N, "first_bad": bad[0], "first_bad7": seven, "nbad": len(bad), "ncorr": len(corrected),
           "corr_bad": [r for r in corrected if r[4]],
           "ncorr_m2": sum(1 for r in corrected if r[1] >= 2)}
    # Lemma 2.5, (2.21)
    out["L7_R"] = 4
    out["L7_err"] = _h1506_05344_lovejoy17(out["L7_R"])
    # spt_L9: the combinatorial description
    NL, Nb = 40, 14
    gf, counts = _h1506_05344_l9(NL, Nb)
    out["L9_Nb"] = Nb
    out["L9_gf"] = gf[:Nb + 1]
    out["L9_corr_ok"] = counts[1] == gf[:Nb + 1]
    out["L9_first_bad"] = next((n for n in range(Nb + 1) if counts[2][n] != gf[n]), None)
    # S_F1(q) and S_F1(z,q): the constant terms
    f1, z0 = _h1506_05344_f1(20)
    out["F1"] = f1[:8]
    out["F1z0"] = z0
    return out


def values_1506_05344(d, V):
    ell, m, n, a, r = d["first_bad"]
    P = "p1506_05344."
    V[P + "ell"] = str(ell) + chk_eq("1506.05344 counterexample (l,m,n)", [ell, m, n], [5, 2, 119])
    V[P + "m"] = str(m)
    V[P + "n"] = str(n)
    V[P + "a"] = str(a)
    V[P + "r"] = str(r) + chk_eq("1506.05344 spt(124) mod 25", r, 5)
    V[P + "mod"] = str(ell ** m)
    if d["first_bad7"][2:] != [47, 96, 28]:  # the verification gives spt(96) = 28 mod 49
        FLAGS.append(f"1506.05344 verification: l = 7 stated n = 47, spt(96) = 28 mod 49, computed {d['first_bad7']}")
    V[P + "chk"] = checked(not d["corr_bad"] and d["ncorr_m2"] > 0, "1506.05344: ABL congruence with l^{2m}")
    e = d["L7_err"]
    V[P + "l7R"] = str(d["L7_R"])
    V[P + "l7chk"] = checked(e["corrected"] < 1e-30 and e["printed"] > 1e-3 and e["only2n"] > 1e-3,
                             f"1506.05344: (2.21) corrected, relative errors {e}")
    V[P + "l9n"] = str(d["L9_first_bad"]) + chk_eq("1506.05344 L9 printed rule first fails", d["L9_first_bad"], 4)
    V[P + "l9chk"] = checked(d["L9_corr_ok"] and d["L9_first_bad"] is not None, "1506.05344: spt_L9 with 2s(pi_1)")
    V[P + "f1chk"] = checked(d["F1"][0] == 1 and d["F1z0"] == "1", "1506.05344: S_F1 constant term 1") \
        + chk_eq("1506.05344 spt_F1(0..5)", d["F1"][:6], [1, 3, 4, 9, 11, 18])


# --- 1506.05354: Ranks For Two Partition Quadruple Functions


def _h1506_05354_rank(N, z, which, printed):
    """RU(z,q) = F(z^2, z^{-2}, z; q) (which 1) or RV(z,q) = G(z^2, z^{-2}, z; q) (which 2) at a
    rational z, from the definitions of F and G with (q^which/(rho_2 rho_2))^n (printed) or
    (q^which/(rho_1 rho_2))^n (corrected), and from (2.1) or (2.2) of Proposition 2.1."""
    from cue_series import QSeries
    from cue_series import qpochhammer_series as qp
    r1, r2 = z * z, 1 / (z * z)
    x = 1 / (r2 * r2) if printed else 1 / (r1 * r2)
    S = QSeries([], prec=N + 1)
    for n in range(1, N + 1):
        if which * n > N:
            break
        den = qp(n, c=z, prec=N + 1) * qp(n, c=1 / z, prec=N + 1) * qp(n, c=r1, prec=N + 1) \
            * qp(n, c=r2, prec=N + 1) * qp(1, 1, 2 * n)
        S = S + x ** n * QSeries([1], which * n, prec=N + 1) / den
    F = qp(1, prec=N + 1) * S
    # Proposition 2.1: 1/((1+z)(q,z,1/z)_oo) sum_j (1-z^j)(1-z^{j-1}) z^{1-j} (-1)^j q^{e(j)}
    # / ((1-z^2q^j)(1-z^{-2}q^j)), e(j) = j(j+3)/2 (RU) or j(j+1)/2 (RV); for j = -m < 0 the
    # denominator is q^{-2m}(1-z^{-2}q^m)(1-z^2q^m).
    T = QSeries([], prec=N + 1)
    for j in range(-N - 3, N + 3):
        if j in (0, 1):
            continue
        e = j * (j + 3) // 2 if which == 1 else j * (j + 1) // 2
        m = abs(j)
        if j < 0:
            e += 2 * m
        if e > N:
            continue
        c = (1 - z ** j) * (1 - z ** (j - 1)) * z ** (1 - j) * (1 if j % 2 == 0 else -1)
        T = T + c * QSeries([1], e, prec=N + 1) / ((1 - z * z * QSeries([1], m, prec=N + 1))
                                                   * (1 - QSeries([1], m, prec=N + 1) / (z * z)))
    P = T / ((1 + z) * qp(1, prec=N + 1) * qp(0, c=z, prec=N + 1) * qp(0, c=1 / z, prec=N + 1))
    D = (F - P).O(N + 1)
    return None if D.is_zero() else int(D.valuation)


def task_1506_05354() -> dict:
    from fractions import Fraction as Fr
    N = 30
    out = {"N": N}
    for which, name in ((1, "RU"), (2, "RV")):
        for z in (Fr(2), Fr(-3, 5)):
            for printed in (True, False):
                out[f"{name}_{z}_{'p' if printed else 'c'}"] = _h1506_05354_rank(N, z, which, printed)
    return out


def values_1506_05354(d, V):
    keys = [k for k in d if k != "N" and not k.startswith("_")]
    ok = all(d[k] is None for k in keys if k.endswith("_c")) and all(d[k] is not None for k in keys if k.endswith("_p"))
    V["p1506_05354.chk"] = checked(ok, f"1506.05354: F and G with rho_1 rho_2 ({d})")


# --- 1601.06671: Overpartition rank differences modulo 7 by Maass forms


def _h1601_06671_A(x, y, z):
    from cue_series import zeta
    w = zeta(7)
    return x * (w + w ** 6) + y * (w ** 2 + w ** 5) + z * (w ** 3 + w ** 4)


def _h1601_06671_J(spec, M):
    """prod J_a^p over spec = {a: p}, J_a = (q^a, q^{14-a}; q^14)_oo, J_0 = (q^14; q^14)_oo."""
    from cue_series import QSeries, qpochhammer_series
    S = QSeries([1], prec=M + 1)
    for a, p in spec.items():
        J = qpochhammer_series(14, 14, prec=M + 1) if a == 0 else \
            qpochhammer_series(a, 14, prec=M + 1) * qpochhammer_series(14 - a, 14, prec=M + 1)
        S = S * J ** p
    return S


def _h1601_06671_theta(z, tau):
    import mpmath as mp
    return mp.fsum(mp.expjpi(n * n * tau + 2 * n * (z + mp.mpf(1) / 2))
                   for n in (mp.mpf(2 * k + 1) / 2 for k in range(-40, 40)))


def _h1601_06671_mu(u, v, tau):
    import mpmath as mp
    s = mp.fsum((-1) ** n * mp.expjpi(n * (n + 1) * tau + 2 * n * v) / (1 - mp.expjpi(2 * n * tau + 2 * u))
                for n in range(-60, 61))
    return mp.expjpi(u) / _h1601_06671_theta(v, tau) * s


def _h1601_06671_R(u, tau):
    """Zwegers' R(u; tau), with sgn(n) - E((n+a) sqrt(2y)) written through erfc."""
    import mpmath as mp
    y = mp.im(tau)
    a = mp.im(u) / y
    tot = 0
    for k in range(-60, 60):
        n = mp.mpf(2 * k + 1) / 2
        x = mp.sqrt(mp.pi) * (n + a) * mp.sqrt(2 * y)
        w = mp.erfc(x) if n > 0 else -mp.erfc(-x)
        tot += w * (-1) ** (k % 2) * mp.expjpi(-n * n * tau - 2 * n * u)
    return tot


def _h1601_06671_mut(u, v, tau):
    return _h1601_06671_mu(u, v, tau) + 0.5j * _h1601_06671_R(u - v, tau)


def _h1601_06671_eta(tau):
    import mpmath as mp
    return mp.expjpi(tau / 12) * mp.qp(mp.expjpi(2 * tau))


def _h1601_06671_nu(A):
    """The eta multiplier, eta(A tau) = nu(A) sqrt(gamma tau + delta) eta(tau), numerically."""
    import mpmath as mp
    al, be, ga, de = A
    t = mp.mpc("0.1", "0.9")
    At = (al * t + be) / (ga * t + de)
    return _h1601_06671_eta(At) / (mp.sqrt(ga * t + de) * _h1601_06671_eta(t))


def _h1601_06671_klein(a1, a2, tau, corrected):
    """Kubert-Lang Klein form t_{(a1,a2)}(tau): -q^{e} exp(pi i a2 (a1-1)) [zeta; q] / (q;q)_oo^2,
    zeta = exp(2 pi i (a1 tau + a2)), with e = B_2(a1) - 1/12 (printed) or B_2(a1)/2 - 1/12."""
    import mpmath as mp
    B2 = a1 * a1 - a1 + mp.mpf(1) / 6
    e = B2 / 2 - mp.mpf(1) / 12 if corrected else B2 - mp.mpf(1) / 12
    q = mp.expjpi(2 * tau)
    zeta = mp.expjpi(2 * (a1 * tau + a2))
    return -mp.expjpi(2 * e * tau) * mp.expjpi(a2 * (a1 - 1)) * mp.qp(zeta, q) * mp.qp(q / zeta, q) / mp.qp(q) ** 2


def _h1601_06671_P(a, c, tau, square):
    import mpmath as mp
    q = mp.expjpi(2 * tau)
    z2 = mp.expjpi(mp.mpf(4 * a) / c)
    return mp.qp(-q, q) * mp.qp(q * q, q * q) ** (2 if square else 1) / (mp.qp(q) * mp.qp(z2, q * q) * mp.qp(q * q / z2, q * q))


def _h1601_06671_cor22(a, c, tau, square):
    """|LHS - RHS| of Corollary 2.2 at tau, with P as printed (square False) or with (q^2;q^2)_oo^2.
    The left side is Lovejoy's O(z;q) = (-q)_oo/(q)_oo (1 + 2 sum_{n>=1} (1-z)(1-1/z)(-1)^n q^{n^2+n}
    / ((1-zq^n)(1-q^n/z))); the integral is evaluated termwise along z = -conj(tau) + it:
    int_0^oo e^{-At} (2y+t)^{-1/2} dt = e^{2Ay} sqrt(pi/A) erfc(sqrt(2Ay)), A = 2 pi n^2."""
    import mpmath as mp
    z = mp.expjpi(mp.mpf(2 * a) / c)
    q = mp.expjpi(2 * tau)
    lhs = 1 + 2 * mp.fsum((1 - z) * (1 - 1 / z) * (-1) ** n * q ** (n * n + n) / ((1 - z * q ** n) * (1 - q ** n / z))
                          for n in range(1, 60))
    lhs = lhs * mp.qp(-q, q) / mp.qp(q)
    N = mp.expjpi(-tau / 2) * _h1601_06671_mut(mp.mpf(2 * a) / c, tau, 2 * tau)
    x, y = mp.re(tau), mp.im(tau)
    b = mp.mpf(1) / 2 - mp.mpf(2 * a) / c
    integ = 0
    for n in range(-30, 31):
        if n == 0:
            continue
        A = 2 * mp.pi * n * n
        integ += n * mp.expjpi(2 * n * n * (-x) + 2 * n * b) * mp.exp(-2 * mp.pi * n * n * y) \
            * mp.exp(2 * A * y) * mp.sqrt(mp.pi / A) * mp.erfc(mp.sqrt(2 * A * y))
    integ = 1j * integ                      # dz = i dt
    k = (1 - z) / (1 + z)
    rhs = 2 * z * k * _h1601_06671_P(a, c, tau, square) - 2j * z * k * N + 1j * mp.sqrt(2) * k * integ
    return abs(lhs - rhs)


def _h1601_06671_N(a, c, tau):
    import mpmath as mp
    return mp.expjpi(-tau / 2) * _h1601_06671_mut(mp.mpf(2 * a) / c, tau, 2 * tau)


def _h1601_06671_N7(k, tau):
    """N_7(k; tau) = M(k, 7; 98 tau), M(a,c;tau) = q^{-(a/c-1/2)^2/2} mu~(a tau/c, tau/2; tau)."""
    import mpmath as mp
    t = 98 * tau
    e = (mp.mpf(k) / 7 - mp.mpf(1) / 2) ** 2
    return mp.expjpi(-e * t) * _h1601_06671_mut(k * t / 7, t / 2, t)


def _h1601_06671_order(a, c, A, ys):
    """Numerical invariant order of P(a, c; tau) at the cusp A(oo): the slope of
    -log|(gamma tau + delta)^{-1/2} P(a, c; A tau)| / (2 pi) in y = Im tau, tau = i y."""
    import mpmath as mp
    al, be, ga, de = A
    vals = []
    for y in ys:
        t = mp.mpc(0, y)
        At = (al * t + be) / (ga * t + de)
        v = _h1601_06671_P(a, c, At, True) / mp.sqrt(ga * t + de)
        vals.append(-mp.log(abs(v)) / (2 * mp.pi))
    return (vals[1] - vals[0]) / (ys[1] - ys[0])


def _h1601_06671_new():
    """The checks of Corollaries 2.2 and 3.2, the Klein form, the expression of P through it,
    Proposition 5.2, Proposition 6.5 and the sign of f_{N, -rho}."""
    from fractions import Fraction as Fr

    import mpmath as mp
    mp.mp.dps = 30
    out = {}
    # Corollary 2.2
    taus = [mp.mpc("0.13", "0.62"), mp.mpc("-0.31", "0.45")]
    cases = [(1, 7), (2, 7), (3, 7), (1, 5), (2, 9)]
    out["c22_pts"] = len(taus) * len(cases)
    out["c22_corr"] = float(max(_h1601_06671_cor22(a, c, t, True) for a, c in cases for t in taus))
    out["c22_print"] = float(min(_h1601_06671_cor22(a, c, t, False) for a, c in cases for t in taus))
    # Corollary 3.2, A in Gamma_0(2) cap Gamma_0(c), chosen with a gamma / c and alpha gamma / c of different parity
    mats = [((2, 12), (1, 0, 12, 1)), ((4, 10), (1, 0, 10, 1)), ((2, 6), (1, 0, 6, 1)), ((2, 6), (7, 1, 48, 7))]
    worst_c, best_p = 0, 10
    for (a, c), A in mats:
        al, be, ga, de = A
        A2 = (al, 2 * be, ga // 2, de)
        for t in (mp.mpc(mp.mpf(-de) / ga + mp.mpf("0.003"), mp.mpf(1) / ga),
                  mp.mpc(mp.mpf(-de) / ga - mp.mpf("0.002"), mp.mpf("1.3") / ga)):
            At = (al * t + be) / (ga * t + de)
            base = _h1601_06671_nu(A2) ** -3 * mp.expjpi(-(mp.mpf(-2 * a * a * ga * de) / c ** 2
                                                         + mp.mpf(2 * a * (1 - de)) / c + mp.mpf(al * be) / 2)) \
                * mp.sqrt(ga * t + de) * _h1601_06671_N(a * de, c, t)
            lhs = _h1601_06671_N(a, c, At)
            sc = (-1) ** ((be + (al - 1) // 2 + a * ga // c) % 2)
            sp = (-1) ** ((be + (al - 1) // 2 + al * ga // c) % 2)
            worst_c = max(worst_c, abs(lhs - sc * base) / abs(lhs))
            if sc != sp:
                best_p = min(best_p, abs(lhs - sp * base) / abs(lhs))
    out["c32_corr"], out["c32_print"] = float(worst_c), float(best_p)
    # the Klein form: t(A tau) = (gamma tau + delta)^{-1} t_{(a1,a2)A}(tau)
    kc, kp = 0, 10
    for (a1, a2) in ((mp.mpf(1) / 3, mp.mpf(1) / 5), (mp.mpf(0), mp.mpf(2) / 7), (mp.mpf(3) / 7, mp.mpf(0))):
        for A in ((1, 1, 0, 1), (0, -1, 1, 0), (2, 1, 5, 3)):
            al, be, ga, de = A
            t = mp.mpc("0.11", "0.83")
            At = (al * t + be) / (ga * t + de)
            b1, b2 = a1 * al + a2 * ga, a1 * be + a2 * de
            for corr in (True, False):
                lhs = _h1601_06671_klein(a1, a2, At, corr)
                rhs = _h1601_06671_klein(b1, b2, t, corr) / (ga * t + de)
                r = abs(lhs - rhs) / abs(lhs)
                if corr:
                    kc = max(kc, r)
                else:
                    kp = min(kp, r)
    out["klein_corr"], out["klein_print"] = float(kc), float(kp)
    # P through the Klein form: P = -zeta_c^{-a} eta(2tau) / (eta(tau)^2 t_{(0, 2a/c)}(2tau))
    pc, pp = 0, 10
    for a, c in ((1, 7), (2, 7), (3, 7), (2, 5)):
        for t in (mp.mpc("0.11", "0.83"), mp.mpc("-0.2", "0.5")):
            P = _h1601_06671_P(a, c, t, True)
            e = _h1601_06671_eta
            for corr in (True, False):
                zf = mp.expjpi(mp.mpf(-2 * a) / c) if corr else mp.expjpi(mp.mpf(2 * a) / c)
                expr = -zf * e(2 * t) / (e(t) ** 2 * _h1601_06671_klein(mp.mpf(0), mp.mpf(2 * a) / c, 2 * t, corr))
                r = abs(expr - P) / abs(P)
                if corr:
                    pc = max(pc, r)
                else:
                    pp = min(pp, r)
    out["Pk_corr"], out["Pk_print"] = float(pc), float(pp)
    # Proposition 5.2
    w52c, w52p = 0, 10
    for A in ((1, 0, 98, 1), (15, -2, 98, -13)):
        al, be, ga, de = A
        A2 = (al, 2 * be, ga // 2, de)
        t = mp.mpc(mp.mpf(-de) / ga, mp.mpf(1) / 98)   # gamma tau + delta = i: Im(98 tau) = Im(98 A tau) = 1
        At = (al * t + be) / (ga * t + de)
        for k in (1, 2, 3):
            fac = _h1601_06671_nu(A2) ** -3 * (-1) ** ((be + (al - 1) // 2) % 2) * mp.power(1j, -al * be) \
                * mp.sqrt(ga * t + de)
            rhs = fac * _h1601_06671_N7(k, t)
            w52c = max(w52c, abs(_h1601_06671_N7(k, At) - rhs) / abs(rhs))
            w52p = min(w52p, abs(_h1601_06671_N7(k, t) - rhs) / abs(rhs))
    out["p52_corr"], out["p52_print"] = float(w52c), float(w52p)
    # Proposition 6.5, gamma odd: numerical orders against the two formulas
    rows = []
    for a, c in ((1, 7), (2, 7), (3, 7), (1, 5)):
        for A in ((0, -1, 1, 0), (1, -1, 3, -2), (2, -1, 5, -2), (1, 0, 2, 1)):
            ga = A[2]
            num = _h1601_06671_order(a, c, A, {1: (14, 16), 2: (6, 7), 3: (16, 18), 5: (10, 12)}[ga])
            if ga % 2:
                fc = Fr(2 * a * ga, c) % 1
                fp = Fr(a * ga, c) % 1
                corr = (fc - fc * fc) / 4 - Fr(1, 16)
                prin = (fp - fp * fp) / 4 - Fr(1, 16)
            else:
                f = Fr(a * ga, c) % 1
                corr = prin = f - f * f
            rows.append([a, c, list(A), float(num), str(corr), str(prin)])
    out["p65"] = rows
    # f_{N,rho} = q^{(N-2rho)^2/(8N)} (q^rho, q^{N-rho}, q^N; q^N)_oo: f_{N,-rho} = f_{N,N+rho} = -f_{N,rho}
    fr = []
    t = mp.mpc("0.07", "0.21")

    def f(N, r):
        q = mp.expjpi(2 * t)
        return mp.expjpi(2 * t * mp.mpf((N - 2 * r) ** 2) / (8 * N)) * mp.qp(q ** r, q ** N) * mp.qp(q ** (N - r), q ** N) \
            * mp.qp(q ** N, q ** N)
    for N, r in ((98, 7), (98, 21), (14, 3), (5, 2)):
        fr.append([float(abs(f(N, -r) + f(N, r)) / abs(f(N, r))), float(abs(f(N, N + r) + f(N, r)) / abs(f(N, r)))])
    out["fsign"] = fr
    return out


def task_1601_06671() -> dict:
    from cue_series import CyclotomicSeries, QSeries, zeta
    M = 300                   # R_3 to O(q^(M+1)), so O(zeta_7; q) through q^(7M+3)
    N = 7 * M + 3
    one = QSeries([1], prec=N + 1)
    s = zeta(7) + zeta(7) ** 6
    # O(zeta;q) = sum_n (-1;q)_n q^{n(n+1)/2} / ((zeta q)_n (zeta^{-1} q)_n)
    term = CyclotomicSeries.from_qseries(one, 7)
    O = term
    n = 0
    while (n + 1) * (n + 2) // 2 <= N:
        n += 1
        fac = 2 * one if n == 1 else one + QSeries([1], n - 1, prec=N + 1)
        den = CyclotomicSeries.from_qseries(one + QSeries([1], 2 * n, prec=N + 1), 7) - s * QSeries([1], n, prec=N + 1)
        term = term * (fac * QSeries([1], n, prec=N + 1)) / den
        O = O + term
    A = _h1601_06671_A

    def J(spec):
        return _h1601_06671_J(spec, M)
    q = QSeries([1], 1, prec=M + 1)
    products = [
        (A(8, -8, 8), J({0: 1, 1: -3, 2: -3, 3: -3, 6: -2, 7: -3})),
        (A(-8, 8, -8), J({0: 1, 5: 3, 1: -3, 2: -3, 3: -2, 4: -3, 6: -3, 7: -3})),
        (A(-40, 8, -32), J({0: 1, 1: -3, 2: -3, 3: -2, 4: -1, 5: -2, 6: -1, 7: -2})),
        (A(28, -2, 20), J({0: 1, 1: -3, 2: -3, 3: -1, 4: -3, 5: -1, 6: -3})),
        (A(20, 6, 12), q * J({0: 1, 3: 1, 1: -3, 2: -3, 4: -3, 5: -2, 6: -3, 7: -1})),
        (A(8, -8, 8), J({0: 1, 1: -3, 2: -2, 3: -3, 4: -3, 7: -3})),
        (A(-8, -6, -4), q * J({0: 1, 1: -3, 2: -2, 3: -2, 5: -3, 6: -3, 7: -1})),
    ]
    lam = {}
    for k in range(-M - 1, M + 2):
        e0, a = 7 * k * (k + 1), 7 * k + 2
        e, step, sg = (e0, a, 1) if a > 0 else (e0 - a, -a, -1)
        while e <= M:
            lam[e] = lam.get(e, 0) + sg * (1 if k % 2 == 0 else -1)
            e += step
    lam = q * J({0: -1, 7: -1}) * QSeries.from_dict(lam, prec=M + 1)
    rest = sum((c * P for c, P in products), CyclotomicSeries.from_qseries(QSeries([], prec=M + 1), 7))
    resid = [O[7 * m + 3] - rest[m] for m in range(M + 1)]   # the Lambert-series term of R_3
    out = {"M": M, "N": N}
    out["ok"] = all(resid[m] == A(-8, 0, -6) * lam[m] for m in range(M + 1))
    m0 = next(m for m in range(M + 1) if lam[m] != 0)
    out["solved"] = str(resid[m0] / lam[m0])
    out["solved_is"] = resid[m0] / lam[m0] == A(-8, 0, -6)
    out.update(_h1601_06671_new())
    return out


def values_1601_06671(d, V):
    P = "p1601_06671."
    V[P + "N"] = str(d["N"])
    V[P + "chk"] = checked(d["ok"] and d["solved_is"], "1601.06671: R_3 with A(-8,0,-6)")
    V[P + "c22chk"] = checked(d["c22_corr"] < 1e-25 and d["c22_print"] > 1e-6,
                              f"1601.06671: Cor 2.2 with (q^2;q^2)^2 ({d['c22_corr']}, {d['c22_print']})")
    V[P + "c32chk"] = checked(d["c32_corr"] < 1e-25 and d["c32_print"] > 1,
                              f"1601.06671: Cor 3.2 with a gamma/c ({d['c32_corr']}, {d['c32_print']})")
    V[P + "kleinchk"] = checked(d["klein_corr"] < 1e-25 and d["klein_print"] > 1e-3,
                                f"1601.06671: Klein form with B_2/2 ({d['klein_corr']}, {d['klein_print']})")
    V[P + "pkchk"] = checked(d["Pk_corr"] < 1e-25 and d["Pk_print"] > 1e-3,
                             f"1601.06671: P via the Klein form with zeta^-a ({d['Pk_corr']}, {d['Pk_print']})")
    V[P + "p52chk"] = checked(d["p52_corr"] < 1e-20 and d["p52_print"] > 1e-3,
                              f"1601.06671: Prop 5.2 at A tau ({d['p52_corr']}, {d['p52_print']})")
    from fractions import Fraction as Fr
    ok = True
    for a, c, A, num, corr, prin in d["p65"]:
        corr, prin = Fr(corr), Fr(prin)
        ok = ok and abs(num - float(corr)) < 1e-3 and (corr == prin or abs(num - float(prin)) > 5e-3)
    V[P + "p65chk"] = checked(ok, f"1601.06671: Prop 6.5 with {{2a gamma/c}} ({d['p65']})")
    V[P + "fchk"] = checked(max(max(r) for r in d["fsign"]) < 1e-25, "1601.06671: f_{N,-rho} = -f_{N,rho}")


# --- 1601.06674: The generating function of the $M_2$-rank of partitions without repeated odd parts as a mock modular form


def task_1601_06674() -> dict:
    """f_{N,rho} = q^{(N-2rho)^2/(8N)} (q^rho, q^{N-rho}, q^N; q^N)_oo: f_{N,-rho} = f_{N,rho+N} = -f_{N,rho},
    exactly as q-series: the q-power prefactors and the products, compared termwise."""
    from fractions import Fraction as Fr

    from cue_series import QSeries
    from cue_series import qpochhammer_series as qp
    L = 300
    rows = []
    for N, r in ((4, 1), (196, 7), (196, 21), (28, 5), (9, 2)):
        def f(rho):
            """(exponent of the prefactor, the product (with q^{-k} factors moved out) as a QSeries)."""
            e = Fr((N - 2 * rho) ** 2, 8 * N)
            # (q^rho; q^N)_oo (q^{N-rho}; q^N)_oo with rho possibly <= 0 or >= N: pull out the factors
            # (1 - q^{-j}) = -q^{-j} (1 - q^j) of non-positive exponent
            sgn, shift, prod = 1, 0, qp(N, N, prec=L + 1)
            for b in (rho, N - rho):
                k = b
                while k <= 0:
                    sgn, shift = -sgn, shift + k
                    prod = prod * (1 - QSeries([1], -k, prec=L + 1))
                    k += N
                prod = prod * qp(k, N, prec=L + 1)
            return e + shift, sgn, prod
        e0, s0, p0 = f(r)
        ok = all(e == e0 and s == -s0 and (p - p0).O(L + 1).is_zero() for e, s, p in (f(-r), f(N + r)))
        rows.append([N, r, ok])
    return {"L": L, "rows": rows}


def values_1601_06674(d, V):
    V["p1601_06674.fchk"] = checked(all(r[2] for r in d["rows"]), "1601.06674: f_{N,-rho} = -f_{N,rho}")


# --- 1608.08132: Higher Order Smallest Parts Functions and Rank-Crank Moment Inequalities from Bailey Pairs


def _h1608_08132_bailey(alpha, beta, base, nmax, L):
    """The first n <= nmax at which beta_n != sum_k alpha_k / ((Q;Q)_{n-k} (Q;Q)_{n+k}), Q = q^base
    (a Bailey pair relative to (1, Q)), through q^L; None if there is none."""
    from cue_series import QSeries

    def qp(a, b=1, n=None, c=1):
        return _h1608_08132_qp(a, b, n, c, L)
    for n in range(nmax + 1):
        s = QSeries([], prec=L + 1)
        for k in range(n + 1):
            s = s + alpha(k) / (qp(base, base, n - k) * qp(base, base, n + k))
        if not (s - beta(n)).O(L + 1).is_zero():
            return n
    return None


def _h1608_08132_qp(a, b, n, c, L):
    """(c q^a; q^b)_n to O(q^(L+1)) (n None: infinite)."""
    from cue_series import qpochhammer_series
    return qpochhammer_series(a, b, n, c=c, prec=L + 1)


def _h1608_08132_mono(e, L, c=1):
    from cue_series import QSeries
    return QSeries([c], e, prec=L + 1) if e <= L else QSeries([], prec=L + 1)


def _h1608_08132_twovar(P, terms, L):
    """N(m, n), n <= L, of P(q) (1 + sum c(q) (1-z)(1-1/z) / ((1-zq^a)(1-q^a/z))), for terms
    = [(c, a)] with c a dict {exponent: coefficient}: a dict m -> list of coefficients."""
    N = {}

    def add(m, e, v):
        N.setdefault(m, [0] * (L + 1))[e] += v
    add(0, 0, 1)
    for c, a in terms:
        for e0, v in c.items():
            if e0 > L:
                continue
            for i in range((L - e0) // a + 1):
                for j in range((L - e0) // a - i + 1):
                    e = e0 + a * (i + j)
                    add(i - j, e, 2 * v)
                    add(i - j + 1, e, -v)
                    add(i - j - 1, e, -v)
    out = {}
    for m, co in N.items():
        s = [sum(P[i] * co[e - i] for i in range(e + 1)) for e in range(L + 1)]
        if any(s):
            out[m] = s
    return out


def _h1608_08132_tails(L, k, base=1):
    """T[n] = sum_{n_k >= ... >= n_2 >= n} prod_j h(n_j), h(n) = Q^n/(1-Q^n)^2 with Q = q^base,
    for k - 1 factors (T[n] = 1 when k = 1), as QSeries to O(q^(L+1)), n = 1..L+1."""
    from cue_series import QSeries
    one = QSeries([1], prec=L + 1)
    h = {n: _h1608_08132_mono(base * n, L) / (one - _h1608_08132_mono(base * n, L)) ** 2 for n in range(1, L + 2)}
    T = {n: one for n in range(1, L + 3)}
    for _ in range(k - 1):
        S, acc = {}, QSeries([], prec=L + 1)
        for n in range(L + 1, 0, -1):
            acc = acc + h[n] * T[n]
            S[n] = acc
        S[L + 2] = QSeries([], prec=L + 1)
        T = S
    return T


def task_1608_08132() -> dict:
    from cue_series import QSeries
    L = 40

    def qp(a, b=1, n=None, c=1, prec=None):
        return _h1608_08132_qp(a, b, n, c, L)
    out = {"L": L}
    one = QSeries([1], prec=L + 1)
    mono = _h1608_08132_mono
    # (i) the third Bailey pair quoted in the introduction, relative to (1, q^2)
    beta = lambda n: one / (qp(1, 2, n, c=-1) * qp(2, 2, n))  # noqa: E731
    for name, two in (("printed", 2), ("corrected", 1)):
        alpha = lambda n, two=two: one if n == 0 else \
            mono(2 * n * n - n, L, two * (-1) ** n) * (one + mono(2 * n, L))  # noqa: E731
        out[f"pair_{name}"] = _h1608_08132_bailey(alpha, beta, 2, 6, L)
    out["pair_nmax"] = 6

    # (ii) Corollary 2.2 (13): the Bailey pair of X4 and R_{X4}(z,q) at z = 2
    def a42(n):
        if n == 0:
            return one
        k, r = (n + 1) // 4, n % 4
        if r == 2:
            return QSeries([], prec=L + 1)
        if r == 3:
            return mono(8 * k * k - 2 * k, L, -1)
        if r == 0:
            k = n // 4
            return mono(8 * k * k - 2 * k, L) * (one + mono(4 * k, L))
        k = n // 4
        return mono(8 * k * k + 2 * k, L, -1)

    def b42(n):
        return one if n == 0 else mono(n, L) * qp(2, 2, n - 1, c=-1) / qp(1, 1, 2 * n)
    out["X4_pair"] = _h1608_08132_bailey(a42, b42, 1, 8, L)
    from fractions import Fraction as Fr
    z = Fr(2)

    def lam(a):
        return (1 - z) * (1 - 1 / z) / ((one - z * mono(a, L)) * (one - mono(a, L) / z))
    P = one / qp(1, prec=L + 1)
    R = one
    for n in range(1, L + 1):
        R = R + a42(n) * mono(n, L) * lam(n)
    R = P * R
    for name, e in (("printed", lambda n: 8 * n * n + 2), ("corrected", lambda n: 8 * n * n + 2 * n)):
        D = one
        for n in range(1, L + 1):
            D = D - mono(8 * n * n + 2 * n - 1, L) * lam(4 * n - 1) + mono(e(n), L) * (one + mono(4 * n, L)) * lam(4 * n)
        for n in range(L + 1):
            D = D - mono(8 * n * n + 6 * n + 1, L) * lam(4 * n + 1)
        diff = (P * D - R).O(L + 1)
        out[f"R42_{name}"] = None if diff.is_zero() else int(diff.valuation)
    # (vi) Table 1, X4: spt^{X4}_k(n) = P sum (q)_{n_1}^2 beta_{n_1} q^{n_1+...+n_k} / prod (1-q^{n_j})^2
    spt42 = {}
    for k in (1, 2, 3):
        T = _h1608_08132_tails(L, k)
        S = QSeries([], prec=L + 1)
        for n1 in range(1, L + 1):
            S = S + qp(1, 1, n1) ** 2 * b42(n1) * mono(n1, L) / (one - mono(n1, L)) ** 2 * T[n1]
        spt42[k] = [int((P * S)[i]) for i in range(L + 1)]
    out["X4_spt1"] = spt42[1][:12]
    out["X4_zero_at_1"] = all(spt42[k][1] == 0 for k in (1, 2, 3))
    out["X4_pos"] = all(spt42[1][n] > 0 for n in range(2, L + 1))

    # (v) Corollary 2.3: eta^{A5}_{2k} - eta^{A3}_{2k}, from (2.1) with the alpha_n of A3 and A5
    def alphaA(n, s):  # s = 2 (A3: q^{6j^2 -+ 2j}) or s = 1 (A5: q^{3j^2 -+ j})
        j, r = (n + 1) // 3, n % 3
        f = 3 if s == 1 else 6
        if r == 2:
            return mono(f * j * j - s * j, L, -1)
        j = n // 3
        if r == 0:
            return mono(f * j * j - s * j, L) + mono(f * j * j + s * j, L)
        return mono(f * j * j + s * j, L, -1)
    cor23 = {}
    for k in (1, 2, 3):
        diff = QSeries([], prec=L + 1)
        for n in range(1, L + 1):
            if n * k > L:
                break
            diff = diff - (alphaA(n, 1) - alphaA(n, 2)) * mono(n * k, L) / (one - mono(n, L)) ** (2 * k)
        diff = P * diff
        T = _h1608_08132_tails(L, k)
        for name, c1 in (("printed", 1), ("corrected", 2)):
            S = QSeries([], prec=L + 1)
            for n1 in range(2, L + 1):
                inner = sum((mono(j * n1, L) for j in range(n1 - 1)), QSeries([], prec=L + 1))
                S = S + mono(c1 * n1, L) * inner / (qp(n1 + 1, 1, n1) * qp(n1, prec=L + 1)) * T[n1]
            d = (S - diff).O(L + 1)
            cor23[f"{name}{k}"] = None if d.is_zero() else int(d.valuation)
    out["cor23"] = cor23

    # (iv) Corollary 2.2 (27): eta^{Y4}_{2k}(n) from the two-variable R_{Y4}(z,q)
    Pq = [int(c) for c in (one / qp(2, 2, prec=L + 1) ** 2).coefficients(0, L + 1)]
    terms = []
    for n in range(1, L + 1):
        if 6 * n * n + n <= L:
            s = (-1) ** n
            terms.append(({6 * n * n + n: s, 6 * n * n + 7 * n: s}, 4 * n))
    for n in range(L + 1):
        if 6 * n * n + 7 * n + 2 <= L:
            s = (-1) ** (n + 1)
            terms.append(({6 * n * n + 7 * n + 2: s, 6 * n * n + 13 * n + 5: -s}, 4 * n + 2))
    Nmn = _h1608_08132_twovar(Pq, terms, L)
    from math import factorial, prod

    def binom(x, r):  # the binomial polynomial, also for negative x
        return prod(x - i for i in range(r)) // factorial(r)
    y4 = {}
    for k in (1, 2):
        eta = [sum(binom(m + k - 1, 2 * k) * v[n] for m, v in Nmn.items()) for n in range(L + 1)]
        S = QSeries([], prec=L + 1)
        for n in range(1, L + 1):
            S = S + mono(6 * n * n - 3 * n + 4 * n * k, L, (-1) ** (n + 1)) * (one + mono(6 * n, L)) \
                / (one - mono(4 * n, L)) ** (2 * k)
        for n in range(L + 1):
            S = S + mono(6 * n * n + 3 * n + (4 * n + 2) * k, L, (-1) ** n) * (one - mono(6 * n + 3, L)) \
                / (one - mono(4 * n + 2, L)) ** (2 * k)
        S = S / qp(2, 2, prec=L + 1) ** 2
        y4[k] = all(S[n] == eta[n] for n in range(1, L + 1))
    out["Y4"] = y4

    # (vii) Definition 4.1, S^{X5}: the weighted count (weight spt(pi_1)) as a generating
    # function, against P (q)_n^2 beta_n q^n / (1-q^n)^2 with the Bailey pair of X5
    PX5 = qp(1, c=-1, prec=L + 1) / qp(1, prec=L + 1)
    gf = QSeries([], prec=L + 1)
    sets = {"printed": QSeries([], prec=L + 1), "corrected": QSeries([], prec=L + 1)}
    for n in range(1, L + 1):
        b = qp(3, 3, n - 1, c=-1) / (qp(1, 1, n, c=-1) * qp(1, 1, 2 * n - 1))
        gf = gf + PX5 * qp(1, 1, n) ** 2 * b * mono(n, L) / (one - mono(n, L)) ** 2
        pi1 = mono(n, L) / ((one - mono(n, L)) ** 2 * qp(n + 1, prec=L + 1))
        pi2 = qp(3, 3, n - 1, c=-1)
        sets["corrected"] = sets["corrected"] + pi1 * pi2 * qp(n + 1, prec=L + 1, c=-1) / qp(n + 1, 1, n - 1)
        sets["printed"] = sets["printed"] + pi1 * pi2 * qp(n + 1, 1, n - 1, c=-1) / qp(1, prec=L + 1)
    for name, s in sets.items():
        d = (s - gf).O(L + 1)
        out[f"X5_{name}"] = None if d.is_zero() else int(d.valuation)
    return out


def values_1608_08132(d, V):
    P = "p1608_08132."
    V[P + "pairn"] = str(d["pair_printed"])
    V[P + "pairchk"] = checked(d["pair_printed"] == 1 and d["pair_corrected"] is None,
                               "1608.08132: GJS1 pair without the 2")
    V[P + "r42chk"] = checked(d["X4_pair"] is None and d["R42_corrected"] is None and d["R42_printed"] is not None,
                              "1608.08132: R_{X4} with q^{8n^2+2n}")
    V[P + "y4chk"] = checked(all(d["Y4"].values()), "1608.08132: eta^{Y4} with 3n")
    c = d["cor23"]
    V[P + "cor23chk"] = checked(all(c[f"corrected{k}"] is None and c[f"printed{k}"] is not None for k in (1, 2, 3)),
                                f"1608.08132: Cor 2.3 with q^{{2n_1}} ({c})")
    V[P + "x5chk"] = checked(d["X5_corrected"] is None and d["X5_printed"] is not None,
                             "1608.08132: S^{X5} with pi_4")
    V[P + "x4chk"] = checked(d["X4_zero_at_1"] and d["X4_pos"], "1608.08132: Table 1, X4 from n = 2") \
        + chk_eq("1608.08132 spt^{X4}_1(1..11)", d["X4_spt1"][1:12], [0, 1, 2, 6, 9, 21, 30, 56, 82, 136, 192])


# --- 1612.08219: On a modularity conjecture of Andrews, Dixit, Schultz, and Yee


def _h1612_08219_lowering(t, dps, h_exp, k_exp):
    """L(P^_omega) at tau = t, with the two sides of Theorem 4.4 iii) (printed and
    corrected). P^_omega = (i/(4 pi^2 eta^6)) F'(0)^2 + e^{-pi i/4} eta(4t)/(4 pi^2
    eta^3 eta(2t)^2) F''(0), F = e(-t/8) e(z/2) (theta mu^(z, t/2+1/4) + ...), with
    mu^ = mu + (i/2) R (Zwegers). z-derivatives are Wirtinger d/dz (central
    differences, step 10^-h_exp); L = -2 i v^2 d/dtaubar, by a fourth-order central
    difference (step 10^-k_exp)."""
    from mpmath import erf, erfc, exp, mp, mpc, mpf, pi, sign, sqrt

    mp.dps = dps
    N = 30
    eye = mpc(0, 1)

    def e(x):
        return exp(2 * pi * eye * x)

    def eta(s):
        q = e(s)
        p = mpc(1)
        for n in range(1, 400):
            p *= 1 - q**n
        return e(s / 24) * p

    def theta(z, s):
        tot = mpc(0)
        for k in range(-N, N):
            n = k + mpf(1) / 2
            tot += exp(pi * eye * n * n * s + 2 * pi * eye * n * (z + mpf(1) / 2))
        return tot

    def R(w, s):
        v, y = s.imag, w.imag
        tot = mpc(0)
        for k in range(-N, N):
            n = k + mpf(1) / 2
            w0 = (n + y / v) * sqrt(2 * v)
            if sign(w0) == sign(n):     # sgn(n) - E(w0), without cancellation
                c = sign(n) * erfc(sqrt(pi) * abs(w0))
            else:
                c = sign(n) + sign(n) * erf(sqrt(pi) * abs(w0))
            tot += c * (-1)**k * e(-n * n * s / 2) * e(-n * w)
        return tot

    def theta_mu(z, z2, s):
        q = e(s)
        tot = mpc(0)
        for n in range(-N, N + 1):
            tot += (-1)**n * e(n * z2) * q**(mpf(n * (n + 1)) / 2) / (1 - e(z) * q**n)
        return theta(z, s) * exp(pi * eye * z) / theta(z2, s) * tot

    def calF(z, s):
        z2 = s / 2 + mpf(1) / 4
        return e(-s / 8) * e(z / 2) * (theta_mu(z, z2, s) + eye / 2 * theta(z, s) * R(z - z2, s))

    h = mpf(10) ** -h_exp

    def derivs(s):
        f = lambda z: calF(z, s)  # noqa: E731
        fx, fmx, fy, fmy = f(h), f(-h), f(eye * h), f(-eye * h)
        d1 = ((fx - fmx) - eye * (fy - fmy)) / (4 * h)
        a = (fx + fmx - fy - fmy) / h**2
        b = (f(h + eye * h) - f(h - eye * h) - f(-h + eye * h) + f(-h - eye * h)) / (4 * h * h)
        return d1, (a - 2 * eye * b) / 4

    def Phat(s):
        Fp, Fpp = derivs(s)
        et = eta(s)
        return (eye / (4 * pi**2 * et**6)) * Fp**2 \
            + exp(-pi * eye / 4) / pi**2 * eta(4 * s) / (4 * et**3 * eta(2 * s)**2) * Fpp

    k = mpf(10) ** -k_exp

    def d4(g, s, step):
        return (-g(s + 2 * step) + 8 * g(s + step) - 8 * g(s - step) + g(s - 2 * step)) / (12 * k)

    du = d4(Phat, t, k)
    dv = d4(Phat, t, eye * k)
    Lval = -2 * eye * t.imag**2 * (du + eye * dv) / 2
    v = t.imag
    Fp, _ = derivs(t)
    cj = lambda x: x.conjugate()  # noqa: E731
    f1 = v ** (mpf(3) / 2) * cj(eta(4 * t)) ** 3        # eta(-4 taubar) = conj(eta(4 tau))
    f2 = Fp / eta(t) ** 3
    f3 = eta(4 * t) / eta(2 * t) ** 2
    f4_printed = sqrt(v) * cj(eta(2 * t)) ** 5 / (cj(eta(t)) ** 2 * cj(eta(4 * t)) ** 2)
    f4_corr = sqrt(v) * cj(eta(2 * t)) ** 2 / cj(eta(4 * t))
    A = exp(3 * pi * eye / 4) * sqrt(2) / pi * f1 * f2
    printed = A - exp(pi * eye / 4) / (2 * sqrt(2) * pi) * f3 * f4_printed
    corrected = A - 1 / (2 * sqrt(2) * pi) * f3 * f4_corr
    return abs(Lval), abs(Lval - printed), abs(Lval - corrected)


def _h1612_08219_jacobi(dps):
    """Numerical theta, eta, mu^ (Zwegers' completed mu), F^ and G^ of Section 4,
    at precision dps, as functions of (z..., tau)."""
    from mpmath import erf, erfc, exp, mp, mpc, mpf, pi, qp, sign, sqrt

    mp.dps = dps
    N = 40
    eye = mpc(0, 1)

    def e(x):
        return exp(2 * pi * eye * x)

    def eta(s):
        return e(s / 24) * qp(e(s))

    def theta(z, s):
        tot = mpc(0)
        for k in range(-N, N):
            n = k + mpf(1) / 2
            tot += exp(pi * eye * n * n * s + 2 * pi * eye * n * (z + mpf(1) / 2))
        return tot

    def R(w, s):
        v, y = s.imag, w.imag
        tot = mpc(0)
        for k in range(-N, N):
            n = k + mpf(1) / 2
            w0 = (n + y / v) * sqrt(2 * v)
            if sign(w0) == sign(n):
                c = sign(n) * erfc(sqrt(pi) * abs(w0))
            else:
                c = sign(n) + sign(n) * erf(sqrt(pi) * abs(w0))
            tot += c * (-1) ** k * e(-n * n * s / 2) * e(-n * w)
        return tot

    def mu(u, v, s):
        q = e(s)
        tot = mpc(0)
        for n in range(-N, N + 1):
            tot += (-1) ** n * e(n * v) * q ** (mpf(n * (n + 1)) / 2) / (1 - e(u) * q**n)
        return exp(pi * eye * u) / theta(v, s) * tot

    def muhat(u, v, s):
        return mu(u, v, s) + eye / 2 * R(u - v, s)

    def Fhat(z1, z2, z3, s):
        return eye * theta(z1, s) * muhat(z1, z2, s) * muhat(z1, z3, s) \
            - eta(s) ** 3 * theta(z2 + z3, s) / (theta(z2, s) * theta(z3, s)) * muhat(z1, z2 + z3, s)

    def Ghat(z1, z2, z3, s):
        tot = mpc(0)
        for al in (0, 1):
            for be in (0, 1):
                tot += eye ** (-al - be) * Fhat(z1, z2 / 2 + mpf(al) / 2, z3 / 2 + mpf(be) / 2, s)
        return tot

    return {"e": e, "eta": eta, "theta": theta, "R": R, "mu": mu, "Ghat": Ghat}


def _h1612_08219_ghat_ell():
    """(E:Ghatell) of Lemma 4.2: for shifts (n1,m1,n2,m2,n3,m3) with m2, m3, n2, n3 even and
    n1 = n2/2 = n3/2 (mod 2), the relative errors of the printed factor
    zeta_1^{n1-n2-n3} ... and of the corrected zeta_1^{n1-n2/2-n3/2} ..."""
    from mpmath import mpc, mpf, nstr

    J = _h1612_08219_jacobi(40)
    e, G = J["e"], J["Ghat"]
    s = mpc("0.07", "0.81")
    z = [mpc("0.113", "0.041"), mpc("-0.217", "0.063"), mpc("0.171", "-0.052")]
    g0 = G(*z, s)
    rows = []
    for n1, m1, n2, m2, n3, m3 in [(1, 0, 2, 0, 2, 0), (2, 0, 0, 0, 4, 2), (0, 0, 4, 0, 0, 0), (1, 1, -2, 2, 2, 0)]:
        lhs = G(z[0] + n1 * s + m1, z[1] + n2 * s + m2, z[2] + n3 * s + m3, s)
        sg = (-1) ** (n1 + n2 // 2 + n3 // 2 + m1 + m2 // 2 + m3 // 2)
        rest = e(z[1] * (mpf(n2) / 4 - mpf(n1) / 2)) * e(z[2] * (mpf(n3) / 4 - mpf(n1) / 2)) \
            * e(s * (mpf(n1 * n1) / 2 + mpf(n2 * n2) / 8 + mpf(n3 * n3) / 8 - mpf(n1 * n2) / 2 - mpf(n1 * n3) / 2))
        printed = sg * e(z[0] * (n1 - n2 - n3)) * rest * g0
        corr = sg * e(z[0] * (n1 - mpf(n2) / 2 - mpf(n3) / 2)) * rest * g0
        rows.append({"shift": [n1, m1, n2, m2, n3, m3], "printed": nstr(abs(lhs - printed) / abs(lhs), 10),
                     "corrected": nstr(abs(lhs - corr) / abs(lhs), 10)})
    return rows


def _h1612_08219_gamma(box):
    """The matrices (a b; c d) of the paper's group Gamma (4 | c, c/4 = (d-1)/2 = b (mod 2))
    with c != 0 and |a|, |b|, |c|, |d| <= box."""
    from math import gcd
    out = []
    for c in range(-(box // 4) * 4, box + 1, 4):
        if c == 0:
            continue
        for d in range(-box, box + 1):
            if d % 2 == 0 or gcd(c, d) != 1 or ((d - 1) // 2 - c // 4) % 2:
                continue
            for b in range(-box, box + 1):
                if (b - c // 4) % 2 or (1 + b * c) % d:
                    continue
                a = (1 + b * c) // d
                if abs(a) <= box:
                    out.append((a, b, c, d))
    return out


def _h1612_08219_multipliers():
    """The multipliers before Theorem 4.4. psi is the eta multiplier, eta(g tau) =
    psi(g) (c tau + d)^{1/2} eta(tau), evaluated numerically (and rounded to a 24th root
    of unity). For matrices g in Gamma: the multipliers of eta(4 tau)^3 (chi_1) and of
    eta(2 tau)^2/eta(4 tau) (chi_4, the corrected f_4), against the printed and corrected
    formulas; and for chi_2, the multiplier of f_2 = F'(0)/eta^3 (Wirtinger derivative, as in
    the Theorem 4.4 check) at a few matrices, against the printed chi_2 and against
    psi(a,4b;c/4,d)^{-3}, which is then compared with the printed chi_2 on all of Gamma in a box."""
    from mpmath import mp, mpc, mpf, nint, pi, sqrt

    J = _h1612_08219_jacobi(100)
    e, eta = J["e"], J["eta"]
    eye = mpc(0, 1)

    def psi(a, b, c, d):
        if c == 0:
            return e(mpf(b) / 24) if d == 1 else None
        t = mpc(-mpf(d) / c, mpf(1) / abs(c))
        val = eta((a * t + b) / (c * t + d)) / (sqrt(c * t + d) * eta(t))
        k = int(nint(mp.arg(val) / (2 * pi) * 24)) % 24
        assert abs(val - e(mpf(k) / 24)) < mpf(10) ** -40
        return k            # psi = e(k/24)

    def chi2_printed(a, b, c, d):          # as a power of e(1/48)
        if c % 8 == 0:
            return (12 * (c // 8) + 24 * (((d - 1) // 4) % 2)) % 48
        return (12 - 3 * c // 2) % 48       # i e^{-pi i c/16}

    mats = _h1612_08219_gamma(13)
    bad1 = good1 = bad4 = good4 = 0
    for a, b, c, d in mats[:40]:
        t0 = mpc(-mpf(d) / c + mpf(1) / 7, mpf(1) / abs(c))
        g = (a * t0 + b) / (c * t0 + d)
        j = c * t0 + d
        m1 = eta(4 * g) ** 3 / (sqrt(j) ** 3 * eta(4 * t0) ** 3)
        p4 = psi(a, 4 * b, c // 4, d)
        p2 = psi(a, 2 * b, c // 2, d)
        good1 += abs(m1 - e(mpf(3 * p4) / 24)) < mpf(10) ** -30
        bad1 += abs(m1 - e(mpf(p4) / 24)) > mpf("0.1")
        m4 = eta(2 * g) ** 2 / eta(4 * g) / (sqrt(j) * eta(2 * t0) ** 2 / eta(4 * t0))
        good4 += abs(m4 - e(mpf(2 * p2 - p4) / 24)) < mpf(10) ** -30
        bad4 += abs(m4 - e(mpf(5 * p2 - 2 * psi(a, b, c, d) - 2 * p4) / 24)) > mpf("0.1")
    n14 = min(40, len(mats))
    # chi_2 on all of Gamma in the box: psi(a,4b;c/4,d)^{-3} against the printed formula
    diff = sum(1 for a, b, c, d in mats if (-6 * psi(a, 4 * b, c // 4, d) - chi2_printed(a, b, c, d)) % 48)
    # f_2 = F'(0)/eta^3 at tau and g tau, for a few matrices
    h = mpf(10) ** -30

    def calF(z, s):
        z2 = s / 2 + mpf(1) / 4
        return e(-s / 8) * e(z / 2) * (J["theta"](z, s) * J["mu"](z, z2, s)
                                       + eye / 2 * J["theta"](z, s) * J["R"](z - z2, s))

    def f2(s):
        fx, fmx, fy, fmy = calF(h, s), calF(-h, s), calF(eye * h, s), calF(-eye * h, s)
        return ((fx - fmx) - eye * (fy - fmy)) / (4 * h) / eta(s) ** 3

    rows = []
    for a, b, c, d in [(5, -2, 8, -3), (-1, -1, -4, -5), (1, 0, 8, 1), (-1, -1, 4, 3), (-3, -2, 8, 5),
                       (-5, -3, 12, 7)]:
        assert (a, b, c, d) in mats
        t = mpc(-mpf(d) / c + mpf(1) / 11, mpf(1) / abs(c))
        g = (a * t + b) / (c * t + d)
        ratio = f2(g) / (sqrt(c * t + d) * f2(t))
        cor = e(mpf(-3 * psi(a, 4 * b, c // 4, d)) / 24)
        pr = e(mpf(chi2_printed(a, b, c, d)) / 48)
        rows.append({"m": [a, b, c, d], "corrected": mp.nstr(abs(ratio - cor), 5),
                     "printed": mp.nstr(abs(ratio - pr), 5)})
    return {"n14": n14, "good1": good1, "bad1": bad1, "good4": good4, "bad4": bad4,
            "box": 13, "nmats": len(mats), "chi2_diff": diff, "f2": rows}


def task_1612_08219() -> dict:
    from mpmath import mp, mpc, nstr
    DPS = 200
    mp.dps = DPS
    points = [("0.13", "0.9"), ("-0.31", "1.17"), ("0.4", "0.75")]
    rows = []
    for x, y in points:
        L, err_p, err_c = _h1612_08219_lowering(mpc(x, y), DPS, 40, 16)
        rows.append({"tau": [x, y], "L": nstr(L, 15), "printed": nstr(err_p, 15),
                     "corrected": nstr(err_c, 15)})
    return {"dps": DPS, "rows": rows, "ell": _h1612_08219_ghat_ell(), "mult": _h1612_08219_multipliers()}


def values_1612_08219(d, V):
    from mpmath import ceil, log10, mpf
    rows = d["rows"]
    off = min(mpf(r["printed"]) for r in rows)
    agree = max(mpf(r["corrected"]) for r in rows)
    V["p1612_08219.points"] = str(len(rows))
    V["p1612_08219.agree"] = "10^{%d}" % int(ceil(log10(agree)))
    V["p1612_08219.off"] = f"{float(off):.2f}"
    # stated: the printed formula is off by 0.08 (at tau = 0.13+0.9i, batch1), the
    # corrected one agrees to 2.5e-29
    first = mpf(rows[0]["printed"])
    V["p1612_08219.chk"] = chk_eq("1612.08219 printed off by", f"{float(first):.2f}", "0.08") \
        + checked(agree <= mpf("2.5e-29") and off > mpf("0.01"), "1612.08219 Thm 4.1 iii)")
    ell = d["ell"]
    V["p1612_08219.ellchk"] = checked(
        all(mpf(r["corrected"]) < mpf("1e-25") for r in ell)
        and all(mpf(r["printed"]) > mpf("1e-3") for r in ell if r["shift"][2] + r["shift"][4] != 0),
        "1612.08219: (E:Ghatell)")
    m = d["mult"]
    f2 = m["f2"]
    V["p1612_08219.multchk"] = checked(
        m["good1"] == m["n14"] and m["bad1"] > 0 and m["good4"] == m["n14"] and m["bad4"] > 0
        and all(mpf(r["corrected"]) < mpf("1e-15") for r in f2)
        and any(mpf(r["printed"]) > mpf("0.5") for r in f2) and m["chi2_diff"] > 0,
        "1612.08219: multipliers chi_1, chi_2, chi_4")
    V["p1612_08219.n2"] = str(len(f2))


# --- 1706.00521: Mock modularity of the M_d-rank of overpartitions


# cases (a, b, c, d) of Theorem 1.1(1) (d odd) and of Theorem 1.2(1) with cd^2 | 2b,
# cd^2 not dividing b (d even); (a, c, d) of Theorem 1.2(2) with d = 0 mod 4, c odd
_H1706_00521_ODD = [(1, 1, 3, 1), (1, 2, 5, 3), (2, 7, 5, 1), (1, -4, 3, 1), (1, 27, 3, 3),
                    (1, -13, 2, 3), (1, 54, 3, 3), (1, -50, 7, 3)]


_H1706_00521_EVEN = [(1, 6, 3, 2), (1, -6, 3, 2), (1, 24, 3, 4), (1, -24, 3, 4), (1, 40, 5, 4),
                     (1, 90, 5, 6), (1, 18, 3, 2), (1, 30, 3, 2), (1, 72, 3, 4)]


_H1706_00521_PART2 = [(1, 3, 4), (2, 5, 4), (1, 7, 4), (1, 3, 8)]


_H1706_00521_TAU = ("0.137", "0.61")          # Theorems 1.1(1), 1.2(1)


_H1706_00521_TAU2 = [("0.11", "0.07"), ("-0.3", "0.05")]   # Theorem 1.2(2)


def _h1706_00521_holparts(tau, dps):
    """For each case: |H - (printed)| and |H - (corrected)|, where H is the
    holomorphic part of O~_d(a,b,c;tau) computed from its definition: the first
    term, plus the finitely many terms sgn(nu) - sgn(nu + A) of Zwegers' R, minus
    q^{-b^2/(c^2d^2)}."""
    from fractions import Fraction as Fr

    import mpmath as mp
    mp.mp.dps = dps
    eps = mp.mpf(10) ** (-dps + 10)

    def qp(x):
        return mp.expjpi(2 * tau * x)

    def zc(c, x):
        x = Fr(x)
        return mp.expjpi(2 * mp.mpf(x.numerator) / (x.denominator * c))

    def sgn(x):
        return (x > 0) - (x < 0)

    def Od(z, d):     # O_d(z; q) as a Lambert-type series
        q = qp(1)
        pre = mp.qp(-q, q) / mp.qp(q, q)
        s = mp.mpc(0)
        n = 1
        while True:
            t = 2 * (1 - z) * (1 - 1 / z) * (-1)**n * q**(n * n + d * n) \
                / ((1 - z * q**(d * n)) * (1 - q**(d * n) / z))
            s += t
            if abs(t) < eps * (1 + abs(s)) and n > 3:
                break
            n += 1
        return pre * (1 + s)

    def Rhol(u, t, A):
        tot = mp.mpc(0)
        lo, hi = min(0, -A) - 1, max(0, -A) + 1
        nu = Fr(int(mp.floor(lo))) + Fr(1, 2)
        while nu <= hi:
            w = sgn(nu) - sgn(nu + A)
            if w:
                nm = mp.mpf(nu.numerator) / nu.denominator
                tot += w * (-1)**int(nu - Fr(1, 2)) * mp.expjpi(-nm * nm * t - 2 * nm * u)
            nu += 1
        return tot

    def first(a, b, c, d, sign_e):
        z = zc(c, a) * qp(Fr(b, c))
        return (1 + z) / (1 - z) * qp(sign_e * Fr(b * b, c * c * d * d)) * Od(z, d)

    def Htrue(a, b, c, d):
        B, e = Fr(b, c), -Fr(b * b, c * c * d * d)
        if d % 2 == 1:
            X = zc(c, a) * qp(Fr(-d * d, 4) + e + B)
            u = mp.mpf(2 * a) / c + (2 * mp.mpf(B.numerator) / B.denominator - d * d) * tau
            A = Fr(b, c * d * d) - Fr(1, 2)
            return first(a, b, c, d, -1) + X * Rhol(u, 2 * d * d * tau, A) - qp(e)
        X = zc(c, Fr(a, 2)) * qp(Fr(-d * d, 16) + e + B / 2) * (1j if d % 4 == 0 else 1)
        sh = Fr(1, 2) if d % 4 == 0 else 1
        u = (mp.mpf(a) / c - mp.mpf(sh.numerator) / sh.denominator) \
            + (mp.mpf(B.numerator) / B.denominator - mp.mpf(d * d) / 4) * tau
        A = Fr(2 * b, c * d * d) - Fr(1, 2)
        return first(a, b, c, d, -1) - X * Rhol(u, mp.mpf(d * d) / 2 * tau, A) - qp(e)

    def Hodd(a, b, c, d, sign_e):          # Theorem 1.1(1), with q^{sign_e b^2/(c^2d^2)}
        B, n, e = Fr(b, c), b // (c * d * d), -Fr(b * b, c * c * d * d)
        delta = 1 if b % (c * d * d) == 0 else 0
        s = first(a, b, c, d, sign_e) - qp(e) + (-1)**n * zc(c, 2 * n * a) * delta
        sg = sgn(n)
        for m in range(1, abs(n) + 1):
            ex = n * (2 * B - d * d * n - d * d) - (2 * m - 1) * sg * (B - d * d * n - Fr(d * d, 2)) \
                - m * (m - 1) * d * d - Fr(d * d, 2) + B + e
            s += 2 * (-1)**(m + n) * zc(c, (2 * n + 1 - sg * (2 * m - 1)) * a) * qp(ex)
        return s

    def Heven(a, b, c, d, rule):           # Theorem 1.2(1), delta tested by cd^2 | rule*b
        B, n, e = Fr(b, c), (2 * b) // (c * d * d), -Fr(b * b, c * c * d * d)
        dd = 1 if d % 4 == 0 else 0
        delta = (rule * b) % (c * d * d) == 0
        s = first(a, b, c, d, -1) - qp(e) + (-1)**(d * n // 2) * zc(c, a * n) * int(delta)
        sg = sgn(n)
        for m in range(1, abs(n) + 1):
            ex = n * (B - Fr(d * d * n, 4) - Fr(d * d, 4)) \
                - (2 * m - 1) * sg * (B / 2 - Fr(d * d * n, 4) - Fr(d * d, 8)) \
                - Fr(d * d, 4) * m * (m - 1) - Fr(d * d, 8) + B / 2 + e
            s += 2 * (-1)**(dd + d * n // 2) * (1j)**dd * (-1)**m * (1j)**(dd * (2 * m - 1) * sg) \
                * zc(2 * c, a * (2 * n + 1 - sg * (2 * m - 1))) * qp(ex)
        return s

    odd, even = [], []
    for a, b, c, d in _H1706_00521_ODD:
        assert 2 * a % c or b % (c * d)       # the hypothesis of the theorem
        h = Htrue(a, b, c, d)
        odd.append([[a, b, c, d], mp.nstr(abs(h - Hodd(a, b, c, d, 1)), 15),
                    mp.nstr(abs(h - Hodd(a, b, c, d, -1)), 15)])
    for a, b, c, d in _H1706_00521_EVEN:
        assert (2 * a % c or b % (c * d)) and (2 * b) % (c * d * d) == 0 and b % (c * d * d)
        h = Htrue(a, b, c, d)
        even.append([[a, b, c, d], mp.nstr(abs(h - Heven(a, b, c, d, 1)), 15),
                     mp.nstr(abs(h - Heven(a, b, c, d, 2)), 15)])
    return odd, even


def _h1706_00521_part2(tau, dps):
    """Theorem 1.2(2) is equivalent to (1+z)/(1-z) O_d - O~_d(a,0,c) =
    sum_r (-1)^{dr/2} zeta_c^{-ar} (S - S~)(r', c'; c^2d^2tau/2); both sides from
    Zwegers' R (S - S~ = -q^{-(c-2r)^2/(8c^2)} R(...)). For each case:
    |LHS|, |LHS - RHS| with (r', c') = (r, c) as printed, and with (2r, 2c)."""
    import mpmath as mp
    mp.mp.dps = dps

    def R(u, t):
        y = mp.im(t)
        A = mp.im(u) / y
        s = mp.mpc(0)
        nu0 = int(mp.floor(-A))
        for k in range(-60, 61):
            nu = mp.mpf(nu0 + k) + mp.mpf(1) / 2
            w = mp.sign(nu) - mp.erf(mp.sqrt(mp.pi) * (nu + A) * mp.sqrt(2 * y))
            s += w * (-1)**int(nu - mp.mpf(1) / 2) * mp.expjpi(-nu * nu * t - 2 * nu * u)
        return s

    def SminusSt(r, c, T):
        pre = mp.expjpi(-2 * T * mp.mpf((c - 2 * r)**2) / (8 * c * c))
        if c % 2:
            return -pre * R(r * T / c - T / 2, T)
        return -1j * pre * R(r * T / c + mp.mpf(1) / 2 - T / 2, T)

    rows = []
    for a, c, d in _H1706_00521_PART2:
        assert d % 4 == 0 and c % 2 == 1
        lhs = 1 + 1j * mp.expjpi(mp.mpf(a) / c) * mp.expjpi(-2 * tau * mp.mpf(d * d) / 16) \
            * R(-d * d * tau / 4 + mp.mpf(a) / c - mp.mpf(1) / 2, d * d * tau / 2)
        T = c * c * d * d * tau / 2

        def zc(x, c=c):
            return mp.expjpi(2 * mp.mpf(x) / c)

        printed = mp.fsum((-1)**(d * r // 2) * zc(-a * r) * SminusSt(r, c, T) for r in range(1, c))
        corr = mp.fsum((-1)**(d * r // 2) * zc(-a * r) * SminusSt(2 * r, 2 * c, T) for r in range(1, c))
        rows.append([[a, c, d], mp.nstr(abs(lhs), 15), mp.nstr(abs(lhs - printed), 15),
                     mp.nstr(abs(lhs - corr), 15)])
    return rows


def _h1706_00521_tau_tex(t):
    x, y = t
    return f"{x}{'' if y.startswith('-') else '+'}{y}i"


def _h1706_00521_case_tex(t):
    return "(" + ",".join(map(str, t)) + ")"


def _h1706_00521_fpk():
    """(2.4), the remark before Proposition 3.4, and the d = 0 (mod 4) factor of
    Proposition 3.4 and (3.9), numerically at one tau.
    f_{N,rho} = q^{(N-2rho)^2/(8N)} (q^rho, q^{N-rho}, q^N; q^N)_oo (any rho, by the product);
    Klein forms k_{(a1,a2)} = -q^{B_2(a1)/2-1/12} e^{pi i a2 (a1-1)} (zeta, q/zeta; q)_oo/(q;q)_oo^2."""
    from fractions import Fraction as Fr

    import mpmath as mp
    mp.mp.dps = 40
    tau = mp.mpc("0.1", "0.05")

    def fr(x):
        x = Fr(x)
        return mp.mpf(x.numerator) / x.denominator

    def e(x):
        if isinstance(x, (int, Fr)):
            x = fr(x)
        return mp.exp(2 * mp.pi * 1j * x)

    def poch(x, Q):
        p = mp.mpc(1)
        n = 0
        while True:
            t = x * Q**n
            p *= 1 - t
            n += 1
            if abs(t) < mp.mpf(10) ** -45 and n > 5:
                return p

    def f(N, rho, t):
        Q = e(N * t)
        return e(t * fr(Fr((N - 2 * rho) ** 2, 8 * N))) * poch(e(rho * t), Q) * poch(e((N - rho) * t), Q) * poch(Q, Q)

    def eta(t):
        return e(t / 24) * poch(e(t), e(t))

    def klein(a1, a2, t):
        a1, a2 = Fr(a1), Fr(a2)
        z = e(fr(a1) * t + fr(a2))
        B2 = a1 * a1 - a1 + Fr(1, 6)
        return -e(t * fr(B2 / 2 - Fr(1, 12))) * mp.expjpi(fr(a2 * (a1 - 1))) \
            * poch(z, e(t)) * poch(e(t) / z, e(t)) / poch(e(t), e(t)) ** 2

    # (2.4): f_{N,-rho} / f_{N,rho} and f_{N,rho+N} / f_{N,rho}
    fmod = []
    for N, rho in [(5, 2), (8, 3), (9, 4), (18, 6)]:
        fmod += [f(N, -rho, tau) / f(N, rho, tau), f(N, rho + N, tau) / f(N, rho, tau)]
    fmod_err = max(abs(x + 1) for x in fmod)

    # P_{d,k} (d odd, d not dividing k) and P_{d,k+d}
    def P(a, b, c, d, k, t):
        return 2 * e(Fr(a * b, c * c * d * d)) * eta(2 * t) * f(2 * d * d, 4 * d * k, t) \
            * klein(Fr(-b, c * d * d), Fr(-2 * a, c), 2 * d * d * t) \
            / (eta(t) ** 2 * f(2 * d * d, 2 * d * k, t) * klein(Fr(b, c * d * d) + Fr(k, d), Fr(2 * a, c), 2 * d * d * t)
               * klein(Fr(-b, c * d * d) + Fr(k, d), Fr(-2 * a, c), 2 * d * d * t))

    t2 = mp.mpc("0.1", "0.3")
    pr = []
    for a, b, c, d, k in [(1, 1, 3, 3, 1), (1, 2, 5, 3, 2), (2, 1, 5, 5, 1), (1, 3, 4, 5, 3)]:
        pr.append(P(a, b, c, d, k + d, t2) / P(a, b, c, d, k, t2))
    P_err = max(abs(x + 1) for x in pr)

    # Proposition 3.4, d = 0 (mod 4): the factor against q^{k^2} (-q^{d^2/4+dk}, -q^{d^2/4-dk}, q^{d^2/2}; q^{d^2/2})_oo
    rows = []
    for d in (4, 8, 12):
        t = mp.mpc("0.1", mp.mpf(3) / (d * d))
        Q = e(d * d * t / 2)
        for k in range(d // 2):
            prod = e(k * k * t) * poch(-e(fr(Fr(d * d, 4) + d * k) * t), Q) * poch(-e(fr(Fr(d * d, 4) - d * k) * t), Q) \
                * poch(Q, Q)
            if 4 * k == d:
                fac = 2 * eta(d * d * t) ** 2 / eta(d * d * t / 2)
                zero = abs(f(d * d, d * d // 2 + 2 * d * k, t)) + abs(f(d * d // 2, d * d // 4 + d * k, t))
            else:
                fac = eta(d * d * t / 2) ** 2 * f(d * d, d * d // 2 + 2 * d * k, t) \
                    / (eta(d * d * t) * f(d * d // 2, d * d // 4 + d * k, t))
                zero = None
            rows.append({"d": d, "k": k, "err": mp.nstr(abs(prod - fac) / abs(prod), 5),
                         "zero": None if zero is None else mp.nstr(zero, 5)})
    return {"fmod_err": mp.nstr(fmod_err, 5), "P_err": mp.nstr(P_err, 5), "prop34": rows}


def task_1706_00521() -> dict:
    import mpmath as mp
    DPS = 150
    mp.mp.dps = DPS
    odd, even = _h1706_00521_holparts(mp.mpc(*_H1706_00521_TAU), DPS)
    part2 = []
    for x, y in _H1706_00521_TAU2:
        part2.append({"tau": [x, y], "rows": _h1706_00521_part2(mp.mpc(x, y), 50)})
    return {"dps": DPS, "dps2": 50, "tau": list(_H1706_00521_TAU), "odd": odd, "even": even,
            "part2": part2, "fpk": _h1706_00521_fpk()}


def values_1706_00521(d, V):
    from mpmath import mpf
    P = "p1706_00521."
    odd = d["odd"]
    off = min(mpf(r[1]) for r in odd)
    good = max(mpf(r[2]) for r in odd)
    V[P + "odd.n"] = str(len(odd))
    V[P + "odd.off"] = f"{float(off):.2f}"
    # the summary states no value here (the verification's "0.62 to 1e15" is not the
    # least error of its own run, which has 0.14 at (1,2,5,3))
    V[P + "odd.chk"] = checked(good < mpf("1e-30") and off > mpf("0.1"), "1706.00521 Thm 1.1(1)")
    even = d["even"]
    one = [mpf(r[1]) for r in even]
    good2 = max(mpf(r[2]) for r in even)
    dev = max(abs(x - 1) for x in one)
    V[P + "even.case"] = _h1706_00521_case_tex(even[0][0])
    V[P + "even.off"] = str(int(round(float(one[0]))))
    # stated: the printed rule leaves an error of exactly 1
    V[P + "even.chk"] = checked(dev < mpf("1e-20") and good2 < mpf("1e-20"), "1706.00521 Thm 1.2(1)")
    p2 = d["part2"]
    r0 = p2[0]["rows"][0]
    V[P + "p2.case"] = _h1706_00521_case_tex(r0[0])
    V[P + "p2.tau"] = _h1706_00521_tau_tex(p2[0]["tau"])
    V[P + "p2.diff"] = f"{float(mpf(r0[2])):.2f}"
    worst = max(mpf(r[3]) for t in p2 for r in t["rows"])
    rel = min(mpf(r[2]) / mpf(r[1]) for t in p2 for r in t["rows"])
    # the printed form is off by more than half the size of the left side in every case
    V[P + "p2.chk"] = checked(worst < mpf("1e-30") and rel > mpf("0.5"), "1706.00521 Thm 1.2(2)")
    g = d["fpk"]
    V[P + "fmodchk"] = checked(mpf(g["fmod_err"]) < mpf("1e-30"), "1706.00521: (2.4) with the sign")
    V[P + "pkchk"] = checked(mpf(g["P_err"]) < mpf("1e-25"), "1706.00521: P_{d,k+d} = -P_{d,k}")
    V[P + "p34chk"] = checked(all(mpf(r["err"]) < mpf("1e-30") for r in g["prop34"])
                              and all(mpf(r["zero"]) == 0 for r in g["prop34"] if r["zero"] is not None)
                              and any(r["zero"] is not None for r in g["prop34"]),
                              "1706.00521: Prop 3.4, k = d/4")


# --- 1711.07288: When fourth moments are enough


def task_1711_07288() -> dict:
    import sympy as sp
    p = sp.symbols("p")
    E = p - 4 * p**2 + 6 * p**3 - 3 * p**4
    assert sp.expand(E - (p * (1 - p)**4 + (1 - p) * p**4)) == 0  # E S_1^4 with q = 1 - p
    dE = sp.factor(sp.diff(E, p))
    crit = sorted(sp.solve(sp.diff(E, p), p), key=lambda x: float(x))
    vals = [sp.nsimplify(sp.simplify(E.subs(p, c))) for c in crit]
    printed = sp.Rational(1, 2) + sp.sqrt(2) / 4
    corrected = [sp.Rational(1, 2) - sp.sqrt(3) / 6, sp.Rational(1, 2) + sp.sqrt(3) / 6]
    vmax = max(vals)
    return {
        "deriv": sp.latex(dE).replace("\\left(", "(").replace("\\right)", ")").replace(" ", ""),
        "crit_ok": all(sp.simplify(a - b) == 0 for a, b in zip([crit[0], crit[2]], corrected))
        and sp.simplify(crit[1] - sp.Rational(1, 2)) == 0,
        "max": str(vmax),
        "max_at_corrected": all(sp.simplify(E.subs(p, c) - vmax) == 0 for c in corrected),
        "min_half": str(E.subs(p, sp.Rational(1, 2))),
        "printed_val": str(sp.nsimplify(sp.simplify(E.subs(p, printed)))),
        "printed_crit": sp.simplify(sp.diff(E, p).subs(p, printed)) == 0,
    }


def values_1711_07288(d, V):
    def tf(s):
        x = F(s)
        return f"\\tfrac{{{x.numerator}}}{{{x.denominator}}}" if x.denominator != 1 else str(x)
    V["p1711_07288.deriv"] = d["deriv"]
    V["p1711_07288.max"] = tf(d["max"]) + chk_eq("1711.07288 max", d["max"], "1/12")
    V["p1711_07288.printed"] = tf(d["printed_val"])
    V["p1711_07288.chk"] = checked(d["crit_ok"] and d["max_at_corrected"] and not d["printed_crit"],
                                   "1711.07288: critical points")


# --- 1803.02573: A note on Andrews' partitions with parts separated by parity


def task_1803_02573() -> dict:
    """F^od_ed(q) with (-q^2;q^2)_n against a count of the partitions into distinct parts whose even
    parts (at least one) are all smaller than the odd ones, and the printed (-q^2,q^2)_n read as
    (-q^2;q)_n (q^2;q)_n."""
    from cue_series import QSeries, partitions, qpochhammer_series
    N = 40
    one = QSeries([1], prec=N + 1)

    def qq(e):
        return QSeries([1], e, prec=N + 1)

    def series(printed):
        S = one * 0
        for n in range(0, N // 2):
            if printed:
                fin = qpochhammer_series(2, 1, n=n, c=-1, prec=N + 1) * qpochhammer_series(2, 1, n=n, prec=N + 1)
            else:
                fin = qpochhammer_series(2, 2, n=n, c=-1, prec=N + 1)
            S = S + qq(2 * n + 2) * fin * qpochhammer_series(2 * n + 3, 2, c=-1, prec=N + 1)
        return [int(S[i]) for i in range(N + 1)]

    count = []
    for n in range(N + 1):
        c = 0
        for lam in partitions(n):
            if len(set(lam)) != len(lam):
                continue
            ev = [p for p in lam if p % 2 == 0]
            od = [p for p in lam if p % 2]
            if ev and (not od or max(ev) < min(od)):
                c += 1
        count.append(c)
    return {"N": N, "corrected": series(False) == count, "printed_first": next(
        (i for i, (x, y) in enumerate(zip(series(True), count)) if x != y), None)}


def values_1803_02573(d, V):
    V["p1803_02573.chk"] = checked(d["corrected"] and d["printed_first"] is not None,
                                   "1803.02573: F^od_ed with (-q^2;q^2)_n")


# --- 1805.11319: Asymptotic formulas related to the M2-rank of partitions without repeated odd parts


def _h1805_11319_n2res(c, L):
    """N2(r, c, n) for n <= L, 0 <= r < c, from the Lambert-series form
    R2(z; q) = (-q; q^2)_oo/(q^2; q^2)_oo * (1 + sum_{n>=1} (-1)^n q^{2n^2+n} (1 + q^{2n})
    * sum_{m>=0} q^{2nm} (2 - z - z^{-1}) U_m(z)), U_m = z^{-m} + z^{-m+2} + ... + z^m."""
    from flint import fmpz_poly
    S = [[0] * (L + 1) for _ in range(c)]
    S[0][0] = 1
    n = 1
    while 2 * n * n + n <= L:
        sg = (-1) ** n
        for extra in (0, 2 * n):
            e0 = 2 * n * n + n + extra
            U = [0] * c          # U_m(z) mod z^c - 1, built by U_m = z U_{m-1} + z^{-m}
            m = 0
            while e0 + 2 * n * m <= L:
                U = [U[(r - 1) % c] for r in range(c)] if m else [0] * c
                U[(-m) % c] += 1
                e = e0 + 2 * n * m
                for r in range(c):
                    S[r][e] += sg * (2 * U[r] - U[(r - 1) % c] - U[(r + 1) % c])
                m += 1
        n += 1
    P = [0] * (L + 1)            # (-q; q^2)_oo / (q^2; q^2)_oo
    P[0] = 1
    for j in range(1, L + 1, 2):
        for i in range(L, j - 1, -1):
            P[i] += P[i - j]
    for j in range(2, L + 1, 2):
        for i in range(j, L + 1):
            P[i] += P[i - j]
    Pp = fmpz_poly(P)
    out = []
    for r in range(c):
        co = [int(x) for x in fmpz_poly(S[r]).mul_low(Pp, L + 1).coeffs()]
        out.append(co + [0] * (L + 1 - len(co)))
    return [[out[r][i] for r in range(c)] for i in range(L + 1)]


def _h1805_11319_bruteforce(c, L):
    """N2(r, c, n) for n <= L by enumerating the partitions without repeated odd parts,
    with M2-rank = ceil(largest part / 2) - number of parts."""
    from cue_series import partitions
    out = []
    for n in range(L + 1):
        v = [0] * c
        for lam in partitions(n):
            odd = [p for p in lam if p % 2]
            if len(odd) != len(set(odd)):
                continue
            big = max(lam) if lam else 0
            v[((big + 1) // 2 - len(lam)) % c] += 1
        out.append(v)
    return out


def _h1805_11319_A(res, a, c, n):
    """A(a/c; n) = sum_r N2(r, c, n) zeta_c^{ar}, real by the symmetry r -> -r."""
    import mpmath
    v = res[n]
    assert all(v[r] == v[(-r) % c] for r in range(c))
    with mpmath.workdps(len(str(max(v))) + 40):
        return +mpmath.fsum(v[r] * mpmath.cospi(mpmath.mpf(2 * a * r) / c) for r in range(c))


def _h1805_11319_thm22(a, c, n, fixD):
    """The main terms of Theorem 2.2 for A(a/c; n), with the floor in D_{a,c,k,n} as
    printed (fixD False: floor(2k/c)) or corrected (fixD True: floor(2ka/c))."""
    from fractions import Fraction as Fr
    from math import floor, gcd

    import mpmath as mp
    chis = {}

    def eta(tau):
        return mp.expjpi(tau / 12) * mp.qp(mp.expjpi(2 * tau))

    def chi(h, hb, k):
        # eta((h + i z)/k) = chi * sqrt(i/z) * eta((hb + i/z)/k), at z = 1
        if (h, hb, k) not in chis:
            val = eta((h + 1j) / k) / (mp.sqrt(1j) * eta((hb + 1j) / k))
            ang = mp.arg(val) / (2 * mp.pi) * 24
            r = int(mp.nint(ang))
            assert abs(ang - r) < 1e-10 and abs(abs(val) - 1) < 1e-10
            chis[(h, hb, k)] = mp.expjpi(mp.mpf(2 * r) / 24)
        return chis[(h, hb, k)]

    def ht(h):
        r = h % 4
        return r if r <= 2 else r - 4

    def xi(h, hb, k):
        t = ht(h)
        return (mp.expjpi(mp.mpf(1) / 4) * chi(h, hb, k) ** -3 * (-1) ** ((h - t) // 4)
                * mp.expjpi(mp.mpf(t) / (8 * k) - mp.mpf(hb * (t - h) ** 2) / (16 * k)))

    def inv_neg(h, m):
        return (-pow(h, -1, m)) % m

    def hbar_odd(h, k):
        b = inv_neg(h, k)
        while b % 32:
            b += k
        return b

    s = mp.sin(mp.pi * a / c)
    R = mp.sqrt(8 * n - 1)
    tot = mp.mpc(0)
    for k in range(1, int(mp.floor(mp.sqrt(n))) + 1):
        hs = [h for h in range(k) if gcd(h, k) == 1]
        if k % 4 == 0:
            Fk = Fr(k * a, 2 * c)
            fl = floor(Fk)
            fr = Fk - fl
            hb = {h: inv_neg(h, 4 * k) for h in hs}
            X = {h: ht(h) * xi(h, hb[h], k // 4) for h in hs}

            def Dsum(Ex):
                return mp.fsum(X[h] * mp.expjpi(-mp.mpf(2 * n * h) / k + 4 * mp.mpf(hb[h]) * Ex / k) for h in hs)
            if fr != 0:
                frm = mp.mpf(fr.numerator) / fr.denominator
                rs = [lambda m: 4 * frm**2 - 6 * frm - 8 * m * frm + mp.mpf(1) / 4,
                      lambda m: 4 * frm**2 + 2 * frm - 8 * m * (1 - frm) - mp.mpf(23) / 4,
                      lambda m: 4 * frm**2 - 2 * frm - 8 * m * frm + mp.mpf(1) / 4,
                      lambda m: 4 * frm**2 - 2 * frm - 8 * m * frm - mp.mpf(7) / 4,
                      lambda m: 4 * frm**2 + 6 * frm - 8 * m * (1 - frm) - mp.mpf(39) / 4]
                Es = [lambda m: Fr(-fl * fl) - (2 * m + Fr(3, 2)) * fl,
                      lambda m: Fr(-fl * fl) + (2 * m + Fr(1, 2)) * fl + 2 * m + Fr(3, 2),
                      lambda m: Fr(-fl * fl) - (2 * m + Fr(1, 2)) * fl,
                      lambda m: Fr(-fl * fl) - (2 * m + Fr(1, 2)) * fl + Fr(1, 2),
                      lambda m: Fr(-fl * fl) + (2 * m + Fr(3, 2)) * fl + 2 * m + Fr(5, 2)]
                inner = mp.mpc(0)
                for j in range(5):
                    m = 0
                    while rs[j](m) > 0:
                        Ex = Es[j](m)
                        inner += mp.cosh(mp.pi / k * mp.sqrt(rs[j](m) * (8 * n - 1))) \
                            * Dsum(mp.mpf(Ex.numerator) / Ex.denominator)
                        m += 1
                tot += -8j * s / R * (-1) ** fl / mp.sqrt(k) * inner
                for sg, thr in ((-1, Fr(3, 4)), (1, Fr(1, 4))):
                    if fr > thr:
                        Dpm = mp.fsum(
                            sg * X[h] * mp.expjpi(-mp.mpf(2 * n * h) / k)
                            * mp.expjpi(4 * mp.mpf(hb[h]) / k
                                        * (-fl * fl - fl - sg * ht(h) * (2 * fl + 1) * mp.mpf(h - ht(h)) / 4
                                           - mp.mpf(1) / 4)
                                        - sg * mp.mpf(ht(h) * (2 * fl + 1)) / k) for h in hs)
                        tot += 8j * s / R * (-1) ** fl / mp.sqrt(k) \
                            * mp.cosh(2 * mp.pi * (frm - mp.mpf(thr.numerator) / thr.denominator) * R / k) * Dpm
            else:
                C0 = mp.fsum(ht(h) / mp.sin(mp.pi * a * hb[h] / c) * xi(h, hb[h], k // 4)
                             * mp.expjpi(-mp.mpf(2 * n * h) / k - mp.mpf(hb[h] * k * a * a) / (c * c)) for h in hs)
                tot += -4 * s / R * (-1) ** int(Fk) / mp.sqrt(k) * mp.cosh(mp.pi * R / (2 * k)) * C0
        elif k % 2 == 1:
            G = Fr(2 * k * a, c)
            gl = floor(G)
            gr = G - gl
            hb = {h: hbar_odd(h, k) for h in hs}
            X = {h: xi(4 * h, hb[h] // 4, k) for h in hs}
            csck = 1 / mp.sin(mp.pi * k / 4)
            if gr != 0:
                grm = mp.mpf(gr.numerator) / gr.denominator
                inner = mp.mpc(0)
                m = 0
                while True:
                    r6 = grm**2 / 4 - grm / 4 - m * grm / 2 + mp.mpf(1) / 16
                    if r6 <= 0:
                        break
                    D6 = mp.fsum(mp.cos(mp.pi / 2 * gl * k) * csck * X[h] * mp.expjpi(-mp.mpf(2 * n * h) / k)
                                 * mp.expjpi(mp.mpf(hb[h]) / (4 * k) * (-gl * gl - (2 * m + 1) * gl - mp.mpf(1) / 4))
                                 for h in hs)
                    inner += mp.cosh(mp.pi / k * mp.sqrt(r6 * (8 * n - 1))) * D6
                    m += 1
                m = 0
                while True:
                    r7 = grm**2 / 4 + grm / 4 - m * (1 - grm) / 2 - mp.mpf(7) / 16
                    if r7 <= 0:
                        break
                    D7 = mp.fsum(mp.mpc(0, 1) ** (1 + k) * mp.sin(mp.pi / 2 * gl * k) * csck * X[h]
                                 * mp.expjpi(-mp.mpf(2 * n * h) / k)
                                 * mp.expjpi(mp.mpf(hb[h]) / (4 * k)
                                             * (-gl * gl + (2 * m + 1) * gl + mp.mpf(7) / 4 + 2 * m))
                                 for h in hs)
                    inner += mp.cosh(mp.pi / k * mp.sqrt(r7 * (8 * n - 1))) * D7
                    m += 1
                tot += -4 * s / R * (-1) ** gl / mp.sqrt(k) * inner
                if gr > Fr(1, 2):
                    fD = gl if fixD else floor(Fr(2 * k, c))
                    D = mp.fsum(mp.sin(mp.pi * (2 * gl + 1) * k / 4) * X[h]
                                * mp.expjpi(-mp.mpf(2 * n * h) / k
                                            + mp.mpf(hb[h]) / (4 * k) * (-gl * gl - fD - mp.mpf(1) / 4))
                                for h in hs)
                    tot += 8 * s / R * (-1) ** gl / mp.sqrt(k) * mp.cosh(mp.pi * (grm - mp.mpf(1) / 2) * R / (2 * k)) * D
            else:
                C1 = mp.fsum(mp.cos(mp.pi * a * (1 + h * hb[h]) / c)
                             / (mp.sin(mp.pi * k / 4) * mp.sin(mp.pi * a * hb[h] / (2 * c))) * X[h]
                             * mp.expjpi(-mp.mpf(2 * n * h) / k - mp.mpf(k * a * a * hb[h]) / (c * c)
                                         - mp.mpf(hb[h]) / (16 * k)) for h in hs)
                tot += 2j * s / R * (-1) ** int(G) / mp.sqrt(k) * mp.cosh(mp.pi * R / (4 * k)) * C1
    return tot


def task_1805_11319() -> dict:
    import mpmath
    import sympy as sp
    L = 4000
    res = {c: _h1805_11319_n2res(c, L) for c in (4, 5, 6, 7, 8, 9, 10)}
    bf = {c: _h1805_11319_bruteforce(c, 20) for c in (4, 7, 10)}
    lambert_ok = all(res[c][:21] == bf[c] for c in bf)
    # Theorem 2.2: errors of the printed and the corrected formula
    mpmath.mp.dps = 50
    thm = []
    for a, c, n in ((3, 10, 2000), (3, 10, 500), (2, 7, 500), (3, 8, 2000), (1, 10, 2000)):
        ex = _h1805_11319_A(res[c], a, c, n)
        p = _h1805_11319_thm22(a, c, n, False)
        f = _h1805_11319_thm22(a, c, n, True)
        thm.append({"a": a, "c": c, "n": n, "exact": mpmath.nstr(ex, 15),
                    "err_printed": mpmath.nstr(mpmath.re(ex - p), 15),
                    "err_fixed": mpmath.nstr(mpmath.re(ex - f), 15),
                    "imag": mpmath.nstr(max(abs(mpmath.im(p)), abs(mpmath.im(f))), 5)})
    # Section 7: the list of inequalities after Table 3 (a < b < ... as N2(a) < N2(b))
    lists = [(5, 0, [1, 2, 0]), (5, 1, [1, 0]), (5, 2, [2, 1, 0]), (5, 3, [0, 1]), (5, 4, [2, 0, 1]),
             (7, None, [3, 2, 1, 0]), (8, None, [4, 0]), (8, None, [3, 1]), (9, None, [3, 0]),
             (9, None, [4, 2, 1])]
    thresholds = []
    for c, j, chain in lists:
        R = res[c]
        top = (L - j) // c if j is not None else L
        for x, y in zip(chain, chain[1:]):
            def idx(n):
                return c * n + j if j is not None else n
            fails = [n for n in range(top + 1) if not R[idx(n)][x] < R[idx(n)][y]]
            thresholds.append({"c": c, "j": j, "x": x, "y": y, "fails": fails[-3:],
                               "from": (max(fails) + 1) if fails else 0})
    worst = max(thresholds, key=lambda t: t["from"])
    # rows 8n+j of Table 3: A(1/4; N) = N2(0,4,N) - N2(2,4,N), against the asymptotic
    sgn = {1: 1, 2: 1, 3: -1, 4: 1, 5: -1, 6: -1, 7: 1}
    ang = {1: 5, 2: 7, 3: 3, 4: 1, 5: 5, 6: 7, 7: 3}
    nr = (L - 7) // 8
    rows = {}
    for j in range(1, 8):
        N = 8 * nr + j
        A = sgn[j] * (res[4][N][0] - res[4][N][2])
        num = 4 * mpmath.sin(ang[j] * mpmath.pi / 16) * mpmath.cosh(mpmath.pi * mpmath.sqrt(8 * N - 1) / 16)
        rows[j] = {"corrected": mpmath.nstr(A / (num / mpmath.sqrt(8 * N - 1)), 15),
                   "printed": mpmath.nstr(A / (num / mpmath.sqrt(8 * (nr + j) - 1)), 15)}
    # the last row: X - Y as a combination of A(1/10) and A(3/10), exactly in Q(zeta_10);
    # N[r] = N2(r,10,n) with N[r] = N[10-r]
    Ns = sp.symbols("N0:6")

    def Asym(a):
        z = sp.exp(2 * sp.pi * sp.I * a / 10)
        return sum(Ns[min(r, 10 - r)] * z**r for r in range(10))
    g = 2 * sp.cos(2 * sp.pi / 5)
    target = Ns[0] + Ns[3] - Ns[2] - Ns[5]
    combo = (5 + sp.sqrt(5)) / 10 * ((1 - g) * Asym(1) + Asym(3))
    diff = sp.expand(combo - target)
    ident = all(sp.nsimplify(sp.simplify(diff.coeff(x))) == 0 for x in Ns)
    printed_combo = sp.expand((1 - g / 2) * Asym(1) - Asym(3))
    printed_ident = all(sp.simplify(sp.expand(printed_combo - target).coeff(x)) == 0 for x in Ns)
    mx = mpmath.mpf(0)
    gf = 2 * mpmath.cos(2 * mpmath.pi / 5)
    lastbad, lastrat = [], None
    for n in range(L + 1):
        v = res[10][n]
        T = v[0] + v[3] - v[2] - v[5]
        E = (5 + mpmath.sqrt(5)) / 10 * ((1 - gf) * _h1805_11319_A(res[10], 1, 10, n) + _h1805_11319_A(res[10], 3, 10, n))
        mx = max(mx, abs(E - T) / max(1, abs(T)))
        if T <= 0:
            lastbad.append(n)
    X = mpmath.sqrt(8 * L - 1)
    asym_printed = (1 - gf / 2) * mpmath.sqrt(2) * (mpmath.sqrt(5) - 1) * mpmath.cosh(3 * mpmath.pi * X / 20) / X
    v = res[10][L]
    lastrat = (v[0] + v[3] - v[2] - v[5]) / asym_printed
    out = {"L": L, "lambert_ok": lambert_ok, "thm": thm, "thresholds": thresholds, "worst": worst,
            "n2_7_39": res[7][39][:2], "fail_7": next(t["fails"][-2:] for t in thresholds
                                                     if (t["c"], t["x"], t["y"]) == (7, 1, 0)),
            "nr": nr, "rows": rows, "ident": ident, "printed_ident": printed_ident,
            "ident_num": mpmath.nstr(mx, 5), "lastbad": lastbad, "lastrat": mpmath.nstr(lastrat, 15)}
    out.update(_h1805_11319_extra(res, L))
    return out


# the values printed in the paper that the new checks compare with (Tables 1 and 2)
STATED_1805_11319 = {
    "n2_7_39": [630, 630],            # N2(0,7,39) = N2(1,7,39)
    "fail_7": [35, 39],               # N2(1,7,n) < N2(0,7,n) fails at n = 35, 39
    "err_3_10_2000": "-7.7e6",        # printed formula's error at A(3/10; 2000)
    "fix_3_10_2000": "-0.58",         # and the corrected one's (from a 40-digit exact value)
    "ratio_printed": "0.354",         # rows 8n+j: exact / printed asymptotic
    "last_ratio": "0.4",              # last row: true difference / printed asymptotic
    # Table 1, the column "Ratio for Theorem 2.1" (ell, n): ratio - 1 (None: printed as a number)
    "table1": {(1, 10): "1.057143", (1, 100): "2.5e-8", (1, 1000): "1.3e-28",
               (2, 10): "1.172507", (2, 100): "7.0e-7", (2, 1000): "2.5e-25",
               (3, 10): "1.389405", (3, 100): "1.000007", (3, 1000): "2.0e-24"},
    # Table 2: (exact N2_{2 ell}(n), the estimate of Theorem 2.1)
    "table2": {(1, 10): (70, 74), (1, 100): (447153528, 447153539),
               (1, 1000): (362167772560345987220442602052, 362167772560345987220442602098),
               (2, 10): (742, 870), (2, 100): (101241563496, 101241634569),
               (2, 1000): (952322772130308063286982695330572, 952322772130308063286982719167207),
               (3, 10): (9910, 13769), (3, 100): (44527325322888, 44527640083065),
               (3, 1000): (5403854807373412384336767926688986652, 5403854807373412384336778811025822044)},
    "alpha_k1000": "0.08",            # |A_2k| / sqrt(k(4n - 1/6)) at n = 100, k = 1000 (report)
}


def _h1805_11319_moments(L, ell):
    """N2_{2 ell}(n) for n <= L, exactly, from the Lambert-series form of R2(z; q): the
    2ell-th moment of (2 - z - z^{-1}) U_m(z) is sum_j (2 j^{2l} - (j+1)^{2l} - (j-1)^{2l})."""
    from flint import fmpz_poly
    S = [0] * (L + 1)
    n = 1
    while 2 * n * n + n <= L:
        for extra in (0, 2 * n):
            e0 = 2 * n * n + n + extra
            m = 0
            while e0 + 2 * n * m <= L:
                S[e0 + 2 * n * m] += (-1) ** n * sum(2 * j ** (2 * ell) - (j + 1) ** (2 * ell) - (j - 1) ** (2 * ell)
                                                     for j in range(-m, m + 1, 2))
                m += 1
        n += 1
    P = [0] * (L + 1)
    P[0] = 1
    for j in range(1, L + 1, 2):
        for i in range(L, j - 1, -1):
            P[i] += P[i - j]
    for j in range(2, L + 1, 2):
        for i in range(j, L + 1):
            P[i] += P[i - j]
    co = [int(x) for x in fmpz_poly(S).mul_low(fmpz_poly(P), L + 1).coeffs()]
    return co + [0] * (L + 1 - len(co))


def _h1805_11319_moments_bf(L, ell):
    """The same moments by enumerating the partitions without repeated odd parts."""
    from cue_series import partitions
    out = []
    for n in range(L + 1):
        s = 0
        for lam in partitions(n):
            odd = [p for p in lam if p % 2]
            if len(odd) == len(set(odd)):
                s += (((max(lam) if lam else 0) + 1) // 2 - len(lam)) ** (2 * ell)
        out.append(s)
    return out


def _h1805_11319_eta(t):
    import mpmath as mp
    return mp.expjpi(t / 12) * mp.qp(mp.expjpi(2 * t))


def _h1805_11319_ht(h):
    """h~: the residue of h mod 4 in {-1, 0, 1, 2}."""
    r = h % 4
    return r if r <= 2 else r - 4


def _h1805_11319_chi(h, hb, k, z):
    """chi(h, [-h]_k, k): eta((h + iz)/k) = chi sqrt(i/z) eta(([-h]_k + i/z)/k), a 24th root of unity."""
    import mpmath as mp
    eta = _h1805_11319_eta
    val = eta((h + 1j * z) / k) / (mp.sqrt(1j / z) * eta((hb + 1j / z) / k))
    ang = mp.arg(val) / (2 * mp.pi) * 24
    r = int(mp.nint(ang))
    assert abs(ang - r) < 1e-10 and abs(abs(val) - 1) < 1e-10
    return mp.expjpi(mp.mpf(2 * r) / 24)


def _h1805_11319_xi(h, hb, k):
    """xi(h, [-h]_k, k) as defined in Section 2."""
    import mpmath as mp
    t = _h1805_11319_ht(h)
    return (mp.expjpi(mp.mpf(1) / 4) * _h1805_11319_chi(h, hb, k, 1) ** -3 * (-1) ** ((h - t) // 4)
            * mp.expjpi(mp.mpf(t) / (8 * k) - mp.mpf(hb * (t - h) ** 2) / (16 * k)))


def _h1805_11319_thm21(ell, n):
    """The sums of Theorem 2.1 for N2_{2 ell}(n) (without E_ell(n))."""
    from math import factorial, gcd, isqrt

    import mpmath as mp
    xi = _h1805_11319_xi

    def kappa(a, b, c):
        return ((-1) ** (a + c) * factorial(2 * (a + b + c)) * mp.bernpoly(2 * c, mp.mpf(1) / 2)
                / (factorial(a) * factorial(2 * b + 1) * factorial(2 * c) * mp.pi ** a * 4 ** (a + b)))

    def hbar_odd(h, k):
        b = (-pow(h, -1, k)) % k if k > 1 else 0
        while b % 32:
            b += k
        return b
    R = mp.sqrt(8 * n - 1)
    tot = mp.mpc(0)
    for k in range(1, isqrt(n) + 1):
        hs = [h for h in range(k) if gcd(h, k) == 1]
        if k % 4 == 0:
            A = -1j * mp.fsum(_h1805_11319_ht(h) * mp.expjpi(-mp.mpf(2 * h * n) / k)
                              * xi(h, (-pow(h, -1, 4 * k)) % (4 * k), k // 4) for h in hs)
            w, s = k, mp.pi * R / (2 * k)
            tot += 2 * mp.pi * A / k * mp.fsum(
                w ** a * R ** (mp.mpf(2 * a + 4 * c - 3) / 2) * kappa(a, ell - a - c, c)
                * mp.besseli(a + 2 * c - mp.mpf(3) / 2, s) for a in range(ell + 1) for c in range(ell + 1 - a))
        elif k % 2:
            A = -mp.fsum(mp.expjpi(-mp.mpf(2 * h * n) / k - mp.mpf(hbar_odd(h, k)) / (16 * k))
                         * xi(4 * h, hbar_odd(h, k) // 4, k) for h in hs) / mp.sin(mp.pi * k / 4)
            w, s = 2 * k, mp.pi * R / (4 * k)
            tot += mp.pi / mp.sqrt(2) * A / k * mp.fsum(
                w ** a * R ** (mp.mpf(2 * a + 4 * c - 3) / 2) * kappa(a, ell - a - c, c)
                * mp.besseli(a + 2 * c - mp.mpf(3) / 2, s) for a in range(ell + 1) for c in range(ell + 1 - a))
    return tot


def _h1805_11319_mu(u, v, tau):
    """Zwegers' mu(u, v; tau) from its series, with theta as in Section 3."""
    import mpmath as mp
    q, x = mp.expjpi(2 * tau), mp.expjpi(2 * v)
    th = -1j * mp.expjpi(tau / 4) * mp.expjpi(-v) * mp.qp(x, q) * mp.qp(q / x, q) * mp.qp(q, q)
    s = mp.fsum((-1) ** n * q ** (mp.mpf(n * (n + 1)) / 2) * mp.expjpi(2 * n * v) / (1 - mp.expjpi(2 * u) * q ** n)
                for n in range(-200, 201))
    return mp.expjpi(u) / th * s


def _h1805_11319_prop33(h, k, sg, u, z):
    """Proposition 3.3 at (h, k), sign sg (+1 for the upper signs), u, z. Returns
    |LHS|, |LHS - (mu term + H sum)|, |extra terms as printed|, |extra terms with i/(2 sqrt k)|,
    all with the common prefactor."""
    import mpmath as mp
    i = mp.mpc(0, 1)
    hb = (-pow(h, -1, k)) % k if k > 1 else 0
    while k % 2 and hb % 32:           # for odd k, 32 | [-h]_k
        hb += k
    t = _h1805_11319_ht(h)
    xi = (mp.expjpi(mp.mpf(1) / 4) * _h1805_11319_chi(h, hb, k, z) ** -3 * (-1) ** ((h - t) // 4)
          * mp.expjpi(mp.mpf(t) / (8 * k) - mp.mpf(hb * (t - h) ** 2) / (16 * k)))

    def xil(ell, s):
        return (-1) ** (ell + 1) * mp.expjpi(-mp.mpf(h * (2 * ell + 1) ** 2) / (4 * k)
                                             + s * mp.mpf((t - h) * (2 * ell + 1)) / (4 * k) + mp.mpf(t) / (8 * k))

    def alpha(ell, s):
        return (-ell + mp.mpf(k - 1) / 2 + s * mp.mpf(1) / 4) / k

    def H(x, tt):
        return mp.quad(lambda y: mp.exp(mp.pi * i * tt * y ** 2 - 2 * mp.pi * y * x) / mp.cosh(mp.pi * y),
                       [-mp.inf, -4, 0, 4, mp.inf])
    tau = (h + i * z) / k
    lhs = _h1805_11319_mu(u, sg * tau / 4, tau)
    pref = mp.exp(-mp.pi * z / (16 * k) + mp.pi * (t - sg * 4 * k * u) ** 2 / (16 * k * z)
                  - sg * mp.pi * i * u / 2) / mp.sqrt(z)
    m1 = xi * _h1805_11319_mu(i * u / z, sg * t * (hb + i / z) / (4 * k) - sg * mp.mpf(1 + h * hb) / (4 * k),
                              (hb + i / z) / k)
    m2 = i / (2 * mp.sqrt(k)) * mp.fsum(xil(ell, -sg) * H(i * u / z - sg * i * t / (4 * k * z) + alpha(ell, sg),
                                                         i / (k * z)) for ell in range(k))
    com = mp.exp(-mp.pi / (4 * k * z) + sg * mp.pi * u / z)
    e1 = i / 2 * xi * com * mp.expjpi(mp.mpf(t * hb - h * hb - hb - 1) / (4 * k))
    S = com * mp.fsum(xil(ell, -sg) * mp.expjpi(-sg * alpha(ell, sg)) for ell in range(k))
    return [abs(lhs), abs(lhs - pref * (m1 + m2)), abs(pref * (e1 - i / mp.sqrt(2 * k) * S)),
            abs(pref * (e1 - i / (2 * mp.sqrt(k)) * S))]


def _h1805_11319_prop55(u1, u2, tau, sgn):
    """Proposition 5.5, case u_1 > 0, with mu(u_1 tau + u_2, sgn tau/4; tau): returns
    |LHS - main terms| and the stated bound for |E|."""
    import mpmath as mp
    q = mp.expjpi(2 * tau)
    a = abs(q)
    lhs = q ** (-(u1 + mp.mpf(1) / 4) ** 2 / 2) * _h1805_11319_mu(u1 * tau + u2, sgn * tau / 4, tau)
    M3 = int(mp.ceil((16 * u1 ** 2 - 40 * u1 + 1) / (32 * u1)))
    M4 = int(mp.ceil((16 * u1 ** 2 - 40 * u1 - 7) / (32 * u1)))
    M5 = int(mp.ceil((16 * u1 ** 2 + 56 * u1 - 71) / (32 * (1 - u1))))
    main = (-1j * mp.fsum(mp.expjpi(u2 * (2 * m + 1)) * q ** (-u1 ** 2 / 2 + u1 / 4 - mp.mpf(1) / 32 + m * u1)
                          for m in range(M3 + 1))
            - 1j * mp.fsum(mp.expjpi(u2 * (2 * m + 1)) * q ** (-u1 ** 2 / 2 + u1 / 4 + mp.mpf(7) / 32 + m * u1)
                           for m in range(M4 + 1))
            - 1j * mp.fsum(mp.expjpi(-u2 * (2 * m + 1)) * q ** (-u1 ** 2 / 2 - 3 * u1 / 4 + mp.mpf(39) / 32
                                                                 + m * (1 - u1)) for m in range(M5 + 1)))
    r = a ** (mp.mpf(1) / 4)
    bound = (2 / (1 - a ** u1) + 1 / (1 - a ** (1 - u1))
             + a ** (mp.mpf(7) / 32) / (1 - 2 * r) * (1 / (1 - a ** u1) + 1 / (1 - a ** (1 - u1)))
             + a ** (mp.mpf(15) / 32) * (1 + a ** (mp.mpf(7) / 4)) / ((1 - 2 * r) * (1 - a) ** 2))
    return abs(lhs - main), bound


def _h1805_11319_Ak(k, n):
    """A_k(n) = sum_{h mod k, (h,k)=1} omega_{h,k} e^{-2 pi i n h/k}, omega_{h,k} = e^{pi i s(h,k)},
    with the Dedekind sum s(h,k) by reciprocity."""
    from fractions import Fraction as Fr
    from math import gcd

    import mpmath as mp

    def ded(h, m):
        h %= m
        s, sg = Fr(0), 1
        while h:
            s += sg * (Fr(h * h + m * m + 1, 12 * h * m) - Fr(1, 4))
            h, m = m % h, h
            sg = -sg
        return mp.mpf(s.numerator) / s.denominator
    return mp.fsum(mp.expjpi(ded(h, k) - mp.mpf(2 * n * h) / k) for h in range(k) if gcd(h, k) == 1)


def _h1805_11319_cyc(c):
    """x^j mod Phi_c(x) for 0 <= j < c, as integer coefficient lists of length phi(c)."""
    import sympy as sp
    x = sp.symbols("x")
    phi = sp.cyclotomic_poly(c, x)
    d = int(sp.degree(phi, x))
    out = []
    for j in range(c):
        r = sp.Poly(sp.rem(x ** j, phi, x), x).all_coeffs()[::-1]
        out.append([int(v) for v in r] + [0] * (d - len(r)))
    return out


def _h1805_11319_r2ident(res, c, terms, L):
    """The first n <= L at which sum_r N2(r,c,n) zeta_c^{ar} differs from
    sum (coefficient polynomial in zeta_c^a) * (linear form in the N2(r,c,n)) for some a
    coprime to c, exactly in Z[zeta_c]; terms = [(exponents with signs, {r: sign})]."""
    from math import gcd
    red = _h1805_11319_cyc(c)
    d = len(red[0])
    for n in range(L + 1):
        N = res[n]
        for a in range(1, c):
            if gcd(a, c) != 1:
                continue
            lhs = [0] * d
            for r in range(c):
                for i, v in enumerate(red[(a * r) % c]):
                    lhs[i] += N[r] * v
            rhs = [0] * d
            for coef, form in terms:
                val = sum(s * N[r] for r, s in form.items())
                for e, s in coef:
                    for i, v in enumerate(red[(a * e) % c]):
                        rhs[i] += s * val * v
            if lhs != rhs:
                return n
    return None


def _h1805_11319_extra(res, L):
    """The checks of the entries added in December 2026."""
    from math import gcd

    import flint
    import mpmath as mp
    out = {}
    with mp.workdps(30):
        # Hardy-Ramanujan: p(n) against e^{pi sqrt(2n/3)}/(4n) and /(4n sqrt 3)
        hr = {}
        for n in (1000, 10 ** 6):
            p = mp.mpf(int(flint.fmpz(n).partitions_p()))
            main = mp.exp(mp.pi * mp.sqrt(mp.mpf(2 * n) / 3)) / (4 * n)
            hr[n] = [mp.nstr(p / main, 10), mp.nstr(p / (main / mp.sqrt(3)), 10)]
        out["hr"] = hr
        # Rademacher's formula at n = 100, k <= 29, with sinh and with sin
        n0, K0 = 100, 29
        rad = {}
        for name, f in (("sinh", mp.sinh), ("sin", mp.sin)):
            tot = mp.mpc(0)
            for k in range(1, K0 + 1):
                def g(x, k=k, f=f):
                    y = x - mp.mpf(1) / 24
                    return f(mp.pi / k * mp.sqrt(mp.mpf(2) / 3 * y)) / mp.sqrt(y)
                tot += _h1805_11319_Ak(k, n0) * mp.sqrt(k) * mp.diff(g, n0)
            rad[name] = mp.nstr(mp.re(tot) / (mp.sqrt(2) * mp.pi), 15)
        out["rad"] = {"n": n0, "K": K0, "p": int(flint.fmpz(n0).partitions_p()), **rad}
        # alpha(n): the coefficients of R(-1; q) = sum q^{n^2}/(-q; q)_n^2
        from cue_series import QSeries
        La = 120
        S = QSeries([1], prec=La + 1)
        D = QSeries([1], prec=La + 1)
        m = 1
        while m * m <= La:
            D = D * QSeries([1] + [0] * (m - 1) + [1], prec=La + 1) ** 2
            S = S + QSeries([0] * (m * m) + [1], prec=La + 1) * D.inverse()
            m += 1
        alpha = [int(S[i]) for i in range(La + 1)]

        def term(n, k, two_sinh):
            mm = n - k * (1 + (-1) ** k) // 4
            x = mp.pi / k * mp.sqrt(mp.mpf(n) / 6 - mp.mpf(1) / 144)
            return ((-1) ** ((k + 1) // 2) * _h1805_11319_Ak(2 * k, mm) * (2 * mp.sinh(x) if two_sinh else mp.exp(x))
                    / mp.sqrt(k * (4 * n - mp.mpf(1) / 6)))
        al = {"K": 150, "rows": []}
        for n in (50, 100):
            al["rows"].append([n, alpha[n], mp.nstr(mp.re(mp.fsum(term(n, k, True) for k in range(1, 151))), 12)])
        # the printed (exp) series: its terms do not tend to 0
        al["big"] = [[k, mp.nstr(abs(term(100, k, False)), 5), mp.nstr(abs(term(100, k, True)), 5)]
                     for k in (1000, 1009, 2048)]
        out["alpha"] = al
        # Proposition 3.3 at h = 2 (mod 4) (and two h not 2 (mod 4) as a control)
        u, z = mp.mpf("0.137"), mp.mpf("1.3")
        p33 = []
        for k in (1, 3, 5, 7):
            for h in list(range(2, 4 * k, 4)) + ([1, 3] if k in (3, 5) else []):
                if gcd(h, k) == 1:
                    for sg in (1, -1):
                        p33.append([h, k, sg] + [mp.nstr(v, 5) for v in _h1805_11319_prop33(h, k, sg, u, z)])
        out["p33"] = p33
        # the two extra terms alone (without the common factor), for every h = 2 (mod 4) with
        # 0 < h < 4k and odd k <= 25
        out["p33scalar"] = _h1805_11319_p33scalar(25)
        # Proposition 5.5, case u_1 > 0: the stated bound with -tau/4 and with tau/4
        p55 = {"pts": 0, "ok_minus": True, "viol_plus": []}
        for u1 in ("0.05", "0.3", "0.6", "0.8", "0.9", "0.95"):
            for u2 in ("0.2", "0.45"):
                for tau in ((0, "0.5"), ("0.25", 1), (0, 2), ("0.4", 3)):
                    tt = mp.mpc(mp.mpf(tau[0]), mp.mpf(tau[1]))
                    dm, bm = _h1805_11319_prop55(mp.mpf(u1), mp.mpf(u2), tt, -1)
                    dp, bp = _h1805_11319_prop55(mp.mpf(u1), mp.mpf(u2), tt, 1)
                    p55["pts"] += 1
                    p55["ok_minus"] = p55["ok_minus"] and dm <= bm
                    if dp > bp:
                        p55["viol_plus"].append([u1, u2, str(tau), mp.nstr(dp, 4), mp.nstr(bp, 4)])
        out["p55"] = p55
    # Table 1: Theorem 2.1 against the exact moments
    t1 = {}
    mom = {ell: _h1805_11319_moments(1000, ell) for ell in (1, 2, 3)}
    bf = {ell: _h1805_11319_moments_bf(14, ell) for ell in (1, 2, 3)}
    with mp.workdps(60):
        for ell in (1, 2, 3):
            for n in (10, 100, 1000):
                est = _h1805_11319_thm21(ell, n)
                ri, ii = int(mp.nint(mp.re(est))), int(mp.nint(mp.im(est)))
                t1[f"{ell},{n}"] = {"exact": mom[ell][n], "est": ri, "im": ii,
                                    "ratio": mp.nstr(mp.mpf(ri) / mom[ell][n], 20),
                                    "ratio_m1": mp.nstr(mp.mpf(ri) / mom[ell][n] - 1, 5)}
    out["t1"] = t1
    out["mom_bf"] = all(bf[ell] == mom[ell][:15] for ell in bf)
    # Section 2: the choice of [-h]_k for k = 0 (mod 4): every b = [-h]_{4k} (h b = -1 mod 4k),
    # 0 <= b < 32k, k <= 200; the printed (1 + b)/(2k) = 0 (mod 4) and the corrected (1 + h b)/k = 0 (mod 4)
    hb_bad, hb_fixed_ok, hb_cases = [], True, 0
    for k in range(4, 201, 4):
        for h in range(k):
            if gcd(h, k) != 1:
                continue
            for b in range(32 * k):
                if (h * b + 1) % (4 * k):
                    continue
                hb_cases += 1
                if (1 + b) % (2 * k) or ((1 + b) // (2 * k)) % 4:
                    hb_bad.append([k, h, b])
                hb_fixed_ok = hb_fixed_ok and (1 + h * b) % k == 0 and ((1 + h * b) // k) % 4 == 0
    out["hb"] = {"first_bad": hb_bad[0] if hb_bad else None, "nbad": len(hb_bad), "cases": hb_cases,
                 "fixed_ok": hb_fixed_ok}
    # Section 7: Mao's inequality for c = 6 as printed (N2(2,6) twice) and corrected
    r6 = res[6]
    out["mao_printed_fail"] = [n for n in range(L + 1) if n % 3 != 2 and not r6[n][0] + r6[n][1] > 2 * r6[n][2]][:5]
    out["mao_printed_nfail"] = sum(1 for n in range(L + 1) if n % 3 != 2 and not r6[n][0] + r6[n][1] > 2 * r6[n][2])
    out["mao_fixed_fail"] = [n for n in range(L + 1) if not r6[n][0] + r6[n][1] > r6[n][2] + r6[n][3]]
    out["mao_vals"] = r6[out["mao_printed_fail"][0]][:4] if out["mao_printed_fail"] else None
    # Section 7: the R2(zeta_5^a) and R2(zeta_9^a) identities, as printed and corrected
    five = [([(0, 1)], {0: 1, 1: -1}), ([(2, 1), (3, 1)], {0: 1, 1: -1})]
    five_c = [([(0, 1)], {0: 1, 1: -1}), ([(2, 1), (3, 1)], {2: 1, 1: -1})]
    nine = [([(0, 1)], {0: 1, 3: -1}), ([(1, 1), (2, -1), (5, -1)], {1: 1, 2: -1}), ([(4, 1)], {4: 1, 2: -1})]
    nine_c = nine[:2] + [([(4, 1), (5, 1)], {4: 1, 2: -1})]
    out["r2"] = {"5": _h1805_11319_r2ident(res[5], 5, five, L), "5c": _h1805_11319_r2ident(res[5], 5, five_c, L),
                 "9": _h1805_11319_r2ident(res[9], 9, nine, L), "9c": _h1805_11319_r2ident(res[9], 9, nine_c, L)}
    return out


def _h1805_11319_p33scalar(K):
    """For odd k <= K and h = 2 (mod 4), 0 < h < 4k, both signs: the last two terms of
    Proposition 3.3 without their common factor exp(-pi/(4kz) +- pi u/z), i.e.
    (i/2) xi e^{pi i(h~[-h] - h[-h] - [-h] - 1)/(4k)} - c sum_l xi_l e^{-+ pi i alpha_l},
    with c = i/sqrt(2k) (printed) and c = i/(2 sqrt k). Returns the largest corrected and the
    smallest printed absolute value, and the number of cases."""
    from math import gcd

    import mpmath as mp
    i = mp.mpc(0, 1)
    worst, best, cases = mp.mpf(0), mp.inf, 0
    for k in range(1, K + 1, 2):
        for h in range(2, 4 * k, 4):
            if gcd(h, k) != 1:
                continue
            hb = (-pow(h, -1, k)) % k if k > 1 else 0
            while hb % 32:
                hb += k
            t = _h1805_11319_ht(h)
            xi = (mp.expjpi(mp.mpf(1) / 4) * _h1805_11319_chi(h, hb, k, 1) ** -3 * (-1) ** ((h - t) // 4)
                  * mp.expjpi(mp.mpf(t) / (8 * k) - mp.mpf(hb * (t - h) ** 2) / (16 * k)))
            e1 = i / 2 * xi * mp.expjpi(mp.mpf(t * hb - h * hb - hb - 1) / (4 * k))
            for sg in (1, -1):
                S = mp.fsum((-1) ** (ell + 1) * mp.expjpi(-mp.mpf(h * (2 * ell + 1) ** 2) / (4 * k)
                                                          - sg * mp.mpf((t - h) * (2 * ell + 1)) / (4 * k)
                                                          + mp.mpf(t) / (8 * k))
                            * mp.expjpi(-sg * (-ell + mp.mpf(k - 1) / 2 + sg * mp.mpf(1) / 4) / k)
                            for ell in range(k))
                worst = max(worst, abs(e1 - i / (2 * mp.sqrt(k)) * S))
                best = min(best, abs(e1 - i / mp.sqrt(2 * k) * S))
                cases += 1
    return {"K": K, "worst_fixed": mp.nstr(worst, 5), "best_printed": mp.nstr(best, 5), "cases": cases}


def values_1805_11319(d, V):
    import mpmath
    S = STATED_1805_11319
    P = "p1805_11319."
    t = d["thm"][0]
    assert (t["a"], t["c"], t["n"]) == (3, 10, 2000)
    ep, ef = mpmath.mpf(t["err_printed"]), mpmath.mpf(t["err_fixed"])
    V[P + "a"], V[P + "c"], V[P + "n"] = str(t["a"]), str(t["c"]), str(t["n"])
    V[P + "errp"] = sci(ep, 2) + checked(abs(ep / mpmath.mpf(S["err_3_10_2000"]) - 1) < 0.01,
                                         f"1805.11319 Thm 2.2 printed error: stated {S['err_3_10_2000']}, "
                                         f"computed {mpmath.nstr(ep, 3)}")
    V[P + "errf"] = mpmath.nstr(ef, 2)
    # the stated -0.58 came from an exact value computed to 40 digits only (about 0.03 off)
    V[P + "errf"] += checked(abs(ef - mpmath.mpf(S["fix_3_10_2000"])) < 0.03,
                             f"1805.11319 Thm 2.2 corrected error: stated {S['fix_3_10_2000']}, "
                             f"computed {mpmath.nstr(ef, 3)}")
    # the corrected errors are O(sqrt(n)); the printed ones are larger, and grow
    # exponentially for 3/10 (n = 500 -> 2000); for a = 1 the two forms agree
    e310 = {x["n"]: abs(mpmath.mpf(x["err_printed"])) for x in d["thm"] if (x["a"], x["c"]) == (3, 10)}
    ok = d["lambert_ok"] and all(abs(mpmath.mpf(x["err_fixed"])) < mpmath.sqrt(x["n"]) for x in d["thm"]) \
        and all(abs(mpmath.mpf(x["err_printed"])) > 100 * abs(mpmath.mpf(x["err_fixed"]))
                for x in d["thm"] if x["a"] != 1) \
        and all(x["err_printed"] == x["err_fixed"] for x in d["thm"] if x["a"] == 1) \
        and e310[2000] > 1000 * e310[500]
    V[P + "chk1"] = checked(ok, "1805.11319: Theorem 2.2 numerics")
    # the threshold n >= 36
    w = d["worst"]
    V[P + "thr"] = str(w["from"])
    V[P + "thrc"] = str(w["c"])
    V[P + "thrx"], V[P + "thry"] = str(w["x"]), str(w["y"])
    V[P + "thrn"] = str(w["from"] - 1)
    V[P + "thrv"] = str(d["n2_7_39"][0])
    others = max(t_["from"] for t_ in d["thresholds"] if t_ is not w and t_ != w)
    V[P + "L"] = str(d["L"])
    V[P + "chk2"] = checked(d["n2_7_39"][0] == d["n2_7_39"][1] and w["from"] - 1 in w["fails"]
                            and others < w["from"] and (w["c"], w["x"], w["y"]) == (7, 1, 0),
                            "1805.11319: the threshold") \
        + chk_eq("1805.11319 N2(0..1,7,39)", d["n2_7_39"], S["n2_7_39"]) \
        + chk_eq("1805.11319 failures of N2(1,7,n) < N2(0,7,n)", d["fail_7"], S["fail_7"])
    # rows 8n+j
    rc = [mpmath.mpf(r["corrected"]) for r in d["rows"].values()]
    rp = [mpmath.mpf(r["printed"]) for r in d["rows"].values()]
    dev = max(abs(x - 1) for x in rc)
    V[P + "chk3"] = checked(dev < 1e-5, "1805.11319: rows 8n+j") \
        + checked(all(abs(x - mpmath.mpf(S["ratio_printed"])) < 0.005 for x in rp),
                  "1805.11319: rows 8n+j, printed ratio about 0.354")
    # the last row
    lr = mpmath.mpf(d["lastrat"])
    V[P + "chk4"] = checked(d["ident"] and not d["printed_ident"] and mpmath.mpf(d["ident_num"]) < 1e-30
                            and max(d["lastbad"]) < 7, "1805.11319: the last row of Table 3") \
        + chk_eq("1805.11319 last row ratio", mpmath.nstr(lr, 3), S["last_ratio"])
    # --- the entries added in December 2026
    # Hardy-Ramanujan: the printed main term is off by sqrt 3, the corrected one tends to 1
    hr = {int(k): [mpmath.mpf(x) for x in v] for k, v in d["hr"].items()}
    V[P + "hrchk"] = checked(abs(hr[10 ** 6][1] - 1) < 0.002 and abs(hr[10 ** 6][0] * mpmath.sqrt(3) - 1) < 0.002
                             and abs(hr[1000][1] - 1) < 0.02, "1805.11319: Hardy-Ramanujan")
    # Rademacher at n = 100: sinh gives p(100), sin does not
    r = d["rad"]
    V[P + "radchk"] = checked(abs(mpmath.mpf(r["sinh"]) - r["p"]) < 0.01 and abs(mpmath.mpf(r["sin"]) - r["p"]) > 1e6,
                              "1805.11319: Rademacher with sinh")
    # alpha(n): the 2 sinh series reproduces alpha(n); the exp series has terms of size > 0.04 at k >= 1000
    a = d["alpha"]
    V[P + "alchk"] = checked(all(abs(mpmath.mpf(x) - al) < 0.1 for _, al, x in a["rows"])
                             and all(mpmath.mpf(e) > 0.04 and mpmath.mpf(s) < 0.005 for _, e, s in a["big"]),
                             "1805.11319: the Andrews-Dragonette formula with 2 sinh") \
        + checked(abs(mpmath.mpf(a["big"][0][1]) - mpmath.mpf(S["alpha_k1000"])) < 0.01,
                  "1805.11319: report's term size at k = 1000")
    # Proposition 3.3: the mu term and the H sum alone give the left side for h = 2 (mod 4) (and for the
    # controls), the corrected extra terms vanish, and the printed ones do not
    rows = d["p33"]
    ok = all(mpmath.mpf(x[4]) < 1e-20 * mpmath.mpf(x[3]) and mpmath.mpf(x[6]) < 1e-20 and mpmath.mpf(x[5]) > 0.01
             for x in rows)
    sc = d["p33scalar"]
    ok = ok and mpmath.mpf(sc["worst_fixed"]) < 1e-20 and mpmath.mpf(sc["best_printed"]) > 0.01
    V[P + "p33K"] = str(max(x[1] for x in rows if x[0] % 4 == 2))
    V[P + "p33chk"] = checked(ok, "1805.11319: Proposition 3.3")
    # Table 1: the ratios of Theorem 2.1 to the exact moments
    t1 = d["t1"]

    def fmt(x):
        x = mpmath.mpf(x)
        e = int(mpmath.floor(mpmath.log10(abs(x))))
        return f"{float(x / mpmath.mpf(10) ** e):.1f}\\times 10^{{{e}}}"
    bad, okt = [], d["mom_bf"]
    for (ell, n), st in S["table1"].items():
        row = t1[f"{ell},{n}"]
        okt = okt and (row["exact"], row["est"]) == S["table2"][(ell, n)] and row["im"] == 0
        if "e" in st:
            got = f"{float(mpmath.mpf(row['ratio_m1'])):.1e}".replace("e-0", "e-")
        else:
            got = mpmath.nstr(mpmath.mpf(row["ratio"]), 7)
        if got != st:
            bad.append((ell, n, st, got))
    V[P + "t1r"] = fmt(t1["2,1000"]["ratio_m1"])
    V[P + "t1chk"] = checked(okt and [b[:2] for b in bad] == [(2, 1000)], f"1805.11319: Table 1 ({bad})")
    # Proposition 5.5
    p = d["p55"]
    V[P + "p55chk"] = checked(p["ok_minus"] and len(p["viol_plus"]) > 0, "1805.11319: Proposition 5.5")
    # Mao's inequality: the printed one fails (first at n = 6), the corrected one holds for n <= L
    V[P + "maon"] = str(d["mao_printed_fail"][0])
    v = d["mao_vals"]
    V[P + "maochk"] = checked(d["mao_printed_fail"] and v[0] + v[1] <= 2 * v[2] and not d["mao_fixed_fail"]
                              and d["mao_printed_nfail"] > 100, "1805.11319: Mao's inequality for c = 6")
    # the R2 identities
    r2 = d["r2"]
    V[P + "r2n5"], V[P + "r2n9"] = str(r2["5"]), str(r2["9"])
    V[P + "r2chk"] = checked(r2["5"] is not None and r2["9"] is not None and r2["5c"] is None and r2["9c"] is None,
                             "1805.11319: the R2(zeta_5^a) and R2(zeta_9^a) identities")
    # Section 2: the choice of [-h]_k
    hb = d["hb"]
    V[P + "hbk"], V[P + "hbh"], V[P + "hbb"] = (str(x) for x in hb["first_bad"])
    V[P + "hbchk"] = checked(hb["fixed_ok"] and hb["nbad"] > 0, "1805.11319: (1 + h[-h])/k = 0 (mod 4)")


# --- 1806.03217: Peak positions of strongly unimodal sequences

# Table 1 of the paper: u(m, n) for n = 1..20 (blank entries are 0)
STATED_1806_03217 = {
    "table": {0: [1, 1, 1, 2, 2, 4, 5, 7, 10, 13, 17, 24, 31, 40, 53, 69, 88, 113, 144, 183],
              1: [0, 0, 1, 1, 2, 2, 4, 5, 7, 10, 14, 18, 25, 33, 43, 56, 73, 94, 121, 153],
              2: [0, 0, 0, 0, 0, 1, 1, 2, 3, 4, 6, 9, 12, 16, 23, 30, 40, 53, 69, 90],
              3: [0] * 9 + [1, 1, 2, 3, 5, 6, 10, 13, 19, 25, 34],
              4: [0] * 14 + [1, 1, 2, 3, 5, 7]},
    # violations of the printed range: 204 pairs (m, n), both signs of m, which the
    # verification (batch1) gives for n <= 250 but its script gives for n <= 120;
    # 370 with m > 0 for n <= 400 (the report)
    "fails120": 204,
    "fails400_pos": 370,
    "beta1_fit": "-0.3599514553",
}


def _h1806_03217_umn(N):
    """u(m, n) for n <= N, all m: the coefficients of
    U(w; q) = sum_{n >= 0} (-wq)_n (-w^{-1}q)_n q^{n+1}, with w = x, q = x^W."""
    from flint import fmpz_poly
    W = 2 * N + 3
    L = W * N + N + 1
    Q = fmpz_poly([1])
    U = fmpz_poly([])
    for n in range(N):
        if n >= 1:
            Q = (Q + Q.left_shift(W * n + 1)).truncate(L + W)
            Q = (Q + Q.left_shift(W * n - 1)).truncate(L + W)
        U += Q.left_shift(W * (n + 1)).truncate(L)
    u = {}
    for e, c in enumerate(U.coeffs()):
        if c:
            a = (e + N) // W
            u[(e - W * a, a)] = int(c)
    return u


def _h1806_03217_un(N):
    """u(n) for n <= N, from U(q) = sum_{n >= 0} (-q)_n^2 q^{n+1}."""
    from flint import fmpz_poly
    A = fmpz_poly([1])
    U = fmpz_poly([])
    for n in range(N):
        if n >= 1:
            A = (A + A.left_shift(n) * 2 + A.left_shift(2 * n)).truncate(N + 1)
        U += A.left_shift(n + 1).truncate(N + 1)
    c = [int(x) for x in U.coeffs()]
    return c + [0] * (N + 1 - len(c))


def task_1806_03217() -> dict:
    import mpmath
    N = 400
    u = _h1806_03217_umn(N)

    def g(m, n):
        return u.get((m, n), 0)

    table = {m: [g(m, n) for n in range(1, 21)] for m in range(5)}
    sym = all(g(-m, n) == v for (m, n), v in u.items())

    def fails(lo, top):
        return [(m, n) for n in range(1, top + 1) for m in range(-n, n + 1)
                if n >= lo(abs(m)) and not g(m, n) ** 2 > g(m - 1, n) * g(m + 1, n)]

    printed = fails(lambda a: max(7, a * (a + 1) // 2 + 1), N)
    corrected = fails(lambda a: max(7, (a + 1) * (a + 2) // 2), N)
    first = min(printed, key=lambda t: (t[1], abs(t[0]), -t[0]))
    m0, n0 = first
    # beta_1: least-squares fit of u(n)/main term in powers of n^{-1/2}
    NB, K = 8000, 8
    un = _h1806_03217_un(NB)
    assert un[1:7] == [sum(STATED_1806_03217["table"][0][:1])] + [1, 3, 4, 6, 10]
    mpmath.mp.dps = 50

    def ratio(n):
        main = mpmath.exp(mpmath.pi * mpmath.sqrt(mpmath.mpf(2) * n / 3)) \
            / (8 * mpmath.mpf(6) ** mpmath.mpf(0.25) * mpmath.mpf(n) ** mpmath.mpf(0.75))
        return mpmath.mpf(un[n]) / main

    ns = list(range(NB // 4, NB + 1, NB // 200))
    fits = {}
    for k in (K - 2, K):
        M = mpmath.matrix(len(ns), k + 1)
        y = mpmath.matrix(len(ns), 1)
        for i, n in enumerate(ns):
            for j in range(k + 1):
                M[i, j] = mpmath.mpf(n) ** (-mpmath.mpf(j) / 2)
            y[i] = ratio(n)
        fits[k] = mpmath.lu_solve(M.T * M, M.T * y)
    pi = mpmath.pi
    corr = -(4 * pi**2 + 27) / (24 * mpmath.sqrt(6) * pi)
    prin = -(2 * pi**2 + 9) / (2**6 * mpmath.sqrt(24) * pi)
    return {"N": N, "table": table, "sym": sym,
            "fails120": sum(1 for _, n in printed if n <= 120),
            "fails_pos": sum(1 for m, _ in printed if m > 0),
            "corr_fails": len(corrected), "m0": m0, "n0": n0,
            "u0": [g(m0 - 1, n0), g(m0, n0), g(m0 + 1, n0)],
            "NB": NB, "fit_min": ns[0], "K": K,
            "c0": mpmath.nstr(fits[K][0], 15), "beta1": mpmath.nstr(fits[K][1], 15),
            "beta1_lower": mpmath.nstr(fits[K - 2][1], 15),
            "corr": mpmath.nstr(corr, 15), "printed": mpmath.nstr(prin, 15)}


def values_1806_03217(d, V):
    import mpmath
    S = STATED_1806_03217
    tab = {int(k): v for k, v in d["table"].items()}
    V["p1806_03217.m"] = str(d["m0"])
    V["p1806_03217.n"] = str(d["n0"])
    V["p1806_03217.Nc"] = str(d["N"])
    a, b, c = d["u0"]
    V["p1806_03217.vals"] = f"u({d['m0']},{d['n0']})^2=u({d['m0'] - 1},{d['n0']})u({d['m0'] + 1},{d['n0']})={b * b}" \
        if b * b == a * c else flag("1806.03217: the counterexample is not an equality")
    V["p1806_03217.chk1"] = checked(d["corr_fails"] == 0 and d["sym"], "1806.03217: corrected range") \
        + chk_eq("1806.03217 Table 1", tab, S["table"]) \
        + chk_eq("1806.03217 violations n <= 120", d["fails120"], S["fails120"]) \
        + chk_eq("1806.03217 violations n <= 400, m > 0", d["fails_pos"], S["fails400_pos"])
    fit, low, corr = (mpmath.mpf(d[k]) for k in ("beta1", "beta1_lower", "corr"))
    err = abs(fit - corr)
    V["p1806_03217.NB"] = str(d["NB"])
    V["p1806_03217.fitmin"] = str(d["fit_min"])
    V["p1806_03217.fit"] = mpmath.nstr(fit, 10)
    V["p1806_03217.err"] = sci(err, 1)
    V["p1806_03217.printed"] = mpmath.nstr(mpmath.mpf(d["printed"]), 3)
    V["p1806_03217.chk2"] = checked(err < 1e-8 and abs(fit - low) < 1e-6
                                    and abs(mpmath.mpf(d["c0"]) - 1) < 1e-12, "1806.03217: beta_1 fit") \
        + chk_eq("1806.03217 beta_1 fit", mpmath.nstr(fit, 10), S["beta1_fit"])


# --- 1809.06089: Proofs and reductions of various conjectured partition identities of Kanade and Russell


def _h1809_06089_H(ell, N):
    """H_ell(1;q) to O(q^(N+1)) for ell = 6, 7, from (E:H1-9def)."""
    from cue_series import QSeries, qpochhammer_series
    A = {6: (1, 0, 0), 7: (2, 4, 6)}[ell]
    S = QSeries([0], prec=N + 1)
    for k in range(0, 20):
        for j in range(0, 40):
            for i in range(0, N + 1):
                n = i + 2 * j + 3 * k
                e = n * (n - 1) + 3 * k * k + A[0] * i + A[1] * j + A[2] * k
                if e > N:
                    if i > 0:
                        break
                    continue
                den = qpochhammer_series(1, 1, n=i, prec=N + 1) * qpochhammer_series(4, 4, n=j, prec=N + 1) \
                    * qpochhammer_series(6, 6, n=k, prec=N + 1)
                S = S + QSeries([(-1) ** k], e, prec=N + 1) * den.inverse()
    return S


def task_1809_06089() -> dict:
    import sympy as sp

    from cue_series import QSeries, partitions, qpochhammer_series
    # the H_1 sum side: partitions (parts increasing) with no parts p, p+1, no repeated odd part, and
    # pi_i = pi_{i+1} even only if pi_i - pi_{i-1} >= 4 and pi_{i+2} - pi_i >= 4
    NC = 40
    prod = QSeries([1], prec=NC + 1)
    for r in (1, 4, 6, 8, 11):
        prod = prod * qpochhammer_series(r, 12, prec=NC + 1).inverse()
    target = [int(prod[n]) for n in range(NC + 1)]

    def ok(lam, pi0):
        p = sorted(lam)
        s = set(p)
        if any(x + 1 in s for x in s):
            return False
        for i in range(len(p) - 1):
            if p[i] == p[i + 1]:
                if p[i] % 2:
                    return False
                prev = p[i - 1] if i > 0 else pi0
                if prev is not None and p[i] - prev < 4:
                    return False
                if i + 2 < len(p) and p[i + 2] - p[i] < 4:
                    return False
        return True

    lit = [sum(ok(lam, None) for lam in partitions(n)) for n in range(NC + 1)]
    zero = [sum(ok(lam, 0) for lam in partitions(n)) for n in range(NC + 1)]
    # Section 6: H(1) = (q^{3b};q^12)/(q^2,q^b;q^4) for b = 1, 3 against H_6(1), H_7(1)
    NH = 60

    def Hb(b):
        return qpochhammer_series(3 * b, 12, prec=NH + 1) * (qpochhammer_series(2, 4, prec=NH + 1)
                                                             * qpochhammer_series(b, 4, prec=NH + 1)).inverse()
    H6, H7 = _h1809_06089_H(6, NH), _h1809_06089_H(7, NH)
    match = {f"H{h}_b{b}": (H - Hb(b)).O(NH + 1).is_zero() for h, H in ((6, H6), (7, H7)) for b in (1, 3)}
    # the x^N coefficient of the triple sum of Section 6 is q^{N^2} h_{c,d,N} with c = d = -2
    Nn, j, k = sp.symbols("N j k")
    i = Nn - 2 * j - 3 * k
    c, dd = -2, -2
    diff = sp.expand(Nn * (Nn - 1) + 3 * k**2 + i - 3 * j - 3 * k - (Nn**2 + 3 * k**2 + (2 * c - 1) * j + 3 * dd * k))
    return {"NC": NC, "lit": lit == target, "lit_first": next((n for n in range(NC + 1) if lit[n] != target[n]), None),
            "zero": zero == target, "NH": NH, "match": match, "hdiff": str(diff)}


def values_1809_06089(d, V):
    P = "p1809_06089."
    V[P + "NC"] = str(d["NC"])
    V[P + "chk1"] = checked(d["zero"] and not d["lit"], "1809.06089: H_1 sum side with pi_0 = 0") \
        + chk_eq("1809.06089 first failure of the literal reading", d["lit_first"], 4)
    m = d["match"]
    V[P + "chk2"] = checked(m["H6_b1"] and m["H7_b3"] and not m["H6_b3"] and not m["H7_b1"],
                            "1809.06089: H_6 is b = 1, H_7 is b = 3")
    V[P + "chk3"] = checked(d["hdiff"] == "0", "1809.06089: h_{-2,-2,N}")


# --- 1812.03709: Unimodal sequence generating functions arising from partition ranks


def _h1812_03709_bailey():
    """Bailey pairs at generic parameters. Rogers' pair relative to a (alpha_n =
    (a)_n (1-aq^{2n}) (-1)^n q^{n(3n-1)/2} a^n/((q)_n (1-a)), beta_n = 1/(q)_n) against the
    definition with (q)_{n-j}(aq)_{n+j} (standard) and with (q)_{n+j}(aq)_{n-j} (printed);
    Bailey's lemma with and without the power n; Lovejoy's pair (Lemma 2.6) exactly at random
    rational parameters, with beta_n = (adq/bc)_n/(bq,cq,dq)_n (printed) and (bcdq/a)_n/(...)."""
    from fractions import Fraction as Fr

    import mpmath as mp
    mp.mp.dps = 40
    q, a = mp.mpc("0.31", "0.12"), mp.mpc("0.4", "-0.23")
    r1, r2 = mp.mpc("1.7", "0.4"), mp.mpc("-1.3", "0.9")

    def P(x, m, Q=q):
        p = mp.mpc(1)
        for i in range(m):
            p *= 1 - x * Q**i
        return p

    def Pinf(x):
        return P(x, 300)

    def alpha(n):
        return P(a, n) * (1 - a * q ** (2 * n)) * (-1) ** n * q ** (n * (3 * n - 1) // 2) * a**n / (P(q, n) * (1 - a))

    def beta(n):
        return 1 / P(q, n)

    std = max(abs(sum(alpha(j) / (P(q, n - j) * P(a * q, n + j)) for j in range(n + 1)) - beta(n)) for n in range(6))
    swp = max(abs(sum(alpha(j) / (P(q, n + j) * P(a * q, n - j)) for j in range(n + 1)) - beta(n)) for n in range(6))
    x = a * q / (r1 * r2)
    pre = Pinf(a * q / r1) * Pinf(a * q / r2) / (Pinf(a * q) * Pinf(x))
    M = 120

    def sides(pw):
        lhs = sum(P(r1, n) * P(r2, n) * x ** (n if pw else 1) * beta(n) for n in range(M))
        rhs = pre * sum(P(r1, n) * P(r2, n) * x ** (n if pw else 1) / (P(a * q / r1, n) * P(a * q / r2, n)) * alpha(n)
                        for n in range(M))
        return abs(lhs - rhs) / abs(lhs)
    lem_pw, lem_no = sides(True), sides(False)

    # Lovejoy's pair, exactly
    NL = 5
    A, B, C, D, Qf = Fr(3, 7), Fr(-2, 5), Fr(5, 11), Fr(7, 3), Fr(2, 9)

    def Pf(x, m):
        p = Fr(1)
        for i in range(m):
            p *= 1 - x * Qf**i
        return p

    def al(n):
        s = sum(Pf(A, j - 1) * (1 - A * Qf ** (2 * j - 1)) * Pf(B, j) * Pf(C, j) * Pf(D, j) * A**j
                / (Pf(Qf, j) * Pf(A / B, j) * Pf(A / C, j) * Pf(A / D, j) * (B * C * D) ** j)
                if j > 0 else Fr(1) for j in range(n + 1))
        # the j = 0 term is (a)_{-1}(1 - a/q) = 1
        return Pf(A / B, n) * Pf(A / C, n) * Pf(A / D, n) * (1 - A * Qf ** (2 * n)) * (-B * C * D * Qf) ** n \
            * Qf ** (n * (n - 1) // 2) / ((1 - A) * Pf(B * Qf, n) * Pf(C * Qf, n) * Pf(D * Qf, n) * A**n) * s

    lov = []
    for n in range(NL + 1):
        b = sum(al(j) / (Pf(Qf, n - j) * Pf(A * Qf, n + j)) for j in range(n + 1))
        den = Pf(B * Qf, n) * Pf(C * Qf, n) * Pf(D * Qf, n)
        lov.append([b == Pf(A * D * Qf / (B * C), n) / den, b == Pf(B * C * D * Qf / A, n) / den])
    return {"std": mp.nstr(std, 5), "swp": mp.nstr(swp, 5), "lem_pw": mp.nstr(lem_pw, 5),
            "lem_no": mp.nstr(lem_no, 5), "NL": NL, "lov": lov}


def task_1812_03709() -> dict:
    import mpmath

    from cue_series import partition_count
    mpmath.mp.dps = 30
    rows = []
    for n in (100, 1000, 10000, 100000):
        E = mpmath.exp(mpmath.pi * mpmath.sqrt(mpmath.mpf(2 * n) / 3))
        printed = E / (4 * mpmath.sqrt(3 * mpmath.mpf(n)))
        corrected = E / (4 * n * mpmath.sqrt(3))
        p = mpmath.mpf(partition_count(n))
        rows.append({"n": n, "printed": mpmath.nstr(p / printed, 6), "corrected": mpmath.nstr(p / corrected, 6)})
    return {"rows": rows, "bailey": _h1812_03709_bailey()}


def values_1812_03709(d, V):
    import mpmath
    rc = [mpmath.mpf(x["corrected"]) for x in d["rows"]]
    rp = [mpmath.mpf(x["printed"]) for x in d["rows"]]
    ok = all(abs(1 - a) > abs(1 - b) for a, b in zip(rc, rc[1:])) and all(a > b for a, b in zip(rp, rp[1:]))
    # the report: p(n)/main term at n = 1000 is 0.986 (corrected) and 0.031 (printed)
    r3 = next(x for x in d["rows"] if x["n"] == 1000)
    V["p1812_03709.chk"] = chk_eq("1812.03709 ratios at n = 1000",
                                  (f"{float(r3['corrected']):.3f}", f"{float(r3['printed']):.3f}"),
                                  ("0.986", "0.031")) + checked(ok and abs(1 - rc[-1]) < 0.01, "1812.03709: p(n) ratios")
    b = d["bailey"]
    small, big = mpmath.mpf("1e-30"), mpmath.mpf("1e-3")
    V["p1812_03709.defchk"] = checked(mpmath.mpf(b["std"]) < small and mpmath.mpf(b["swp"]) > big,
                                      "1812.03709: Bailey pair definition")
    V["p1812_03709.lemchk"] = checked(mpmath.mpf(b["lem_pw"]) < small and mpmath.mpf(b["lem_no"]) > big,
                                      "1812.03709: Lemma 2.5")
    V["p1812_03709.NL"] = str(b["NL"])
    V["p1812_03709.lovchk"] = checked(all(c for _, c in b["lov"]) and not all(p for p, _ in b["lov"]),
                                      "1812.03709: Lemma 2.6")


# --- 1907.01236: Some q-series identities extending work of Andrews, Crippa, and Simon


def _h1907_01236_limit(M):
    """lim_n (sum_{l<=n} (-1)^l - a_n(q)) mod q^M, with a_n = (-1)^n + (1-q^(n-1)) a_{n-1},
    a_0 = 0. Since beta_{n+1} - beta_n = q^n a_n, the limit is reached mod q^M at n = M."""
    from flint import fmpz_poly
    a = fmpz_poly([])
    s = 0
    for n in range(1, M + 2):
        a = (fmpz_poly([1] + [0] * (n - 2) + [-1]) if n >= 2 else fmpz_poly([0])) * a + (-1) ** n
        a = fmpz_poly([int(x) for x in a.coeffs()[:M]])
        s += (-1) ** n
    c = [int(x) for x in (s - a).coeffs()] + [0] * M
    return c[:M]


def task_1907_01236() -> dict:
    from cue_series import qpochhammer_series
    M = 400
    lim = _h1907_01236_limit(M)
    ratio = qpochhammer_series(1, 1, prec=M) / qpochhammer_series(1, 1, c=-1, prec=M)
    r = [ratio[n] for n in range(M)]
    theta = [0] * M
    k = 1
    while k * k < M:
        theta[k * k] = (-1) ** k
        k += 1
    gauss = all(r[n] == (1 if n == 0 else 2 * theta[n]) for n in range(M))  # (q)/(-q) = 1 + 2 sum
    corr = [F(-1, 2) * (n == 0) + F(r[n], 2) for n in range(M)]
    printed = [F(-1, 2) * (n == 0) - F(r[n], 2) for n in range(M)]
    diff = next(n for n in range(M) if printed[n] != lim[n])
    # Section 2: (q^2; q^2)_oo/(q; q^2)_oo against sum_{n >= 0} q^{n(n+1)/2} and the printed n >= 1
    pr = qpochhammer_series(2, 2, prec=M) / qpochhammer_series(1, 2, prec=M)
    pr = [pr[n] for n in range(M)]
    tri = [0] * M
    k = 0
    while k * (k + 1) // 2 < M:
        tri[k * (k + 1) // 2] += 1
        k += 1
    tri1 = [x - (n == 0) for n, x in enumerate(tri)]
    return {"M": M, "gauss": gauss, "corr_ok": corr == lim and lim == theta,
            "diff": diff, "printed_coeff": str(printed[diff]), "true_coeff": str(lim[diff]),
            "tri_ok": pr == tri, "tri_first": next(n for n in range(M) if pr[n] != tri1[n])}


def values_1907_01236(d, V):
    V["p1907_01236.e"] = str(d["diff"])
    V["p1907_01236.pr"] = frac_tex(d["printed_coeff"])
    V["p1907_01236.tr"] = frac_tex(d["true_coeff"])
    V["p1907_01236.chk"] = checked(d["gauss"] and d["corr_ok"], "1907.01236: corrected Cor 4.1") \
        + chk_eq("1907.01236 printed constant term", d["printed_coeff"], "-1")
    V["p1907_01236.tchk"] = checked(d["tri_ok"] and d["tri_first"] == 0, "1907.01236: Gauss's product expansion")


# --- 1910.03036: On a Tauberian theorem of Ingham and Euler-Maclaurin summation


# Table 2 as printed (quoted from the paper), and the values stated in the report
STATED_1910_03036 = {
    "printed": [["0.18293e-55", "0.67139e-139", "19030e16"],
                ["0.53168e-823", "0.17223e-1679", "37122e21"],
                ["0.22863e-8534", "0.22329e-17106", "75858e24"],
                ["0.49431e-85684", "0.10073e-171409", "12065e27"],
                ["0.11030e-857216", "0.49985e-1714479", "58757e28"]],
    "report": [["7.3175e-80", "2.6856e-163", "7.6124e-4"],
               ["2.1267e-847", "6.8893e-1704", "148.69"],
               ["9.1453e-8559", "8.9319e-17131", "3.2641e5"],
               ["1.9772e-85708", "4.0294e-171434", "2.9554e7"],
               ["4.4123e-857241", "1.9994e-1714503", "6.1779e8"]],
    "factor": "2.5e23", "col3_factors": ["2.32e23", "4.08e23", "9.51e23"],
    "err_s2N3": None,
}


def _h1910_03036_factor(c, a, K):
    """e^{-c a w}/(1-e^{-c w}) = -sum_n B_n(a) (-c w)^(n-1)/n!, as {power: Fraction}, powers < K."""
    import sympy
    return {n - 1: -F(str(sympy.bernoulli(n, sympy.Rational(a)))) * F(-c) ** (n - 1) / sympy.factorial(n)
            for n in range(K + 1)}


def _h1910_03036_mul(A, B, K):
    out = {}
    for i, x in A.items():
        for j, y in B.items():
            if i + j < K:
                out[i + j] = out.get(i + j, 0) + F(x) * F(y)
    return out


def _h1910_03036_error(c, a, N, K):
    """LHS - RHS of Theorem 1.4 for f(x) = exp(-sum c_j x_j), as {power of w: coefficient}."""
    import itertools

    import sympy
    s = len(c)
    lhs = {0: F(1)}
    for cj, aj in zip(c, a):
        lhs = _h1910_03036_mul(lhs, _h1910_03036_factor(cj, aj, K + s), K)
    rhs = {}
    for r in range(s + 1):
        for S in itertools.combinations(range(s), r):
            t = {-(s - r): F((-1) ** r)}
            for k in range(s):
                if k in S:
                    fac = {n: F(str(sympy.bernoulli(n + 1, sympy.Rational(a[k])))) * F(-c[k]) ** n
                           / sympy.factorial(n + 1) for n in range(N)}
                else:
                    fac = {0: F(1, c[k])}
                t = _h1910_03036_mul(t, fac, K)
            for p, x in t.items():
                rhs[p] = rhs.get(p, 0) + x
    return {p: lhs.get(p, 0) - rhs.get(p, 0) for p in set(lhs) | set(rhs) if lhs.get(p, 0) != rhs.get(p, 0)}


def _h1910_03036_g3(q, tol):
    import mpmath as mp
    s, n, qn = mp.mpf(0), 1, q
    while True:
        t = n ** 3 * qn / (1 - qn)
        s += t
        if abs(t) < tol * max(1, abs(s)) and n > 5:
            return s
        n += 1
        qn *= q


def _h1910_03036_em(p, M, N, sign):
    """sum_{m=0}^M f(m) minus the Euler-Maclaurin formula of the introduction for f(x) = x^p, with the
    Bernoulli sum taken with the sign `sign` (-1 as printed, +1 as in DLMF 2.10.1). Exact; the
    remainder integral is integrated piecewise on [j, j+1]."""
    import sympy
    x = sympy.symbols("x")
    f = x ** p
    lhs = sum(f.subs(x, m) for m in range(M + 1))
    rhs = sympy.integrate(f, (x, 0, M)) + sympy.Rational(1, 2) * (f.subs(x, M) + f.subs(x, 0))
    rhs += sign * sum(sympy.bernoulli(2 * n) / sympy.factorial(2 * n)
                      * (sympy.diff(f, x, 2 * n - 1).subs(x, M) - sympy.diff(f, x, 2 * n - 1).subs(x, 0))
                      for n in range(1, N))
    d2N = sympy.diff(f, x, 2 * N)
    rhs += sum(sympy.integrate(d2N * (sympy.bernoulli(2 * N) - sympy.bernoulli(2 * N, x - j)), (x, j, j + 1))
               for j in range(M)) / sympy.factorial(2 * N)
    return str(sympy.nsimplify(lhs - rhs)), str(lhs)


def task_1910_03036() -> dict:
    import mpmath as mp
    # Theorem 1.4: the exact order of the error for exponential test functions
    cases = [((1, 2), ("3/10", "7/10"), N) for N in range(1, 5)] + \
            [((1, 2, 3), ("3/10", "7/10", "1/5"), N) for N in range(2, 6)]
    orders = []
    for c, a, N in cases:
        err = _h1910_03036_error(c, [F(x) for x in a], N, N + 3)
        v = min(err)
        orders.append({"c": c, "a": a, "N": N, "val": v, "lead": str(err[v])})
    # Table 2: |g_3(e^{-w}) - pi^4/(15 w^4) + 1/240| = |(2 pi/w)^4 g_3(e^{-4 pi^2/w})|
    mp.mp.dps = 40
    paths = [lambda x: x + 1j * x, lambda x: x + 1j * x ** 2, lambda x: x + 1j * mp.cbrt(x)]
    table = []
    for k in range(1, 6):
        x = mp.mpf(10) ** -k
        row = []
        for p in paths:
            w = p(x)
            row.append(abs((2 * mp.pi / w) ** 4 * _h1910_03036_g3(mp.exp(-4 * mp.pi ** 2 / w), mp.mpf(10) ** -30)))
        table.append(row)
    # direct summation of g_3(e^{-w}) at a few points
    direct = []
    for k, j, dps in [(1, 0, 130), (1, 1, 210), (1, 2, 40), (2, 2, 40), (3, 2, 40)]:
        mp.mp.dps = dps
        x = mp.mpf(10) ** -k
        w = paths[j](x)
        dv = abs(_h1910_03036_g3(mp.exp(-w), mp.mpf(10) ** -(dps - 5)) - mp.pi ** 4 / (15 * w ** 4)
                 + mp.mpf(1) / 240)
        direct.append({"k": k, "path": j, "rel": mp.nstr(abs(dv / table[k - 1][j] - 1), 3)})
    mp.mp.dps = 40
    ratios = [[mp.nstr(mp.mpf(STATED_1910_03036["printed"][i][j]) / table[i][j], 6) for j in range(3)]
              for i in range(5)]
    # the Euler-Maclaurin formula of the introduction, exactly for polynomials
    em = [{"p": p, "M": M, "N": N, "printed": _h1910_03036_em(p, M, N, -1)[0],
           "dlmf": _h1910_03036_em(p, M, N, 1)[0], "sum": _h1910_03036_em(p, M, N, 1)[1]}
          for p, M, N in [(5, 7, 3), (7, 5, 2), (9, 4, 3), (6, 6, 2)]]
    # Section 3.1: P(e^{-z}) sqrt(2 pi/z) e^{-pi^2/(6z)} - 1 is of size |z|/24 (printed: O(|e^{-4 pi^2/z}|))
    mp.mp.dps = 40
    part = []
    for x in ("0.1", "0.01"):
        for z in (mp.mpf(x) * (1 + 1j), mp.mpf(x)):
            P = 1 / mp.qp(mp.exp(-z))
            base = P * mp.sqrt(2 * mp.pi / z) * mp.exp(-mp.pi ** 2 / (6 * z))
            part.append({"z": mp.nstr(z, 5), "printed": mp.nstr(abs(base - 1), 8), "absz24": mp.nstr(abs(z) / 24, 8),
                         "corrected": mp.nstr(abs(base * mp.exp(z / 24) - 1), 5),
                         "bound": mp.nstr(abs(mp.exp(-4 * mp.pi ** 2 / z)), 5)})
    # Section 6: for P(q) (beta = 1/2, gamma = pi^2/6), p(n) n e^{-2 sqrt(gamma n)} -> 1/(4 sqrt 3)
    from flint import fmpz
    ngo = []
    for n in (10 ** 3, 10 ** 4, 10 ** 5):
        lp = mp.log(mp.mpf(int(fmpz(n).partitions_p())))
        g = mp.pi ** 2 / 6
        ngo.append({"n": n, "corr": mp.nstr(mp.exp(lp + mp.log(n) - 2 * mp.sqrt(g * n)) * 4 * mp.sqrt(3), 8),
                    "printed_log": mp.nstr(lp + mp.log(n) - 2 * g * mp.sqrt(n), 8)})
    return {"orders": orders, "table": [[mp.nstr(v, 10) for v in r] for r in table],
            "direct": direct, "ratios": ratios, "em": em, "part": part, "ngo": ngo}


def values_1910_03036(d, V):
    import mpmath as mp
    st = STATED_1910_03036
    o = d["orders"]
    ok = all(r["val"] == r["N"] - len(r["c"]) + 1 for r in o)
    ex = next(r for r in o if len(r["c"]) == 2 and r["N"] == 3)
    V["p1910_03036.f"] = "e^{" + "".join(("-" if j == 0 else "-") + (str(cj) if cj != 1 else "") + f"x_{j + 1}"
                                          for j, cj in enumerate(ex["c"])) + "}"
    V["p1910_03036.a"] = ",".join(f"\\tfrac{{{F(x).numerator}}}{{{F(x).denominator}}}" for x in ex["a"])
    V["p1910_03036.N"] = str(ex["N"])
    lead = F(ex["lead"])
    V["p1910_03036.lead"] = ("-" if lead < 0 else "") + f"\\tfrac{{{abs(lead.numerator)}}}{{{lead.denominator}}}"
    V["p1910_03036.v"] = str(ex["val"])
    V["p1910_03036.chk1"] = checked(ok, "1910.03036: error of exact order w^{N-s+1}")
    for i in range(5):
        for j in range(3):
            V[f"p1910_03036.t{i}{j}"] = sci(d["table"][i][j], 5)
            got = mp.mpf(d["table"][i][j])
            want = mp.mpf(st["report"][i][j])
            if abs(got / want - 1) > 1e-4:
                flag(f"1910.03036 Table 2 entry {i},{j}: report {want}, computed {got}")
    rel = max(mp.mpf(r["rel"]) for r in d["direct"])
    V["p1910_03036.dx"] = ", ".join(f"10^{{-{k}}}" for k in sorted({r["k"] for r in d["direct"]}))
    rat = [[mp.mpf(x) for x in r] for r in d["ratios"]]
    flat = [x for r in rat for x in r]
    V["p1910_03036.rlo"] = sci(min(flat), 2)
    V["p1910_03036.rhi"] = sci(max(flat), 2)
    V["p1910_03036.chk2"] = checked(rel < mp.mpf(10) ** -10, "1910.03036: Table 2 by direct summation")
    # the summary: about 2.5e23, and 2.32, 4.08, 9.51 e23 in rows 3-5 of column 3
    if not all(abs(rat[i][j] / mp.mpf(st["factor"]) - 1) < 1e-3 for i in range(5) for j in range(2)):
        V["p1910_03036.chk2"] += flag("1910.03036: printed/true factor in columns 1-2")
    for i, s in zip(range(2, 5), st["col3_factors"]):
        if abs(rat[i][2] / mp.mpf(s) - 1) > 5e-3:
            V["p1910_03036.chk2"] += flag(f"1910.03036: factor row {i + 1} column 3: stated {s}, computed {rat[i][2]}")
    # introduction: the Euler-Maclaurin formula
    em = d["em"]
    V["p1910_03036.emchk"] = checked(all(e["dlmf"] == "0" for e in em) and all(e["printed"] != "0" for e in em),
                                     "1910.03036: Euler-Maclaurin with + (DLMF 2.10.1)") \
        + chk_eq("1910.03036 sum of m^5, m <= 7", em[0]["sum"], "29008") \
        + chk_eq("1910.03036 printed E-M for m^5, m <= 7", str(F(em[0]["sum"]) - F(em[0]["printed"])), "81046/3")
    # Section 3.1: the error is about |z|/24, not exponentially small; the corrected form is
    ok = all(abs(F(p["printed"]) / F(p["absz24"]) - 1) < F(1, 50) and F(p["corrected"]) < F(1, 10 ** 30)
             and F(p["bound"]) < F(1, 10 ** 80) for p in d["part"])
    V["p1910_03036.pchk"] = checked(ok, "1910.03036: Section 3.1 expansion of P(e^{-z})") \
        + chk_eq("1910.03036 Table 1 entry x = 0.1, z = x + ix", d["part"][0]["printed"], "0.0058802931")
    # Section 6: Ngo-Rhoades with e^{2 sqrt(gamma n)}
    ok = all(abs(float(g["corr"]) - 1) < 0.05 for g in d["ngo"][1:]) and all(
        float(g["printed_log"]) < -10 for g in d["ngo"])
    V["p1910_03036.nchk"] = checked(ok, "1910.03036: e^{2 sqrt(gamma n)} for p(n)")


# --- 1910.10790: The asymptotic distribution of the rank for unimodal sequences


STATED_1910_10790 = {
    "N_first": [123, 51, 695424, 609141, 533565], "M_first_n": 125, "N_bound": 400,
    "v3": [4, 5],
}


def _h1910_10790_table(NMAX, quad):
    """[m] -> coefficients of (q)_inf^{-1} sum_{k>=1} (-1)^(k-1) q^(quad(k)+m k)(1-q^k), to q^NMAX:
    N(m,n) for quad(k) = k(3k-1)/2, M(m,n) for quad(k) = k(k-1)/2 (n >= 2), for m >= 0."""
    from flint import fmpz_poly

    from cue_series import qpochhammer_series
    L = NMAX + 1
    P = fmpz_poly([int(x) for x in (1 / qpochhammer_series(1, 1, prec=L)).coefficients(0, L)])
    out = []
    for m in range(L + 2):
        a = [0] * L
        k = 1
        while quad(k) + m * k < L:
            e = quad(k) + m * k
            a[e] += (-1) ** (k - 1)
            if e + k < L:
                a[e + k] -= (-1) ** (k - 1)
            k += 1
        c = [int(x) for x in fmpz_poly(a).mul_low(P, L).coeffs()] + [0] * L
        out.append(c[:L])
    return out


def _h1910_10790_scan(T, NMAX, n0, off):
    """Failures of T(m)^2 > T(m-1)T(m+1) for n0 <= n <= NMAX, |m| <= n - off."""
    def val(m, n):
        m = abs(m)
        return T[m][n] if m < len(T) else 0
    fails = []
    for n in range(n0, NMAX + 1):
        for m in range(-(n - off), n - off + 1):
            if not val(m, n) ** 2 > val(m - 1, n) * val(m + 1, n):
                fails.append((n, m, val(m - 1, n), val(m, n), val(m + 1, n)))
    return fails


def _h1910_10790_durfee(NMAX):
    """v(m,n) for n <= NMAX: by brute force with the printed condition s <= c-k and with
    b_s <= c-k, and from V(zeta;q) = sum_n (q^{n+1})_n q^n/(zeta q, zeta^{-1} q)_n."""
    from collections import Counter

    from cue_series import partitions

    def durfee(lam):
        return max([k for k in range(1, len(lam) + 1) if lam[k - 1] >= k], default=0)

    pr, co = Counter({(0, 0): 1}), Counter({(0, 0): 1})   # the empty sequence
    for n in range(1, NMAX + 1):
        for c in range(1, n + 1):
            for A in range(0, n - c + 1):
                for a in partitions(A, c):           # the parts before the peak
                    k = durfee(a)
                    for b in partitions(n - c - A, c):   # the parts after the peak
                        s, bs = len(b), (b[0] if b else 0)
                        if s <= c - k:
                            pr[(s - len(a), n)] += 1
                        if bs <= c - k:
                            co[(s - len(a), n)] += 1
    L = NMAX + 1
    gf = Counter()
    for c in range(0, L):
        ser = [Counter() for _ in range(L)]
        ser[c][0] = 1
        for j in range(c + 1, 2 * c + 1):
            new = [Counter(x) for x in ser]
            for i in range(L - j):
                for m, x in ser[i].items():
                    new[i + j][m] -= x
            ser = new
        for j in range(1, c + 1):
            for zz in (1, -1):
                for i in range(j, L):
                    for m, x in list(ser[i - j].items()):
                        ser[i][m + zz] += x
        for i in range(L):
            for m, x in ser[i].items():
                gf[(m, i)] += x
    gf = Counter({k: v for k, v in gf.items() if v})
    tot = [[sum(x for (m, nn), x in C.items() if nn == n) for n in range(L)] for C in (gf, pr, co)]
    return {"N": NMAX, "gf": tot[0], "printed": tot[1], "corrected": tot[2],
            "corrected_ok": all(gf[k] == co[k] for k in set(gf) | set(co)),
            "printed_first": next(n for n in range(L) if tot[0][n] != tot[1][n])}


def _h1910_10790_semistrict(n):
    """The semi-strict unimodal sequences a_1 < ... < a_r < c > b_s >= ... >= b_1 of size n."""
    from cue_series import partitions
    out = []
    for c in range(1, n + 1):
        for A in range(0, n - c + 1):
            for a in partitions(A):
                if len(set(a)) != len(a) or (a and max(a) >= c):
                    continue
                for b in partitions(n - c - A):
                    if b and max(b) >= c:
                        continue
                    out.append(tuple(sorted(a)) + (c,) + tuple(b))
    return out


def task_1910_10790() -> dict:
    from cue_series import crank, partitions, rank
    NMAX = 2000
    Nt = _h1910_10790_table(NMAX, lambda k: k * (3 * k - 1) // 2)
    Mt = _h1910_10790_table(NMAX, lambda k: k * (k - 1) // 2)
    # brute force for small n
    from collections import Counter
    for n in range(2, 31):
        cr, cc = Counter(rank(p) for p in partitions(n)), Counter(crank(p) for p in partitions(n))
        assert all(cr[m] == Nt[abs(m)][n] and cc[m] == Mt[abs(m)][n] for m in range(-n - 1, n + 2)), n
    out = {"NMAX": NMAX}
    for name, T, n0, off in [("N", Nt, 123, 72), ("M", Mt, 125, 71)]:
        bad = _h1910_10790_scan(T, NMAX, n0, off)
        good = _h1910_10790_scan(T, NMAX, n0, off + 1)
        out[name] = {"first": next(f for f in bad if f[1] > 0), "nfail": len(bad), "fail_ns": len({f[0] for f in bad}),
                     "only_boundary": all(abs(f[1]) == f[0] - off for f in bad),
                     "corrected_fail": len(good), "n0": n0}
    out["durfee"] = _h1910_10790_durfee(30)
    # the example dm(4) = 5: the sequences of size 4, and dm(n) from D(q) = sum (-q)_n/(q)_n q^{n+1}
    from cue_series import qpochhammer_series
    printed = [(4,), (1, 3), (3, 1), (1, 2, 1), (2, 1, 1, 1)]    # the list printed in Section 1
    seq4 = _h1910_10790_semistrict(4)
    D = qs([0] * 16)
    for n in range(15):
        D = D + (qpochhammer_series(1, 1, n, c=-1, prec=16) / qpochhammer_series(1, 1, n, prec=16)) \
            * qs([0] * (n + 1) + [1])
    out["dm"] = {"missing": sorted(s for s in seq4 if s not in printed),
                 "extra": sorted(s for s in printed if s not in seq4), "count": len(seq4),
                 "gf_ok": all(len(_h1910_10790_semistrict(n)) == D[n] for n in range(1, 13))}
    # Corollary 1.3 at k = 1: (1 - 2^{1-k}) zeta(k) -> log 2, and E|X| for the logistic law with scale 1/pi
    import mpmath as mp
    mp.mp.dps = 60
    s = 1 + mp.mpf(10) ** -20
    lim = (1 - 2 ** (1 - s)) * mp.zeta(s)

    def dens(x):
        return mp.pi * mp.exp(-mp.pi * x) / (1 + mp.exp(-mp.pi * x)) ** 2
    mom = [2 * mp.quad(lambda x: x ** k * dens(x), [0, mp.inf]) for k in (1, 2, 3)]
    pred = [2 * mp.factorial(k) * mp.pi ** -k * ((1 - 2 ** (1 - k)) * mp.zeta(k) if k != 1 else mp.log(2))
            for k in (1, 2, 3)]
    out["cor13"] = {"lim": mp.nstr(lim - mp.log(2), 5), "mom": [mp.nstr(abs(a - b), 5) for a, b in zip(mom, pred)]}
    return out


def values_1910_10790(d, V):
    st = STATED_1910_10790
    n, m, a, b, c = d["N"]["first"]
    V["p1910_10790.n"] = str(n)
    V["p1910_10790.m"] = str(m)
    V["p1910_10790.ineq"] = f"{group_digits(b)}^2<{group_digits(a)}\\cdot{group_digits(c)}" \
        + chk_eq("1910.10790 N counterexample", [n, m, a, b, c], st["N_first"])
    nM, mM = d["M"]["first"][:2]
    V["p1910_10790.nM"] = str(nM) + chk_eq("1910.10790 M first n", nM, st["M_first_n"])
    V["p1910_10790.mM"] = str(mM)
    V["p1910_10790.NMAX"] = str(d["NMAX"])
    ok = all(d[k]["corrected_fail"] == 0 and d[k]["only_boundary"]
             and d[k]["fail_ns"] == d["NMAX"] - d[k]["n0"] + 1 for k in ("N", "M"))
    V["p1910_10790.chk"] = checked(ok, "1910.10790: corrected ranges of Conjecture 4.3")
    du = d["durfee"]
    k = du["printed_first"]
    V["p1910_10790.dn"] = str(k)
    V["p1910_10790.dpr"] = str(du["printed"][k])
    V["p1910_10790.dgf"] = str(du["gf"][k]) + chk_eq("1910.10790 v(3)", [du["printed"][3], du["gf"][3]], st["v3"])
    V["p1910_10790.dN"] = str(du["N"])
    V["p1910_10790.dchk"] = checked(du["corrected_ok"], "1910.10790: Durfee unimodal sequences")
    dm = d["dm"]
    ok = dm["missing"] == [[2, 1, 1]] and dm["extra"] == [[2, 1, 1, 1]] and dm["count"] == 5 and dm["gf_ok"]
    V["p1910_10790.dmchk"] = checked(ok, "1910.10790: the sequences counted by dm(4)")
    c = d["cor13"]
    ok = abs(float(c["lim"])) < 1e-15 and all(abs(float(x)) < 1e-20 for x in c["mom"])
    V["p1910_10790.cchk"] = checked(ok, "1910.10790: Corollary 1.3 at k = 1")


# --- 2001.11368: On $q$-series identities for false theta series


def _h2001_11368_lattice(k, i, corrected, dps=30):
    """|LHS - RHS| / |RHS| of (2.2) for a generic Bailey pair relative to (a, q): alpha_n = c^n q^(n^2),
    beta_n from the definition, at q = 3/10 and generic complex a, rho, c. The exponent of the
    left-hand side is N_1(N_1-1)/2 + N_2^2 + ... + N_k^2 - N_2 - ... - N_i as printed, or
    N_1(N_1+1)/2 + N_2^2 + ... + N_k^2 - N_1 - ... - N_i (corrected)."""
    import itertools

    import mpmath as mp
    with mp.workdps(dps):
        q, a, rho, c = mp.mpf(3) / 10, mp.mpc("0.45", "0.2"), mp.mpc("1.3", "-0.7"), mp.mpc("0.7", "0.3")
        T = {1: 40, 2: 22, 3: 14}[k]
        M = 3 * T + 5

        tabs = {}

        def poch(x, n):
            if x not in tabs:
                t = [mp.mpc(1)]
                for j in range(2 * M + 2):
                    t.append(t[-1] * (1 - x * q ** j))
                tabs[x] = t
            return tabs[x][n]
        alpha = [c ** n * q ** (n * n) for n in range(M)]
        beta = [mp.fsum(alpha[r] / (poch(q, n - r) * poch(a * q, n + r)) for r in range(n + 1)) for n in range(M)]
        lhs = mp.mpc(0)
        for ns in itertools.product(range(T), repeat=k):
            N = [sum(ns[j:]) for j in range(k)]
            if corrected:
                e = N[0] * (N[0] + 1) // 2 + sum(x * x for x in N[1:]) - sum(N[:i])
            else:
                e = N[0] * (N[0] - 1) // 2 + sum(x * x for x in N[1:]) - sum(N[1:i])
            lhs += (poch(rho, N[0]) * (-1) ** N[0] * rho ** (-N[0]) * a ** sum(N) * q ** e * beta[ns[-1]]
                    / mp.fprod(poch(q, x) for x in ns[:-1]))
        s1 = mp.fsum(poch(rho, n) * (-1) ** n * rho ** (-n) * a ** (k * n)
                     * q ** ((k - mp.mpf(1) / 2) * n * n + (mp.mpf(1) / 2 - i) * n) * alpha[n]
                     / (poch(a / rho, n) * (1 - a * q ** (2 * n))) for n in range(M))
        s2 = mp.fsum(poch(rho, n) * (-1) ** n * rho ** (-n) * a ** (k * n + i - k + 1)
                     * q ** ((k - mp.mpf(1) / 2) * n * n + (mp.mpf(5) / 2 + i - 2 * k) * n + k - i - 2) * alpha[n - 1]
                     / (poch(a / rho, n) * (1 - a * q ** (2 * n - 2))) for n in range(1, M))
        rhs = mp.qp(a / rho, q) / mp.qp(a * q, q) * (s1 - s2)
        return float(abs(lhs - rhs) / abs(rhs))


def _h2001_11368_thm45(k, i, corrected, N):
    """Theorem 4.5 to q^N, in powers of q^(1/2): (left side, right side) as lists of length 2N+1. The sum
    n_1 + ... + n_{k-i} in the exponent is cut at n_{k-1} when corrected."""
    from fractions import Fraction as Fr

    from flint import fmpz_poly

    from cue_series import qpochhammer_series
    L = 2 * N + 1                      # x = q^(1/2)

    def dbl(c):                        # a series in q -> in x
        out = [0] * L
        for j, v in enumerate(c):
            if 2 * j < L:
                out[2 * j] = int(v)
        return out

    def mul(u, v):
        r = [int(x) for x in fmpz_poly(u).mul_low(fmpz_poly(v), L).coeffs()] + [0] * L
        return r[:L]
    inv = [dbl((1 / qpochhammer_series(1, 1, n, prec=N + 1)).coefficients(0, N + 1)) for n in range(N + 1)]
    mq = [dbl(qpochhammer_series(1, 1, n, c=-1, prec=N + 1).coefficients(0, N + 1)) if n else dbl([1])
          for n in range(N + 1)]
    # left side: (-q)_oo/(q)_oo sum_n (2n+1) q^((2k+1)n^2/2 + (2i-1)n/2) (1 + q^n)
    th = [0] * L
    for n in range(-2 * N - 2, 2 * N + 3):
        for extra in (0, 2 * n):
            e = (2 * k + 1) * n * n + (2 * i - 1) * n + extra    # in powers of x
            if 0 <= e < L:
                th[e] += 2 * n + 1
            assert e >= 0
    pre = dbl((qpochhammer_series(1, 1, c=-1, prec=N + 1) / qpochhammer_series(1, 1, prec=N + 1))
              .coefficients(0, N + 1))
    lhs = mul(pre, th)
    # right side
    K = k + 1
    if k == 1:
        Ai = [[Fr(3, 4), Fr(-1, 4)], [Fr(-1, 4), Fr(3, 4)]]
    else:
        Ai = [[Fr(0)] * K for _ in range(K)]
        for r in range(K):
            for s in range(K):
                if r < k - 1 and s < k - 1:
                    Ai[r][s] = Fr(min(2 * r + 1, 2 * s + 1))
                elif r < k - 1 or s < k - 1:
                    Ai[r][s] = Fr(2 * min(r, s) + 1, 2)
                elif r == s:
                    Ai[r][s] = Fr(2 * k + 1, 4)
                else:
                    Ai[r][s] = Fr(2 * k - 3, 4)
    lin = [Fr(0)] * K
    top = min(k - i, k - 1) if corrected else k - i
    for j in range(top):
        lin[j] -= Fr(1, 2)
    for t, j in enumerate(range(k - i, k - 1)):
        lin[j] += Fr(2 * t + 1, 2)
    lin[k - 1] += Fr(2 * i - 1, 4)
    lin[k] += Fr(2 * i - 1, 4)
    import mpmath as mp
    lam = min(mp.eigsy(mp.matrix([[float(x) for x in row] for row in Ai]))[0])
    R = int((mp.sqrt(K) + mp.sqrt(K + 2 * lam * N)) / lam) + 1      # e <= N forces |n| <= R
    A8 = [[int(8 * x) for x in row] for row in Ai]
    l8 = [int(8 * x) for x in lin]
    rhs = [0] * L
    half = False

    def tuples(pre, r2):
        if len(pre) == K:
            yield pre
            return
        j = 0
        while j * j <= r2:
            yield from tuples(pre + (j,), r2 - j * j)
            j += 1
    for ns in tuples((), R * R):
        if (ns[k - 1] - ns[k]) % 2:
            continue
        e8 = sum(A8[r][s] * ns[r] * ns[s] for r in range(K) for s in range(K)) // 2 + sum(
            x * y for x, y in zip(l8, ns))
        if e8 > 8 * N:
            continue
        assert e8 % 4 == 0
        if e8 % 8:
            half = True
        m = sum(ns[:k - 1]) + (ns[k - 1] + ns[k]) // 2
        t = mq[min(m, N)]
        for x in ns:
            t = mul(t, inv[min(x, N)])
        sh = e8 // 4
        if sh < 0:
            return lhs, None, True        # a negative power of q: cannot be equal
        for j in range(L - sh):
            rhs[j + sh] += t[j]
    return lhs, rhs, half


def _h2001_11368_even(k, t):
    """e^{-pi^2/(6t)} F(e^{-t}) / sqrt(t/(2 pi)) for F in (6.3), from its theta form."""
    import mpmath as mp
    q = mp.exp(-t)
    th = mp.fsum((1 if n >= 0 else -1) * q ** ((k + 1) * (n + mp.mpf(k) / (2 * (k + 1))) ** 2)
                 for n in range(-400, 400))
    F_ = q ** (-mp.mpf(k * k) / (4 * (k + 1))) / mp.qp(q) * th
    return mp.exp(-mp.pi ** 2 / (6 * t)) * F_ / mp.sqrt(t / (2 * mp.pi))


def task_2001_11368() -> dict:
    import mpmath as mp
    out = {}
    lat = {}
    for k in (1, 2, 3):
        for i in range(k + 1):
            lat[f"{k},{i}"] = [_h2001_11368_lattice(k, i, False), _h2001_11368_lattice(k, i, True)]
    out["lattice"] = lat
    out["lattice_K"] = 3
    N = 36
    thm = {}
    for k in (1, 2, 3):
        for i in range(k + 1):
            res = {}
            for corr in (False, True):
                lhs, rhs, half = _h2001_11368_thm45(k, i, corr, N)
                res["c" if corr else "p"] = rhs is not None and lhs == rhs
                if corr:
                    res["half"] = half
            thm[f"{k},{i}"] = res
    out["thm45"] = thm
    out["thm45_N"] = N
    mp.mp.dps = 30
    out["even"] = {k: [mp.nstr(_h2001_11368_even(k, mp.mpf(t)), 12) for t in ("0.01", "0.001")] for k in (1, 2, 3, 4)}
    return out


def values_2001_11368(d, V):
    P = "p2001_11368."
    lat = d["lattice"]
    ok_c = all(v[1] < 1e-20 for v in lat.values())
    ok_p = all((v[0] > 1e-3) == (k.endswith(",0")) for k, v in lat.items())
    V[P + "K"] = str(d["lattice_K"])
    V[P + "chk1"] = checked(ok_c and ok_p, "2001.11368: (2.2) fails at i = 0 only, corrected holds")
    th = d["thm45"]
    ok = all(v["c"] for v in th.values()) and all(v["p"] == (not k.endswith(",0")) for k, v in th.items())
    V[P + "K2"] = str(max(int(k.split(",")[0]) for k in th))
    V[P + "N2"] = str(d["thm45_N"])
    V[P + "chk2"] = checked(ok, "2001.11368: Theorem 4.5 fails at i = 0 only, corrected holds")
    ev = d["even"]
    ok = all(abs(float(v) - 1 / (int(k) + 1)) < 0.05 * float(t) * 10 for k, vs in ev.items()
             for v, t in zip(vs, ("0.01", "0.001")))
    V[P + "chk3"] = checked(ok, "2001.11368: Section 6.1 constant 1/(k+1)")


# --- 2005.13620: Further q-series identities and conjectures relating false theta functions and characters


STATED_2005_13620 = {"first": [6, 2999, 3000]}


def _h2005_13620_mul(a, b, L):
    from flint import fmpz_poly
    c = [int(x) for x in fmpz_poly(a).mul_low(fmpz_poly(b), L).coeffs()] + [0] * L
    return c[:L]


def _h2005_13620_path(k, N):
    """sum over n in N_0^k of q^{n_1+...+n_k+n_1n_2+...+n_{k-1}n_k}/((q)_{n_1}...(q)_{n_k}) to q^N,
    summing out one variable at a time: F_{j+1}(n) = q^n/(q)_n sum_m q^{nm} F_j(m)."""
    from cue_series import qpochhammer_series
    L = N + 1
    inv = [[int(x) for x in (1 / qpochhammer_series(1, 1, n, prec=L)).coefficients(0, L)]
           for n in range(L)]
    Fj = [[0] * n + inv[n][:L - n] for n in range(L)]
    for _ in range(k - 1):
        new = []
        for n in range(L):
            g = [0] * L
            for m, Fm in enumerate(Fj):
                if n * m > N:
                    break
                for e in range(L - n * m):
                    g[e + n * m] += Fm[e]
            new.append(_h2005_13620_mul([0] * n + inv[n][:L - n], g, L))
        Fj = new
    return [sum(F_[e] for F_ in Fj) for e in range(L)]


def _h2005_13620_prop51(k, N):
    """Proposition 5.1 to q^N: the 2k-fold sum with (q)_{n_j}^2 and ch_W/(q)_oo^{2k} (2k-1 variables)."""
    import itertools
    import math

    from cue_series import qpochhammer_series
    L = N + 1
    inv = [[int(x) for x in (1 / qpochhammer_series(1, 1, n, prec=L)).coefficients(0, L)] for n in range(L)]

    def path(m, power):
        out = [0] * L
        B = int((N / (1 - math.cos(math.pi / (m + 1)))) ** 0.5) + 2
        for ns in itertools.product(range(B), repeat=m):
            e = sum(x * x for x in ns) - sum(ns[j] * ns[j + 1] for j in range(m - 1))
            if e > N:
                continue
            t = [0] * e + [1] + [0] * (N - e)
            for x in ns:
                for _ in range(power):
                    t = _h2005_13620_mul(t, inv[min(x, N)], L)
            out = [a + b for a, b in zip(out, t)]
        return out
    lhs = path(2 * k, 2)
    p = [int(x) for x in (qpochhammer_series(1, 1, prec=L) ** (-2 * k)).coefficients(0, L)]
    return lhs == _h2005_13620_mul(p, path(2 * k - 1, 1), L)


def task_2005_13620() -> dict:
    from cue_series import qpochhammer_series
    N = 150
    H = _h2005_13620_path(8, N)
    L = N + 3                                   # both right-hand sides carry q^{-2}
    qinf = [int(x) for x in qpochhammer_series(1, 1, prec=L).coefficients(0, L)]
    pinv = [int(x) for x in (1 / qpochhammer_series(1, 1, prec=L)).coefficients(0, L)]
    sig = [0] * L
    D = [0] * L
    for d_ in range(1, L):
        for m in range(d_, L, d_):
            sig[m] += d_
            D[m] += 1
    p3 = [int(x) for x in (qpochhammer_series(1, 1, prec=L) ** -3).coefficients(0, L)]
    p4 = [int(x) for x in (qpochhammer_series(1, 1, prec=L) ** -4).coefficients(0, L)]
    conj = _h2005_13620_mul(p3, _h2005_13620_mul([x - (i == 0) for i, x in enumerate(pinv)], sig, L), L)[2:]
    G = [0] * L                                 # G(q) = sum_{n>=0} ((q)_n - (q)_inf)
    for n in range(L):
        qn = [int(x) for x in qpochhammer_series(1, 1, n).coefficients(0, L)] if n else [1]
        qn = (qn + [0] * L)[:L]
        G = [g + a - b for g, a, b in zip(G, qn, qinf)]
    thm = _h2005_13620_mul(p4, [-(i == 0) + qinf[i] + 3 * D[i] - 2 * G[i] for i in range(L)], L)[2:]
    i = next(i for i in range(N + 1) if conj[i] != H[i])
    return {"N": N, "first": [i, H[i], conj[i]], "thm_ok": thm[:N + 1] == H, "head": H[:10],
            "prop51": [_h2005_13620_prop51(k, 24) for k in (1, 2)]}


def values_2005_13620(d, V):
    i, h, c = d["first"]
    V["p2005_13620.e"] = str(i)
    V["p2005_13620.h"] = str(h)
    V["p2005_13620.c"] = str(c) + chk_eq("2005.13620 first failure", d["first"], STATED_2005_13620["first"])
    V["p2005_13620.N"] = str(d["N"])
    V["p2005_13620.chk"] = checked(d["thm_ok"], "2005.13620: H_{A_8} by Theorem 1.1 of 2105.05660")
    V["p2005_13620.pchk"] = checked(all(d["prop51"]), "2005.13620: Proposition 5.1 with (q)_{n_2}^2")


# --- 2105.05660: Graph schemes, graph series, and modularity


def _h2105_05660_mul(a, b, L):
    from flint import fmpz_poly
    c = [int(x) for x in fmpz_poly(a).mul_low(fmpz_poly(b), L).coeffs()] + [0] * L
    return c[:L]


def _h2105_05660_rhs(base, k, shift, N):
    """q^shift (q)_inf^{-k} base, to q^N (base given to q^{N - shift})."""
    from cue_series import qpochhammer_series
    L = N + 1 - shift
    p = [int(x) for x in (qpochhammer_series(1, 1, prec=L) ** (-k)).coefficients(0, L)]
    r = _h2105_05660_mul(base[:L], p, L)
    return ([0] * shift + r)[:N + 1] if shift >= 0 else r[-shift:]


def _h2105_05660_d5_theta(sign, L):
    """(sum_{n,m>=0} - sum_{n,m<0}) (-1)^{n+sign} (n+1)^2 q^{(n^2+3n)/2+3nm+3m^2+4m}, to q^{L-1}."""
    r = [0] * L
    R = 4 * L
    for n in range(-R, R):
        for m in range(-R, R):
            if (n >= 0) != (m >= 0):
                continue
            e = (n * n + 3 * n) // 2 + 3 * n * m + 3 * m * m + 4 * m
            if 0 <= e < L:
                r[e] += (1 if n >= 0 else -1) * (1 if (n + sign) % 2 == 0 else -1) * (n + 1) ** 2
    return r


# (exponent, true coefficient, printed coefficient) at the first failure, from the report
STATED_2105_05660 = {"1.3": [1, 5, 4], "1.4": [1, 8, 7], "1.6": [0, 1, -1], "1.7": [1, 6, 5]}


def _h2105_05660_frac(out, c, e, m, p):
    """out += c q^e/(1-q^m)^p (m >= 1, p = 1 or 2), in place, to the length of out."""
    L = len(out)
    j = 0
    while e + m * j < L:
        out[e + m * j] += c * (j + 1 if p == 2 else 1)
        j += 1


def _h2105_05660_graph(nv, edges, cut, N, base=None):
    """H_Gamma(q) = sum_n q^{sum n_i + sum_{edges} n_i n_j}/prod (q)_{n_i} to q^N. The values on the
    vertex set `cut` are enumerated; the rest of the graph must be a forest, summed by recursion
    over its trees (an edge to a cut vertex u adds n_u to the linear coefficient). The linear
    coefficients are `base` (default all 1)."""
    import itertools

    from cue_series import qpochhammer_series
    L = N + 1
    base = base or [1] * nv
    inv = [[int(x) for x in (1 / qpochhammer_series(1, 1, n, prec=L)).coefficients(0, L)]
           for n in range(L)]
    adj = {v: set() for v in range(nv)}
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    rest = [v for v in range(nv) if v not in cut]
    total = [0] * L

    def tree(v, parent, lin):
        """[F_v(n)]: the sum over the subtree at v with n_v = n, as series."""
        kids = [c for c in adj[v] if c != parent and c not in cut]
        subs = [tree(c, v, lin) for c in kids]
        out = []
        for n in range(L):
            if lin[v] * n > N:
                break
            f = [0] * L
            f[lin[v] * n:] = inv[n][:L - lin[v] * n]
            for S in subs:   # sum_m q^{n m} F_c(m)
                g = [0] * L
                for m, Fm in enumerate(S):
                    sh = n * m
                    if sh > N:
                        break
                    for e in range(L - sh):
                        g[e + sh] += Fm[e]
                f = _h2105_05660_mul(f, g, L)
            out.append(f)
        return out

    for vals in itertools.product(range(L), repeat=len(cut)):
        nu = dict(zip(cut, vals))
        e0 = sum(base[u] * nu[u] for u in cut) + sum(nu[a] * nu[b] for a, b in edges if a in nu and b in nu)
        if e0 > N:
            continue
        w = [0] * L
        w[e0:] = [1] + [0] * (N - e0)
        for u in cut:
            w = _h2105_05660_mul(w, inv[nu[u]], L)
        lin = {v: base[v] + sum(nu[u] for u in adj[v] if u in nu) for v in rest}
        seen = set()
        for r in rest:
            if r in seen:
                continue
            stack = [r]
            while stack:
                x = stack.pop()
                seen.add(x)
                stack += [y for y in adj[x] if y not in cut and y not in seen]
            T = tree(r, None, lin)
            s = [0] * L
            for Fn in T:
                s = [x + y for x, y in zip(s, Fn)]
            w = _h2105_05660_mul(w, s, L)
        total = [x + y for x, y in zip(total, w)]
    return total


def task_2105_05660() -> dict:
    def sig(k, L):
        r = [0] * L
        for d in range(1, L):
            for m in range(d, L, d):
                r[m] += d ** k
        return r
    out = {}
    # (equation, graph, cut set, N, base series, printed exponent, corrected exponent, shift)
    cases = [("1.3", 5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)], [0], 60, 1, 1, 2),
             ("1.4", 8, [(0, 1), (0, 4), (0, 5), (1, 2), (1, 6), (2, 3), (2, 5), (3, 4), (5, 7), (6, 7)],
              [0, 2], 60, 2, 2, 3),
             ("1.7", 6, [(0, 1), (0, 2), (0, 3), (1, 4), (2, 5)], [], 60, 1, 2, 3)]
    for eq, nv, edges, cut, N, sk, kp, kc in cases:
        H = _h2105_05660_graph(nv, edges, cut, N)
        base = sig(sk, N + 2)
        pr = _h2105_05660_rhs(base, kp, -1, N)
        co = _h2105_05660_rhs(base, kc, -1, N)
        i = next(i for i in range(N + 1) if pr[i] != H[i])
        out[eq] = {"N": N, "ok": co == H, "first": i, "vals": [H[i], pr[i]]}
    N = 60
    H = _h2105_05660_graph(5, [(0, 1), (0, 2), (0, 3), (3, 4)], [], N)
    pr = _h2105_05660_rhs(_h2105_05660_d5_theta(1, N + 1), 5, 0, N)
    co = _h2105_05660_rhs(_h2105_05660_d5_theta(0, N + 1), 5, 0, N)
    i = next(i for i in range(N + 1) if pr[i] != H[i])
    out["1.6"] = {"N": N, "ok": co == H, "first": i, "vals": [H[i], pr[i]], "neg": pr == [-x for x in H]}
    from cue_series import qpochhammer_series
    N = 40
    L = N + 3
    qinf = [int(x) for x in qpochhammer_series(1, 1, prec=L).coefficients(0, L)]
    sg = sig(1, L)

    def first(a, b):
        return next((i for i in range(N + 1) if a[i] != b[i]), None)
    # Corollary 1.2: q (1-q) (q)_oo^4 H_{A_7}(q) is the false theta series of the Remark after Theorem 1.1
    H = _h2105_05660_graph(7, [(j, j + 1) for j in range(6)], [], N)
    lhs = [0] + _h2105_05660_mul(_h2105_05660_mul([1, -1], H, N + 1),
                                 [int(x) for x in (qpochhammer_series(1, 1, prec=N + 1) ** 4).coefficients(0, N + 1)],
                                 N + 1)[:N]
    bos = [0] * (N + 1)
    for n in range(-N, N + 1):
        e = (3 * n * n + n) // 2
        if n and e <= N:
            bos[e] += (-1) ** n * ((-3 * n + 1) if n > 0 else (3 * n + 2))
    import mpmath as mp
    mp.mp.dps = 30
    t = mp.mpf("0.05")
    qq = mp.exp(-t)
    bt = mp.fsum((-1) ** n * ((-3 * n + 1) if n > 0 else (3 * n + 2)) * qq ** ((3 * n * n + n) // 2)
                 for n in range(-400, 401) if n)
    out["A7"] = {"N": N, "ok": lhs == bos, "q4": mp.nstr(abs(bt), 5), "q3": mp.nstr(abs(bt / mp.qp(qq)), 5)}
    # Proposition 4.2, third identity
    H = _h2105_05660_graph(5, [(0, 1), (0, 4), (1, 2), (2, 3), (3, 4)], [0], N, base=[1, 2, 1, 1, 2])
    pr = _h2105_05660_rhs([s - (i >= 1) for i, s in enumerate(sg)], 2, -2, N)
    co = _h2105_05660_rhs([s - i for i, s in enumerate(sg)], 2, -2, N)
    out["4.2"] = {"N": N, "ok": co == H, "first": first(pr, H)}
    # Proposition 5.1: H_{D_4}
    H = _h2105_05660_graph(4, [(0, 1), (0, 2), (0, 3)], [], N)
    I1, I2 = [0] * L, [0] * L
    for n in range(1, L):
        s = (-1) ** (n + 1)
        if n * (3 * n + 1) // 2 < L:
            _h2105_05660_frac(I1, s, n * (3 * n + 1) // 2, n, 2)
        _h2105_05660_frac(I1, s, n * (3 * n - 1) // 2 + 2 * n, n, 2)       # the term -n
        if n * (n + 1) // 2 < L:
            _h2105_05660_frac(I2, s * n, n * (n + 1) // 2, n, 1)
            _h2105_05660_frac(I2, s * n, n * (n + 1) // 2, n, 1)           # the term -n: the same
    pr = _h2105_05660_rhs([a + s + b for a, s, b in zip(I1, sg, I2)], 4, -1, N)
    co = _h2105_05660_rhs([a - s + b for a, s, b in zip(I1, sg, I2)], 4, -1, N)
    U = [0] * L                                     # U(1; q) = sum q^{n+1} (q)_n^2
    for n in range(L - 1):
        qn = [int(x) for x in (qpochhammer_series(1, 1, n, prec=L) ** 2).coefficients(0, L)]
        U = [u + (qn[i - n - 1] if i > n else 0) for i, u in enumerate(U)]
    out["5.1"] = {"N": N, "ok": co == H and _h2105_05660_rhs(U, 3, -1, N) == H, "first": first(pr, H)}
    # Section 8.4: H_{T_2}, printed exponent and the tree of the picture (n_5 n_7 for n_3 n_5)
    printed = [(0, 5), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4)]
    tree = [(0, 5), (1, 3), (1, 4), (1, 5), (2, 3), (4, 6)]
    Hp = _h2105_05660_graph(7, printed, [1], N)
    Ht = _h2105_05660_graph(7, tree, [], N)
    b = [0] * (N + 1)
    for n in range(N + 1):
        qn = [int(x) for x in qpochhammer_series(1, 1, n, prec=N + 1).coefficients(0, N + 1)] if n else [1] + [0] * N
        for i in range(n, N + 1):
            b[i] += (n + 1) * (n + 2) // 2 * qn[i - n]
    r = _h2105_05660_rhs(b, 4, 0, N)
    out["T2"] = {"N": N, "ok": Ht == r, "first": first(Hp, r)}
    # Section 9: the 4-cycle
    H = _h2105_05660_graph(4, [(0, 1), (1, 2), (2, 3), (3, 0)], [0], N)
    b = [0] * L
    for n in range(1, L):
        for m in range(1, L):
            if n * m >= L:
                break
            c = [int(x) for x in (1 / qpochhammer_series(1, 1, n + m - 1, prec=L)).coefficients(0, L)]
            for i in range(n * m, L):
                b[i] += c[i - n * m]
    out["C4"] = {"N": N, "ok": _h2105_05660_rhs(b, 1, -1, N) == H, "first": first(_h2105_05660_rhs(b, 1, 0, N), H)}
    return out


def values_2105_05660(d, V):
    eqs = ["1.3", "1.4", "1.6", "1.7"]
    for e in eqs:
        V[f"p2105_05660.f{e.replace('.', '')}"] = str(d[e]["first"]) + chk_eq(
            f"2105.05660 ({e}) first failure", [d[e]["first"], *d[e]["vals"]], STATED_2105_05660[e])
    V["p2105_05660.N"] = str(min(d[e]["N"] for e in eqs))
    V["p2105_05660.chk"] = checked(all(d[e]["ok"] for e in eqs) and d["1.6"]["neg"],
                                   "2105.05660: (1.3), (1.4), (1.6), (1.7) corrected")
    a = d["A7"]
    V["p2105_05660.a7chk"] = checked(a["ok"] and float(a["q4"]) < 1 and float(a["q3"]) > 1e10,
                                     "2105.05660: Corollary 1.2 normalization of H_{A_7}")
    V["p2105_05660.p42chk"] = checked(d["4.2"]["ok"] and d["4.2"]["first"] is not None,
                                      "2105.05660: Proposition 4.2, third identity")
    V["p2105_05660.p51chk"] = checked(d["5.1"]["ok"] and d["5.1"]["first"] is not None,
                                      "2105.05660: Proposition 5.1, sign of the E_2 term")
    V["p2105_05660.NT"] = str(d["T2"]["N"])
    V["p2105_05660.t2chk"] = checked(d["T2"]["ok"] and d["T2"]["first"] is not None, "2105.05660: H_{T_2}")
    V["p2105_05660.NC"] = str(d["C4"]["N"])
    V["p2105_05660.c4chk"] = checked(d["C4"]["ok"] and d["C4"]["first"] == 0, "2105.05660: the 4-cycle series")


# =============================================================================
# The registry of tasks, in the order of the papers
# =============================================================================

PAPERS = ["1306.1521", "1311.3680", "1402.5098", "1404.1883", "1406.5458", "1408.5061", "1408.5395", "1501.06843", "1504.05120", "1505.06467", "1506.05344", "1506.05354", "1601.06671", "1601.06674", "1608.08132", "1612.08219", "1706.00521", "1711.07288", "1803.02573", "1805.11319", "1806.03217", "1809.06089", "1812.03709", "1907.01236", "1910.03036", "1910.10790", "2001.11368", "2005.13620", "2105.05660"]


def _ident(paper):
    return paper.replace(".", "_")


def task_funcs(paper):
    """The task function of a paper and the helpers whose source keys its cache."""
    g = globals()
    i = _ident(paper)
    fns = [g[f"task_{i}"]] + [g[k] for k in sorted(g) if k.startswith(f"_h{i}_") and callable(g[k])]
    return fns + [qs]


def task_key(paper: str) -> str:
    h_ = hashlib.sha1(f"{VERSION}:{paper}".encode())
    for f in LIBRARY:
        h_.update(f.encode())
        h_.update((ROOT / f).read_bytes())
    for fn in task_funcs(paper):
        h_.update(inspect.getsource(fn).encode())
    return h_.hexdigest()


def run_task(paper):
    t0 = time.perf_counter()
    out = globals()[f"task_{_ident(paper)}"]()
    out["_seconds"] = round(time.perf_counter() - t0, 1)
    return out


def start_task(name):
    out = tempfile.NamedTemporaryFile(suffix=".json", delete=False).name
    cmd = [sys.executable, str(Path(__file__).resolve()), "--task", name, "--json", out]
    log = open(out + ".log", "w")
    proc = subprocess.Popen(cmd, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, text=True)
    return proc, out, log


def compute(recompute: bool, jobs: int, only=()) -> dict:
    cache = json.loads(CACHE.read_text()) if CACHE.exists() else {}
    tasks = cache.get("tasks", {})
    tasks = {k: v for k, v in tasks.items() if k in PAPERS}
    t0 = time.perf_counter()
    keys = {n: task_key(n) for n in PAPERS}
    todo = [n for n in PAPERS if recompute or n in only or tasks.get(n, {}).get("key") != keys[n]]
    if not todo:
        return cache
    # the long tasks first
    todo.sort(key=lambda n: -tasks.get(n, {}).get("wall", 1e9))
    print(f"computing: {', '.join(todo)}", flush=True)
    pending, running = list(todo), {}
    while pending or running:
        while pending and len(running) < jobs:
            name = pending.pop(0)
            running[name] = (*start_task(name), time.perf_counter())
        for name in list(running):
            proc, out, log, ts = running[name]
            if proc.poll() is None:
                continue
            log.close()
            if proc.returncode != 0:
                print(Path(out + ".log").read_text()[-3000:])
                raise SystemExit(f"task {name} failed")
            tasks[name] = {"key": keys[name], "data": json.loads(Path(out).read_text()),
                           "wall": round(time.perf_counter() - ts, 1)}
            Path(out).unlink()
            Path(out + ".log").unlink()
            del running[name]
            print(f"  task {name}: {tasks[name]['wall']} s", flush=True)
            cache["tasks"] = tasks
            CACHE.write_text(json.dumps(cache, indent=1, default=str) + "\n")
        time.sleep(0.2)
    cache["tasks"] = tasks
    cache["last_compute"] = round(time.perf_counter() - t0, 1)
    CACHE.write_text(json.dumps(cache, indent=1, default=str) + "\n")
    return cache


# --- end of the computations ---


# =============================================================================
# LaTeX helpers
# =============================================================================

if "--task" not in sys.argv:  # the task processes do not need the LaTeX helpers
    sys.path.insert(0, str(ARTICLE))
    import make_modular_equations as mme  # noqa: E402

    mme.WIDTHS = ARTICLE / "errata_widths.json"  # keep the other sections' caches apart
FLAGS: list[str] = []
NOTES: list[str] = []  # discrepancies in the reports that do not affect the article


def flag(msg):
    FLAGS.append(msg)
    return " \\textbf{[CHECK]}"


def checked(ok, what):
    """'' if a recomputed check passed, else a [CHECK]."""
    return "" if ok else flag(f"check failed: {what}")


def chk_eq(key, computed, stated):
    """'' if the value stated in the summary or a report agrees, else a [CHECK]."""
    if stated is None or computed == stated:
        return ""
    return flag(f"{key}: stated {stated!r}, computed {computed!r}")


def frac_tex(x):
    x = F(x)
    if x.denominator == 1:
        return str(x.numerator)
    return ("-" if x < 0 else "") + f"{abs(x.numerator)}/{x.denominator}"


def group_digits(n):
    """10746012494 -> '10\\,746\\,012\\,494'."""
    s = str(abs(int(n)))
    out = []
    while len(s) > 3:
        out.insert(0, s[-3:])
        s = s[:-3]
    out.insert(0, s)
    return ("-" if int(n) < 0 else "") + "\\,".join(out)


def sci(x, d=2):
    """A number as a\\cdot10^{e} with d significant digits (a string or float)."""
    import mpmath
    x = mpmath.mpf(x)
    if x == 0:
        return "0"
    e = int(mpmath.floor(mpmath.log10(abs(x))))
    a = x / mpmath.mpf(10) ** e
    if abs(round(float(a), d - 1)) >= 10:
        e += 1
        a /= 10
    s = f"{float(a):.{d - 1}f}"
    return s if e == 0 else f"{s}\\cdot10^{{{e}}}"


def parse_statement_papers():
    """The arXiv ids of the rows of the table of the first 23 errors in statements."""
    text = SUMMARY.read_text()
    part = text[text.index("## The first 23 errors in statements"):text.index("## Counts by paper")]
    return [mt.group(1) for mt in re.finditer(r"^\| (\d{4}\.\d{4,5}) \|", part, re.M)]


# =============================================================================
# Rendering
# =============================================================================


def cite_key(paper):
    return {"1601.06671": "JSOverpartition", "1601.06674": "JSM2"}.get(paper, "JS" + paper.replace(".", ""))


def values(data, V):
    for p in PAPERS:
        globals()[f"values_{_ident(p)}"](data["tasks"][p]["data"], V)
    stated = set(parse_statement_papers())
    if not stated <= set(PAPERS):  # every paper of the summary's table has an entry here
        flag(f"papers with errors in statements: summary {sorted(stated)}, here {sorted(PAPERS)}")


# Values of entries the author judged typographical and removed from the section. They are
# still computed and checked (a failed check is still flagged), but not printed.
NOT_PRINTED = {
    "p2105_05660.NC", "p2105_05660.c4chk", "p2001_11368.chk3", "p1910_10790.cchk", "p1910_03036.pchk", "p1805_11319.hbk", "p1805_11319.hbh", "p1805_11319.hbb", "p1805_11319.hbchk", "p1706_00521.pkchk", "p1505_06467.N3", "p1505_06467.chk3", "p1505_06467.chk1", "p1504_05120.hN", "p1504_05120.chk5", "p1501_06843.orchk",  # not a statement: inside a proof or prose (judged out of scope)
    "p1910_03036.emchk", "p1907_01236.tchk", "p1812_03709.lemchk", "p1812_03709.defchk", "p1812_03709.chk", "p1805_11319.radchk", "p1805_11319.hrchk", "p1601_06671.kleinchk", "p1408_5061.psi",  # misstated standard definitions or classical formulas (judged trivial)
    "p1402_5098.thm31N", "p1402_5098.thm31",  # 1402.5098 Theorem 3.1 (judged trivial)
    "p1311_3680.N", "p1311_3680.chk", "p1311_3680.spt8", "p1311_3680.spt8chk",
    "p1402_5098.pbar", "p1402_5098.pbartwo", "p1404_1883.momN", "p1404_1883.momchk",
    "p1404_1883.momeq", "p1406_5458.chk", "p1501_06843.a57chk", "p1501_06843.m2spt6",
    "p1504_05120.Nc", "p1504_05120.chk2", "p1504_05120.chk3", "p1504_05120.chk4",
    "p1504_05120.chk6", "p1505_06467.N2", "p1505_06467.chk2", "p1505_06467.first",
    "p1601_06671.N", "p1601_06671.chk", "p1608_08132.y4chk", "p1803_02573.chk",
    "p1809_06089.chk2", "p1809_06089.chk3", "p2005_13620.pchk",
}


def render(data):
    V = {}
    values(data, V)
    tex = TEMPLATE.read_text()
    tex = "\n".join(ln for ln in tex.split("\n") if not ln.startswith("%%"))
    tex = "% Generated by article/make_errata_section.py from errata_template.tex;" \
          " do not edit by hand.\n" + tex.lstrip("\n")
    used = set()

    def sub(mt):
        # <<!name>>: a value that is computed and checked but not printed
        used.add(mt.group(2))
        return "" if mt.group(1) else V[mt.group(2)]

    tex = re.sub(r"<<(!?)([\w.]+)>>", sub, tex)
    assert "<<" not in tex, re.findall(r"<<.*?>>", tex)
    unused = set(V) - used
    assert unused == NOT_PRINTED, (unused - NOT_PRINTED, NOT_PRINTED - unused)
    assert not any("[CHECK]" in V[k] for k in NOT_PRINTED)
    return compress_displays(tex)


def compress_displays(tex):
    """mme.compress_displays, for displays whose lines end with \\\\* (no page break
    there) as well: a display that fits on one line becomes one, and the others keep
    their \\\\*."""
    starred = [b for b in mme.ALIGN_RE.findall(tex) if "\\\\*" in b]
    tex, n = mme.compress_displays(tex.replace("\\\\*", "\\\\"))
    for b in starred:
        tex = tex.replace(b.replace("\\\\*", "\\\\"), b)
    return tex, n


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--recompute", action="store_true", help="recompute everything")
    ap.add_argument("--only", default="", help="recompute these tasks (comma separated arXiv ids)")
    ap.add_argument("--jobs", type=int, default=8, help="parallel processes")
    ap.add_argument("--compute-only", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("--task", help=argparse.SUPPRESS)
    ap.add_argument("--json", help=argparse.SUPPRESS)
    args = ap.parse_args()
    if args.task:
        Path(args.json).write_text(json.dumps(run_task(args.task), default=str))
        return
    t0 = time.perf_counter()
    data = compute(args.recompute, args.jobs, [x for x in args.only.split(",") if x])
    if args.compute_only:
        print(f"computed in {time.perf_counter() - t0:.1f} s")
        return
    tex, n = render(data)
    # the separate document cannot \ref into the article: use the article's numbers
    tex = mme.resolve_article_refs(tex, tex)
    OUT.write_text(tex)
    print(f"wrote {OUT.relative_to(ROOT)}")
    print(f"displays put on one line: {n}")
    print("computation times (s): " + ", ".join(f"{k} {v['wall']}" for k, v in data["tasks"].items()))
    if FLAGS:
        print("FLAGGED [CHECK]:")
        for f in FLAGS:
            print("  " + f)
    else:
        print("all checks passed")
    for n_ in NOTES:
        print("NOTE (report): " + n_)
    print(f"total run time {time.perf_counter() - t0:.1f} s")


if __name__ == "__main__":
    main()
