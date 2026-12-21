"""Write the article's section on the circle method and Appendix G.

Run from the repository root:

    .venv/bin/python article/make_circle_section.py              # from the cache
    .venv/bin/python article/make_circle_section.py --recompute  # recompute everything

The prose is in article/circle_template.tex. Every number in it, and every number and
table of Appendix G, is a placeholder <<name>> or is written here. Nothing is copied
from CIRCLE_METHOD.md or circle_method/*.md: the values are recomputed by this script,
with the library functions of the scripts in scripts/circle/ (imported, never run as
programs) or with code written here. Where a write-up states a value, the recomputed
value is compared with it, and a mismatch is printed and marked [CHECK] in the LaTeX.

The computations run as separate processes, in parallel:

* dyson:   partial sums of the exact formula for Dyson's rank at roots of unity
           (rank_composite/verify.py's evaluator), and an independent implementation of
           the closed form T_k(n) as typeset, compared with rank_composite/rc.py;
* m2:      partial sums for the overpartition M2-rank modulo odd c
           (overpartition_rank/fast.py), against exact counts (overpartition_rank/data_mod.py);
* rank:    partial sums for N(m, n) (rank_exact/exact_formula.py), and an exact check of
           the decomposition of N(m, n) and of the generating function of the rank;
* cesana:  partial sums for Cesana's a_{j,N}(n) (rank_exact/family/family.py);
* spt:     the transcendental formulas for the overpartition spt functions, an exact check
           of the elementary formulas, and a check of the multiplier identity;
* bcc:     partial sums for the Bringmann--Cossaboom--Craig function
           (bcc/exact_formula.py), Watson's relation and the cancellation lemma.

Each task's result is cached in article/circle_data.json under a key made from the
source of the task (its function in this file and its helpers) and the scripts it
imports. Display widths are measured in TeX with make_modular_equations.measure (cache
article/circle_widths.json).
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
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CS = ROOT / "scripts" / "circle"
ARTICLE = ROOT / "article"
TEMPLATE = ARTICLE / "circle_template.tex"
OUT = ARTICLE / "sections" / "circle.tex"
SUPP = ARTICLE / "sections" / "circle_tables.tex"
CACHE = ARTICLE / "circle_data.json"

VERSION = 1  # bump to invalidate the cache after changing a computation

# the cases of Appendix G
DYSON_FR = [(1, 8), (3, 8), (1, 9), (4, 9), (1, 10), (3, 10), (1, 12), (5, 12), (1, 14), (1, 15), (1, 16),
            (1, 46)]
DYSON_N = 2000
DYSON_K = (10, 100, 1000)
DYSON_CHECK = dict(us=(5, 7, 8, 9, 10, 12, 18, 46), K=30, ns=(1, 7))
M2_C = (3, 5, 7)
M2_N = 1000
M2_K = (10, 100, 300)
RANK_CASES = [(0, 100), (0, 600), (1, 300), (2, 300), (5, 100), (5, 600)]
RANK_K = (10, 50, 300)
RANK_CHECK = dict(M=12, N=300, Nbrute=30)
CESANA_CASES = [(24, 1, 400), (24, 12, 400), (24, 23, 100), (24, 5, 0), (54, 1, 400), (54, 27, 200),
                (54, 53, 400), (96, 4, 300), (150, 25, 100)]
CESANA_K = (10, 50, 300)
SPT_N = (10, 100, 300, 600)
SPT_K = (10**3, 10**4, 10**5)
SPT_CHECK = dict(N=1000, kmax=200)
BCC_N = (50, 201, 500, 1001, 2000, 2001)
BCC_K = (10, 40, 160)
BCC_CHECK = dict(N=1500, kmax=400)

# the scripts each task imports (their contents key the cache)
SCRIPTS = {
    "dyson": ["rank_composite/rc.py", "rank_composite/verify.py"],
    "m2": ["overpartition_rank/fast.py", "overpartition_rank/data_mod.py"],
    "rank": ["rank_exact/exact_formula.py", "rank_exact/decomposition.py", "rank_exact/rank_data.py"],
    "cesana": ["rank_exact/family/family.py"],
    "spt": ["overpartition_spt/series.py", "overpartition_spt/rootsums.py"],
    "bcc": ["bcc/exact_formula.py", "bcc/common.py"],
}


def _path(sub: str):
    p = str(CS / sub)
    if p not in sys.path:
        sys.path.insert(0, p)


def _s(x, n=25):
    """An mpmath number as a string."""
    import mpmath as mp
    return mp.nstr(x, n)


# =============================================================================
# The tasks
# =============================================================================


def _dyson_omega(h, k, mp):
    """omega_{h,k} = e^{pi i s(h,k)}, with s(h,k) by reciprocity (written here)."""
    from fractions import Fraction
    h %= k
    s, sg, a, b = Fraction(0), 1, h, k
    while a:
        s += sg * (Fraction(-1, 4) + (Fraction(a, b) + Fraction(b, a) + Fraction(1, a * b)) / 12)
        sg, a, b = -sg, b % a, a
    return mp.expjpi(mp.mpf(s.numerator) / s.denominator)


def _dyson_T(l, u, n, k, mp):
    """T_k(n) of Theorem (Dyson's rank), implemented from the statement as typeset."""
    from fractions import Fraction
    from math import gcd
    al = Fraction(l, u)
    s = mp.sin(mp.pi * l / u)
    beta = (k * al) % 1
    hs = [h for h in range(k) if gcd(h, k) == 1]
    X = mp.sqrt(24 * n - 1)

    def nuj(h, M):
        if k == 1:
            return 0, -M
        nu = (pow(h, -1, k) * M) % k
        return nu, (h * nu - M) // k

    def e(x):
        return mp.expjpi(2 * mp.mpf(x.numerator) / x.denominator)

    tot = mp.mpc(0)
    if beta == 0:
        M = int(k * al)
        B = mp.mpc(0)
        for h in hs:
            nu, j = nuj(h, M)
            B += (_dyson_omega(h, k, mp) * e(Fraction(-n * h, k)) * (-1) ** (nu + j)
                  * e(Fraction(3 * h * nu * nu, 2 * k)) / mp.sin(mp.pi * nu / k))
        tot += 1j * B * mp.sinh(mp.pi * X / (6 * k))
    if 0 < beta < Fraction(1, 6) or beta > Fraction(5, 6):
        t, sig = (beta, -1) if beta < Fraction(1, 6) else (1 - beta, 1)
        M = t + sig * k * al
        assert M.denominator == 1
        M = int(M)
        r = 0
        while True:
            d = (36 * t * t - 12 * (2 * r + 1) * t + 1) / 24
            if d <= 0:
                break
            D = mp.mpc(0)
            for h in hs:
                nu, j = nuj(h, M)
                D += (_dyson_omega(h, k, mp) * e(Fraction(-n * h, k)) * (-1) ** (nu + j)
                      * e(Fraction(3 * h * nu * nu - (2 * r + 1) * nu, 2 * k)))
            tot += -2 * sig * D * mp.sinh(mp.pi * mp.sqrt(24 * mp.mpf(d.numerator) / d.denominator) * X / (6 * k))
            r += 1
    return 4 * mp.sqrt(3) * s / mp.sqrt(k * (24 * n - 1)) * tot


def task_dyson() -> dict:
    _path("rank_composite")
    import math

    import mpmath as mp
    import rc
    from verify import run

    out = {"rows": {}}
    for l, u in DYSON_FR:
        _, _, res = run((l, u, max(DYSON_K), [DYSON_N]))
        r = res[DYSON_N]
        out["rows"][f"{l}/{u}"] = {"A": r["A"], "err": {K: r["err"][K] for K in DYSON_K}, "imag": r["imag"]}
    # the closed form as typeset, against rc.kterm
    mp.mp.dps = 30
    worst, count = 0.0, 0
    for u in DYSON_CHECK["us"]:
        for l in range(1, u):
            if math.gcd(l, u) != 1:
                continue
            for n in DYSON_CHECK["ns"]:
                for k in range(1, DYSON_CHECK["K"] + 1):
                    a, b = rc.kterm(l, u, n, k, mp)
                    t = _dyson_T(l, u, n, k, mp)
                    worst = max(worst, float(abs(t - mp.mpc(a, b)) / max(1, abs(t))))
                    count += 1
    out["tcheck"] = {"worst": worst, "count": count}
    return out


def task_m2() -> dict:
    _path("overpartition_rank")
    from fractions import Fraction as Fr
    from math import gcd

    import mpmath as mpm
    from data_mod import m2_mod
    from fast import dedekind_fast, e, fm, kth_term_fast
    from mpmath import mp, mpc, mpf, pi, sqrt

    mp.dps = 70
    n = M2_N

    def zuck(k):
        """k-th term of Zuckerman's series for pbar(n) (odd k)."""
        if k % 2 == 0:
            return mpf(0)
        s = mpc(0)
        for h in range(k):
            if gcd(h, k) == 1:
                w = mpm.expjpi(2 * fm(dedekind_fast(h, k)) - fm(dedekind_fast(2 * h, k)))
                s += w * e(Fr(-n * h, k))
        x = pi * sqrt(n) / k
        # d/dn [sinh(pi sqrt(n)/k)/sqrt(n)]
        der = (mpm.cosh(x) * pi / (2 * k) / n) - mpm.sinh(x) / (2 * mpf(n) ** 1.5)
        return (sqrt(k) / (2 * pi) * s * der).real

    out = {"rows": {}}
    for c in M2_C:
        pb, ex = m2_mod(c, n)
        acc = {j: mpc(0) for j in range(1, c)}
        accp = mpf(0)
        part = {}
        for k in range(1, max(M2_K) + 1):
            for j in range(1, c):
                acc[j] += kth_term_fast(Fr(j, c), k, n)
            accp += zuck(k)
            if k in M2_K:
                part[k] = (accp, dict(acc))
        for a in range(c // 2 + 1):
            errs = {}
            for K, (pz, ac) in part.items():
                val = pz / c
                for j in range(1, c):
                    zj = e(Fr(j, c))
                    val += 2 / mpf(c) * (e(Fr(-a * j, c)) * (1 - zj) / (1 + zj) * ac[j]).real
                errs[K] = float(val - ex[n][a])
            out["rows"][f"{c},{a}"] = {"exact": str(ex[n][a]), "err": errs}
        out[f"pbar{c}"] = str(pb[n])
    return out


def _rank_checks():
    """The decomposition of N(m,n) (Theorem on the rank at a fixed value), exactly; the
    displayed examples; and the Atkin--Swinnerton-Dyer generating function against a
    direct count of ranks."""
    from fractions import Fraction
    M, Nn, Nb = RANK_CHECK["M"], RANK_CHECK["N"], RANK_CHECK["Nbrute"]
    top = Nn + 4 * M + 20
    p = [1] + [0] * top
    for i in range(1, top + 1):
        for j in range(i, top + 1):
            p[j] += p[j - i]

    def P(x):
        return p[x] if x >= 0 else 0

    def Nasd(m, n):  # from the generating function (1/(q)_oo) sum (-1)^{k-1} q^{k(3k-1)/2+mk}(1-q^k)
        s, k = 0, 1
        while k * (3 * k - 1) // 2 + m * k <= n:
            s += (-1) ** (k - 1) * (P(n - k * (3 * k - 1) // 2 - m * k) - P(n - k * (3 * k + 1) // 2 - m * k))
            k += 1
        return s

    def chi(a, nu):
        return (1 if ((nu - a) // 6 - 1) % 2 == 0 else -1) if (nu - a) % 6 == 0 else 0

    def psi(a, nu):
        return Fraction(chi(a, nu) - chi(a, -nu), 2)

    def alpha(f, nh24):
        """coefficient of q^{nh} in Psi[f]/eta, 24*nh = nh24: sum_{nu>=1} f(nu) p((nh24+1-nu^2)/24)."""
        s, nu = Fraction(0), 1
        while nu * nu <= nh24 + 1:
            v = f(nu)
            if v:
                assert (nh24 + 1 - nu * nu) % 24 == 0
                s += v * P((nh24 + 1 - nu * nu) // 24)
            nu += 1
        return s

    ok = True
    for m in range(M + 1):
        for n in range(1, Nn + 1):
            tot = Fraction(0)
            for a, sa in ((2 * m - 1, 1), (2 * m + 1, -1)):
                tot += sa * alpha(lambda nu: psi(a, nu), 24 * n + a * a - 1)
                j = 0
                while 6 * j < a:
                    tot += sa * (-1) ** j * P(n + j * (a - 3 * j) // 2)
                    j += 1
            ok &= tot == Nasd(m, n)

    def psi1(nu):
        return (0 if nu % 3 == 0 else [0, 1, 0, -1][nu % 4])

    def psi3(nu):
        return [0, 1, 0, -1][(nu // 3) % 4] if nu % 3 == 0 else 0

    ex = True
    for n in range(1, Nn + 1):
        a1 = alpha(psi1, 24 * n)
        ex &= Nasd(0, n) == a1 - P(n)
        ex &= Nasd(1, n) == alpha(psi3, 24 * n + 8) - a1 / 2
        ex &= Nasd(2, n) == alpha(psi1, 24 * (n + 1)) / 2 - alpha(psi3, 24 * n + 8)
    # the generating function against ranks counted directly
    gf = True

    def parts(n, mx):
        if n == 0:
            yield []
            return
        for f in range(min(n, mx), 0, -1):
            for rest in parts(n - f, f):
                yield [f] + rest

    for n in range(1, Nb + 1):
        cnt = {}
        for lam in parts(n, n):
            r = lam[0] - len(lam)
            cnt[r] = cnt.get(r, 0) + 1
        for m in range(0, n + 1):
            gf &= cnt.get(m, 0) == Nasd(m, n)
    return {"ok": ok, "examples": ex, "gf": gf}


def task_rank() -> dict:
    _path("rank_exact")
    import mpmath as mp
    from exact_formula import N_terms
    from rank_data import N

    out = {"rows": {}}
    for m, n in RANK_CASES:
        s = mp.mpf(0)
        errs = {}
        exact = N(m, n)
        for k in range(1, max(RANK_K) + 1):
            s += N_terms(m, n, k)
            if k in RANK_K:
                errs[k] = float(s - exact)
        out["rows"][f"{m},{n}"] = {"exact": str(exact), "err": errs}
    out["check"] = _rank_checks()
    return out


def task_cesana() -> dict:
    _path("rank_exact/family")
    import family as fam

    out = {"rows": {}}
    for N, j, n in CESANA_CASES:
        psi = fam.cesana_psi(j, N)
        nh = fam.cesana_nhat(j, N, n)
        ex = fam.exact_coef(N, psi, "false", nh)
        ps = fam.partial_sums(N, psi, "false", nh, list(CESANA_K))
        out["rows"][f"{N},{j},{n}"] = {"exact": str(ex), "err": {K: float(v - ex) for K, v in ps.items()}}
    return out


def _spt_checks():
    """Theorem (elementary formulas) exactly for n <= N, and the multiplier identity
    omega_{h,k}^2/omega_{2h,k} = conj(eps_k) (h/k) e(16^{-1} h^{-1}/k) for odd k < kmax."""
    import cmath
    import math
    from fractions import Fraction

    from series import hurwitz, overpartition_rank_diff, pbar, pdo, sigma, spt_family
    from sympy import jacobi_symbol

    Nn = SPT_CHECK["N"]
    P, Q, fam, ab = pbar(Nn), pdo(Nn), spt_family(Nn), overpartition_rank_diff(Nn)
    r3 = [0] * (Nn + 1)
    sq = [i * i for i in range(int(Nn ** 0.5) + 1)]
    for a in range(-len(sq) + 1, len(sq)):
        for b in range(-len(sq) + 1, len(sq)):
            for c in range(-len(sq) + 1, len(sq)):
                t = a * a + b * b + c * c
                if t <= Nn:
                    r3[t] += 1
    ok = True
    for n in range(1, Nn + 1):
        eps = (-1) ** n * (2 * hurwitz(n) + Fraction(r3[n], 24))
        po = Fraction(P[n] - ab[n], 2)
        conv = lambda L: sum(sigma(k) * L[n - 2 * k] for k in range(1, n // 2 + 1))  # noqa: E731
        ok &= fam["sptbar2"][n] == po / 4 == Fraction(P[n], 8) + eps
        ok &= fam["sptbar1"][n] == eps + (Fraction(n, 2) + Fraction(1, 8)) * P[n] - 3 * conv(P)
        ok &= fam["sptbar"][n] == 2 * eps + (Fraction(n, 2) + Fraction(1, 4)) * P[n] - 3 * conv(P)
        ok &= fam["M2spt"][n] == (-1) ** n * hurwitz(8 * n - 1) + n * Q[n] - 3 * conv(Q)
        ok &= po % 4 == 0

    def omega(h, k):
        h %= k
        s, sg, a, b = Fraction(0), 1, h, k
        while a:
            s += sg * (Fraction(-1, 4) + (Fraction(a, b) + Fraction(b, a) + Fraction(1, a * b)) / 12)
            sg, a, b = -sg, b % a, a
        return cmath.exp(1j * math.pi * float(s))

    worst = 0.0
    for k in range(1, SPT_CHECK["kmax"], 2):
        epsk = 1 if k % 4 == 1 else 1j
        for h in range(k):
            if math.gcd(h, k) != 1:
                continue
            lhs = omega(h, k) ** 2 / omega(2 * h, k)
            hb = pow(h, -1, k) if k > 1 else 0
            i16 = pow(16, -1, k) if k > 1 else 0
            rhs = epsk.conjugate() * int(jacobi_symbol(h, k)) * cmath.exp(2j * math.pi * (i16 * hb % k) / k)
            worst = max(worst, abs(lhs - rhs))
    # p_do: (-q;q^2)_oo/(q^2;q^2)_oo = (q^2;q^2)_oo/((q;q)_oo (q^4;q^4)_oo), the eta quotient of the text
    eq = [1] + [0] * Nn
    for d, e in ((2, 1), (1, -1), (4, -1)):
        for j in range(d, Nn + 1, d):
            if e > 0:
                for i in range(Nn, j - 1, -1):
                    eq[i] -= eq[i - j]
            else:
                for i in range(j, Nn + 1):
                    eq[i] += eq[i - j]
    return {"ok": bool(ok), "mult": float(worst), "pdo": eq == list(Q)}


def task_spt() -> dict:
    _path("overpartition_spt")
    import mpmath as mp
    from rootsums import RootSums
    from series import hurwitz, pbar, pdo, spt_family

    mp.mp.dps = 40
    Nn = max(SPT_N)
    P, Q, fam = pbar(Nn), pdo(Nn), spt_family(Nn)
    out = {"rows": {}}
    for n in SPT_N:
        R = RootSums(4, n, max(SPT_K))
        sq = mp.sqrt(n)
        tot, e1 = mp.mpf(0), {}
        for k in range(1, max(SPT_K) + 1, 2):
            prec = k <= 400
            s = R.S(k, 1, prec=prec)
            if s:
                tot += (s if prec else mp.mpf(s)) * mp.sinh(mp.pi * sq / k)
            if k + 1 in SPT_K:
                e1[k + 1] = float(tot / 4 - n * P[n] - fam["sptbar1"][n])
        D = 8 * n - 1
        R2 = RootSums(1, D, max(SPT_K))
        tot2, e2 = mp.mpf(0), {}
        sqD = mp.sqrt(D)
        H = hurwitz(D)
        for c in range(16, max(SPT_K) + 1, 16):
            prec = c <= 1600
            s = R2.S(c, 2, prec=prec)
            if s:
                tot2 += (s if prec else mp.mpf(s)) * mp.sinh(4 * mp.pi * sqD / c)
            for K in SPT_K:
                if c <= K < c + 16:
                    pred = (-1) ** n * (mp.mpf(H.numerator) / H.denominator / 2 + tot2 / 16) - mp.mpf(D * Q[n]) / 16
                    e2[K] = float(pred - fam["M2spt"][n])
        out["rows"][str(n)] = {"spt1": str(fam["sptbar1"][n]), "m2spt": str(fam["M2spt"][n]), "e1": e1, "e2": e2}
    out["check"] = _spt_checks()
    return out


def task_bcc() -> dict:
    _path("bcc")
    import math

    import mpmath as mp
    from common import (
        C_f_even,
        C_g2,
        C_xi,
        c_coeffs,
        eta_quot_series,
        f_series,
        hp_any,
        mul,
    )
    from exact_formula import KHI, T_k

    c = c_coeffs(max(max(BCC_N), BCC_CHECK["N"]))
    out = {"rows": {}}
    for n in BCC_N:
        tot, errs = mp.mpc(0), {}
        for k in range(1, max(BCC_K) + 1):
            tot += T_k(k, n, hi=(k <= KHI))
            if k in BCC_K:
                errs[k] = float(((-1) ** n * tot - c[n]).real)
        lead = (3 + (-1) ** n) / (12 * mp.mpf(n)) * mp.exp(mp.pi * mp.sqrt(mp.mpf(n) / 2))
        out["rows"][str(n)] = {"exact": str(c[n]), "err": errs, "ratio": float(c[n] / lead),
                               "imag": float(abs(tot.imag))}
    # Watson's relation in the form 2 F(-q) = xi f + g2
    N = BCC_CHECK["N"]
    xi = eta_quot_series(N, {4: 1, 2: -2})
    g2 = eta_quot_series(N, {1: 3, 4: 1, 2: -4})
    f = f_series(N)
    rhs = mul(xi, f)
    watson = all(2 * (-1) ** n * c[n] == rhs[n] + g2[n] for n in range(N + 1))
    # the cancellation C_xi C_f + C_g2 = 0 at k = 2 mod 4, and |D_{h,k}| = 2 at 4 | k
    worst, dev = 0.0, 0.0
    for k in range(2, BCC_CHECK["kmax"], 2):
        for h in range(k):
            if math.gcd(h, k) != 1:
                continue
            v = C_xi(h, k)[0] * C_f_even(h, k, hp_any(h, k)) + C_g2(h, k)[0]
            if k % 4 == 2:
                worst = max(worst, abs(v))
            else:
                dev = max(dev, abs(abs(v) - 2))
    out["check"] = {"watson": watson, "lemma": worst, "D": dev}
    return out


TASK_FUNCS = {"dyson": task_dyson, "m2": task_m2, "rank": task_rank, "cesana": task_cesana, "spt": task_spt,
              "bcc": task_bcc}
HELPERS = {"dyson": [_dyson_omega, _dyson_T], "rank": [_rank_checks], "spt": [_spt_checks]}
# the long tasks first
TASKS = ["m2", "dyson", "bcc", "rank", "cesana", "spt"]


# =============================================================================
# Running the tasks
# =============================================================================


def task_key(name: str) -> str:
    h_ = hashlib.sha1(f"{VERSION}:{name}".encode())
    for f in SCRIPTS[name]:
        h_.update(f.encode())
        h_.update((CS / f).read_bytes())
    for fn in [TASK_FUNCS[name], *HELPERS.get(name, []), _path, _s]:
        h_.update(inspect.getsource(fn).encode())
    consts = {k: v for k, v in globals().items() if k.startswith(name.upper() + "_")}
    h_.update(repr(sorted(consts.items())).encode())
    return h_.hexdigest()


def run_task(name):
    t0 = time.perf_counter()
    out = TASK_FUNCS[name]()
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
    tasks = {k: v for k, v in cache.get("tasks", {}).items() if k in TASKS}
    t0 = time.perf_counter()
    keys = {n: task_key(n) for n in TASKS}
    todo = [n for n in TASKS if recompute or n in only or tasks.get(n, {}).get("key") != keys[n]]
    if not todo:
        return cache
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
    import make_congruences as mc  # noqa: E402
    import make_knot_section as mk  # noqa: E402
    import make_modular_equations as mme  # noqa: E402
    import make_nahm_section as mn  # noqa: E402

    mme.WIDTHS = ARTICLE / "circle_widths.json"  # keep the other sections' caches apart
FLAGS: list[str] = []

# Values stated in the write-ups (CIRCLE_METHOD.md, circle_method/*.md), used only for
# comparison: a mismatch with the recomputed value is reported and marked [CHECK].
WRITEUP = {
    "dyson_A": {"1/8": "34491304528.9018", "3/8": "-36276.9018", "1/9": "437062306530527.02",
                "4/9": "-4431983.6588", "1/10": "8.275e17", "3/10": "-44398.4965", "1/12": "6.6486e22",
                "5/12": "-1553.6109", "1/14": "2.0684e26", "1/15": "5.1234e27", "1/16": "8.4606e28"},
    "m2": {"3,0": "576452737916444586081385235639497279136", "3,1": "576452737916444586081385231241763669224",
           "5,0": "345871642749867106063933070782463688600", "5,1": "345871642749866861169120699481630910750",
           "5,2": "345871642749866464920990614188649553742"},
    "rank": {"0,100": "6228740", "0,600": "6041035204265916675768", "1,300": "172923386001654",
             "2,300": "172208157364752", "5,100": "5621377", "5,600": "5938044400983172460584"},
    "cesana": {"24,1,400": "6533160361842406986", "24,12,400": "4167375443737691606", "24,23,100": "21465122",
               "24,5,0": "1", "54,1,400": "6698699969601723885", "54,27,200": "3612325812143",
               "54,53,400": "403557308807743795", "96,4,300": "9249215279526853"},
    "spt": {"600": ("4275071232201437999466449860200", "691766698073596705143")},
    "bcc": {"50": "38162"},
    # truncation errors S_K - value, in the order of the K of each table
    "dyson_err": {"1/8": ("-9.63", "-0.008", "0.012"), "3/8": ("-12.0", "-0.020", "-0.023"),
                  "1/9": ("-4.54", "0.019", "-0.017"), "4/9": ("10.9", "-0.231", "0.018"),
                  "1/10": ("-0.76", "-0.060", "0.004"), "3/10": ("11.7", "0.116", "0.042"),
                  "1/12": ("72.7", "-0.018", "0.016"), "5/12": ("-368", "0.094", "-0.054"),
                  "1/14": ("18.3", "0.090", "-0.032"), "1/15": ("-17.1", "-0.018", "-0.017"),
                  "1/16": ("4.74", "0.011", "-0.002")},
    "m2_err": {"3,0": ("-2.94", "0.0596", "0.0288"), "3,1": ("2.58", "-0.0297", "-0.0144"),
               "5,0": ("-3.23", "-0.126", "-0.0231"), "5,1": ("3.51", "0.161", "0.0556"),
               "5,2": ("-0.781", "-0.098", "-0.044")},
    "rank_err": {"0,100": ("-0.0488", "-0.0117", "-0.00361"), "0,600": ("0.112", "-0.00925", "0.00112"),
                 "1,300": ("0.104", "0.0338", "0.00327"), "2,300": ("-0.177", "-0.0451", "-0.00989"),
                 "5,100": ("-0.0445", "-0.00293", "-0.000335"), "5,600": ("-0.0789", "0.0101", "-0.000331")},
    "cesana_err": {"24,1,400": ("0.0234", "4.2e-4", "2.2e-4"), "24,12,400": ("-0.133", "0.0233", "0.0035"),
                   "24,23,100": ("0.0101", "-0.0113", "-0.0026"), "24,5,0": ("-0.0642", "-0.0132", "-0.0025"),
                   "54,1,400": ("-0.111", "2.8e-4", "9.5e-5"), "54,27,200": ("0.0738", "0.0154", "0.0022"),
                   "54,53,400": ("-0.0392", "-0.0035", "-0.0041"), "96,4,300": ("-0.0444", "-0.0136", "-0.0021")},
    "bcc_err": {"50": ("1.6e-2", "6.6e-3", "-9.0e-4"), "201": ("4.0e-2", "-6.5e-3", "4.6e-4"),
                "500": ("6.6e-1", "1.1e-2", "-1.7e-4"), "1001": ("6.9", "-1.6e-2", "-5.9e-3"),
                "2000": ("8.7e1", "-2.5e-2", "2.1e-3"), "2001": ("1.3e2", "6.7e-2", "1.4e-3")},
}


def err_cells(key, errs, Ks, stated):
    """The cells S_K - value, each compared with the write-up's value if it states one."""
    out = []
    for i, K in enumerate(Ks):
        v = errs[str(K)]
        out.append(m(err_tex(v)) + (stated_ok(f"{key}, K={K}", repr(v), stated[i]) if stated else ""))
    return out


def flag(msg):
    FLAGS.append(msg)
    return " \\textbf{[CHECK]}"


def checked(ok, what):
    """'' if a recomputed check passed, else a [CHECK]."""
    return "" if ok else flag(f"check failed: {what}")


def stated_ok(key, computed, stated):
    """'' if a value stated in a write-up agrees with the recomputed one, else a [CHECK]."""
    if stated is None:
        return ""
    import mpmath as mp
    a, b = mp.mpf(computed), mp.mpf(stated)
    digits = len(re.sub(r"[^0-9]", "", stated.split("e")[0]).lstrip("0"))
    # agreement to the precision stated: within one unit of the last stated digit
    if abs(a - b) <= abs(b) * 10.0 ** (1 - digits) or (stated.isdigit() and computed == stated):
        return ""
    return flag(f"{key}: write-up {stated}, computed {computed}")


def sci(x, d=3):
    """A number (string or float) as a\\cdot10^{e} with d significant digits."""
    import mpmath as mp
    x = mp.mpf(x)
    if x == 0:
        return "0"
    e = int(mp.floor(mp.log10(abs(x))))
    a = x / mp.mpf(10) ** e
    if abs(round(float(a), d - 1)) >= 10:
        e += 1
        a /= 10
    s = f"{float(a):.{d - 1}f}"
    return s if e == 0 else f"{s}\\cdot10^{{{e}}}"


def err_tex(x):
    """A truncation error: three significant digits, or a power of ten when small."""
    x = float(x)
    if x == 0:
        return "0"
    if 1e-3 <= abs(x) < 1e4:
        s = f"{x:.3g}"
        return s if "e" not in s else sci(x, 3)
    return sci(x, 2)


def value_tex(v, d=4):
    """An exact value (integer string) or a real value: in full when short, else a\\cdot10^e."""
    s = str(v)
    if re.fullmatch(r"-?\d+", s) and len(s.lstrip("-")) <= 9:
        return group_digits(int(s))
    import mpmath as mp
    x = mp.mpf(s)
    if abs(x) < 1e5:
        return f"{float(x):.2f}"
    return sci(s, d)


def group_digits(n):
    """6228740 -> '6\\,228\\,740'."""
    s = str(abs(n))
    parts = []
    while len(s) > 3:
        parts.insert(0, s[-3:])
        s = s[:-3]
    parts.insert(0, s)
    return ("-" if n < 0 else "") + "\\,".join(parts)


def blocks_by_width(labels, cols):
    """Split transposed columns into blocks by measured width (as in Appendix A)."""
    per = mn.measured_block_size(labels, cols)
    out = []
    for i in range(0, len(cols), per):
        part = cols[i:i + per]
        out.append(([labels[0]] + [c[0] for c in part],
                    [[labels[j]] + [c[j] for c in part] for j in range(1, len(labels))]))
    return out


def T(data, name):
    return data["tasks"][name]["data"]


def m(x):
    return f"${x}$"


# =============================================================================
# Rendering
# =============================================================================


def values(data, V):
    rk, sp, bc, dy = T(data, "rank"), T(data, "spt"), T(data, "bcc"), T(data, "dyson")
    V["rk.chk"] = (checked(rk["check"]["ok"], "rank decomposition")
                   + checked(rk["check"]["examples"], "rank examples") + checked(rk["check"]["gf"], "ASD"))
    V["spt.chk"] = checked(sp["check"]["ok"], "overpartition spt, elementary formulas")
    V["spt.mchk"] = checked(sp["check"]["mult"] < 1e-9, "multiplier identity")
    V["spt.pchk"] = checked(sp["check"]["pdo"], "p_do as an eta quotient")
    V["bcc.chk"] = checked(bc["check"]["watson"], "Watson relation")
    V["bcc.lchk"] = checked(bc["check"]["lemma"] < 1e-9 and bc["check"]["D"] < 1e-9, "cancellation lemma")
    V["dyson.tchk"] = checked(dy["tcheck"]["worst"] < 1e-20, "Dyson T_k as typeset")


def table_block(label, caption, short, labels, cols, notes=(), together=True):
    tex = mc.table(label, caption, short, None, None, blocks=blocks_by_width(labels, cols), notes=list(notes))
    return mk.keep_together(tex) if together else tex


def appendix(data, V):
    out = []
    w = out.append
    dy, m2, rk, ce, sp, bc = (T(data, n) for n in ("dyson", "m2", "rank", "cesana", "spt", "bcc"))
    w("% Generated by article/make_circle_section.py; do not edit by hand.")
    w("")
    w("Everything in this appendix was recomputed by the script \\texttt{make\\_circle\\_section.py} in the "
      "\\texttt{article} directory, with the library functions of the scripts in \\nolinkurl{scripts/circle/}. "
      "Each table gives, for the exact formulas of Section~\\ref{sec:circle}, the exact value and the "
      "difference $S_K-(\\text{value})$, where $S_K$ is the sum of the terms with $k\\le K$ (with $c\\le K$ "
      "for M2spt). Terms with small $k$ were computed in multiple precision and the others in double "
      "precision.")
    w("")
    # the checks of the displayed identities
    rc_, spc, bcc_c = rk["check"], sp["check"], bc["check"]
    w("The script also checked the following, and every check passed"
      + V["rk.chk"] + V["spt.chk"] + V["spt.mchk"] + V["spt.pchk"] + V["bcc.chk"] + V["bcc.lchk"] + V["dyson.tchk"] + ". "
      f"In exact arithmetic: the identity for $N(m,n)$ in Theorem~\\ref{{thm:circle-rank}} and its three "
      f"examples for $0\\le m\\le{RANK_CHECK['M']}$ and $1\\le n\\le{RANK_CHECK['N']}$, and the generating "
      f"function of $N(m,n)$ against a direct count of ranks for $n\\le{RANK_CHECK['Nbrute']}$; the four "
      f"formulas of Theorem~\\ref{{thm:circle-spt1}} for $1\\le n\\le{SPT_CHECK['N']}$, and the eta quotient "
      f"for $p_{{\\rm do}}$ in the remark after it, through $q^{{{SPT_CHECK['N']}}}$; and Watson's relation "
      f"in the form $2G=\\xi f+g_2$ through $q^{{{BCC_CHECK['N']}}}$. Numerically: the multiplier identity in "
      f"the proof of Theorem~\\ref{{thm:circle-spt2}} for all odd $k<{SPT_CHECK['kmax']}$ (largest "
      f"deviation ${sci(spc['mult'], 1)}$); $C_\\xi C_f+C_{{g_2}}=0$ for $k\\equiv2\\pmod 4$ and $|D_{{h,k}}|=2$ "
      f"for $4\\mid k$, for all $k<{BCC_CHECK['kmax']}$ (largest deviations ${sci(bcc_c['lemma'], 1)}$ and "
      f"${sci(bcc_c['D'], 1)}$); and the closed form $T_k(n)$ of Theorem~\\ref{{thm:circle-dyson}}, "
      "implemented from its statement, against the vector-valued terms of the proof, for "
      f"$u\\in\\{{{','.join(map(str, DYSON_CHECK['us']))}\\}}$, all $l$, $n\\in\\{{{','.join(map(str, DYSON_CHECK['ns']))}\\}}$ "
      f"and $k\\le{DYSON_CHECK['K']}$ (${dy['tcheck']['count']}$ terms, largest relative deviation "
      f"${sci(dy['tcheck']['worst'], 1)}$).")
    w("")
    # ---- Dyson's rank
    cols = []
    for l, u in DYSON_FR:
        r = dy["rows"][f"{l}/{u}"]
        chk = stated_ok(f"A({l}/{u};{DYSON_N})", r["A"], WRITEUP["dyson_A"].get(f"{l}/{u}"))
        cols.append([m(f"{l}/{u}"), m(value_tex(r["A"])) + chk] + err_cells(f"A({l}/{u})", r["err"], DYSON_K, WRITEUP["dyson_err"].get(f"{l}/{u}")))
    labels = ["$\\alpha$", f"$A(\\alpha;{DYSON_N})$"] + [f"$K={K}$" for K in DYSON_K]
    w(table_block("circle-dyson", f"Theorem~\\ref{{thm:circle-dyson}}: $S_K-A(\\alpha;n)$ at $n={DYSON_N}$.",
                  "Theorem~\\ref{thm:circle-dyson}: $S_K-A(\\alpha;n)$.", labels, cols,
                  notes=[f"Imaginary parts of the partial sums below ${sci(max(abs(r['imag']) for r in dy['rows'].values()), 1)}$."]))
    w("")
    # ---- M2-rank
    cols = []
    for c in M2_C:
        for a in range(c // 2 + 1):
            r = m2["rows"][f"{c},{a}"]
            chk = stated_ok(f"N2({a},{c};{M2_N})", r["exact"], WRITEUP["m2"].get(f"{c},{a}"))
            cols.append([m(f"{a},{c}"), m(value_tex(r["exact"])) + chk]
                        + err_cells(f"N2({a},{c})", r["err"], M2_K, WRITEUP["m2_err"].get(f"{c},{a}")))
    labels = ["$a,c$", f"$\\overline N_2(a,c;{M2_N})$"] + [f"$K={K}$" for K in M2_K]
    w(table_block("circle-m2", f"Theorem~\\ref{{thm:circle-m2}}(c): $S_K-\\overline N_2(a,c;n)$ at $n={M2_N}$.",
                  "Theorem~\\ref{thm:circle-m2}(c): $S_K-\\overline N_2(a,c;n)$.", labels, cols,
                  notes=["Zuckerman's series for $\\overline p(n)$ is truncated at the same $K$."]))
    w("")
    # ---- N(m,n)
    cols = []
    for mm, n in RANK_CASES:
        r = rk["rows"][f"{mm},{n}"]
        chk = stated_ok(f"N({mm},{n})", r["exact"], WRITEUP["rank"].get(f"{mm},{n}"))
        cols.append([m(f"{mm},{n}"), m(value_tex(r["exact"])) + chk] + err_cells(f"N({mm},{n})", r["err"], RANK_K,
                                                                  WRITEUP["rank_err"].get(f"{mm},{n}")))
    labels = ["$m,n$", "$N(m,n)$"] + [f"$K={K}$" for K in RANK_K]
    w(table_block("circle-rank", "Theorem~\\ref{thm:circle-rank}: $S_K-N(m,n)$.",
                  "Theorem~\\ref{thm:circle-rank}: $S_K-N(m,n)$.", labels, cols))
    w("")
    # ---- Cesana
    cols = []
    for N, j, n in CESANA_CASES:
        r = ce["rows"][f"{N},{j},{n}"]
        chk = stated_ok(f"a_{j},{N}({n})", r["exact"], WRITEUP["cesana"].get(f"{N},{j},{n}"))
        cols.append([m(f"{N},{j},{n}"), m(value_tex(r["exact"])) + chk] + err_cells(f"a({N},{j},{n})", r["err"], CESANA_K,
                                                                  WRITEUP["cesana_err"].get(f"{N},{j},{n}")))
    labels = ["$N,j,n$", "$a_{j,N}(n)$"] + [f"$K={K}$" for K in CESANA_K]
    w(table_block("circle-cesana",
                  "Theorem~\\ref{thm:circle-cesana}: $S_K-a_{j,N}(n)$ on Cesana's excluded family $N=6M^2$.",
                  "Theorem~\\ref{thm:circle-cesana}: $S_K-a_{j,N}(n)$.", labels, cols))
    w("")
    # ---- overpartition spt
    cols = []
    for n in SPT_N:
        r = sp["rows"][str(n)]
        st = WRITEUP["spt"].get(str(n), (None, None))
        cols.append([m(n), m(value_tex(r["spt1"])) + stated_ok(f"spt1({n})", r["spt1"], st[0])]
                    + [m(err_tex(r["e1"][str(K)])) for K in SPT_K]
                    + [m(value_tex(r["m2spt"])) + stated_ok(f"M2spt({n})", r["m2spt"], st[1])]
                    + [m(err_tex(r["e2"][str(K)])) for K in SPT_K])
    labels = (["$n$", "$\\overline{\\rm spt}_1(n)$"] + [f"$K={mc.big(K)}$" for K in SPT_K]
              + ["$\\mathrm{M2spt}(n)$"] + [f"$K={mc.big(K)}$" for K in SPT_K])
    w(table_block("circle-spt", "Theorem~\\ref{thm:circle-spt2}: $S_K-\\overline{\\rm spt}_1(n)$ and "
                  "$S_K-\\mathrm{M2spt}(n)$.", "Theorem~\\ref{thm:circle-spt2}: $S_K-\\overline{\\rm spt}_1(n)$ and $S_K-\\mathrm{M2spt}(n)$.", labels, cols))
    w("")
    # ---- BCC
    cols = []
    for n in BCC_N:
        r = bc["rows"][str(n)]
        chk = stated_ok(f"c({n})", r["exact"], WRITEUP["bcc"].get(str(n)))
        cols.append([m(n), m(value_tex(r["exact"])) + chk] + err_cells(f"c({n})", r["err"], BCC_K, WRITEUP["bcc_err"].get(str(n)))
                    + [m(f"{r['ratio']:.4f}")])
    labels = ["$n$", "$c(n)$"] + [f"$K={K}$" for K in BCC_K] + ["ratio"]
    w(table_block("circle-bcc", "Theorem~\\ref{thm:circle-bcc}: $S_K-c(n)$, and the ratio of $c(n)$ to the "
                  "leading term of part~(a).", "Theorem~\\ref{thm:circle-bcc}: $S_K-c(n)$, and $c(n)$ over the leading term.", labels, cols,
                  notes=[f"$S_K=(-1)^n\\sum_{{k\\le K}}T_k(n)$; imaginary parts below "
                         f"${sci(max(r['imag'] for r in bc['rows'].values()), 1)}$."]))
    return "\n".join(out) + "\n"


def render(data):
    V = {}
    values(data, V)
    tex = TEMPLATE.read_text()
    tex = "\n".join(ln for ln in tex.split("\n") if not ln.startswith("%%"))
    tex = "% Generated by article/make_circle_section.py from circle_template.tex;" \
          " do not edit by hand.\n" + tex.lstrip("\n")
    supp = appendix(data, V)
    used = set()

    def sub(mt):
        used.add(mt.group(1))
        return V[mt.group(1)]

    tex = re.sub(r"<<([\w.]+)>>", sub, tex)
    assert "<<" not in tex, re.findall(r"<<.*?>>", tex)
    unused = set(V) - used
    assert not unused, unused
    tex, n = mme.compress_displays(tex)
    supp, n2 = mme.compress_displays(supp)
    return mc.breakable_tt(tex), mc.breakable_tt(supp), n + n2


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--recompute", action="store_true", help="recompute everything")
    ap.add_argument("--only", default="", help="recompute these tasks (comma separated)")
    ap.add_argument("--jobs", type=int, default=6, help="parallel processes")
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
    tex, supp, n = render(data)
    OUT.write_text(tex)
    SUPP.write_text(supp)
    print(f"wrote {OUT.relative_to(ROOT)} and {SUPP.relative_to(ROOT)}")
    print(f"displays put on one line: {n}")
    print("computation times (s): " + ", ".join(f"{k} {v['wall']}" for k, v in data["tasks"].items()))
    if FLAGS:
        print("FLAGGED [CHECK]:")
        for f in FLAGS:
            print("  " + f)
    else:
        print("all checks passed")
    print(f"total run time {time.perf_counter() - t0:.1f} s")


if __name__ == "__main__":
    main()
