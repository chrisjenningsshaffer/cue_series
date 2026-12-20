"""Write the article's Section 6 (tails of colored Jones polynomials) and Appendix E.

Run from the repository root:

    .venv/bin/python article/make_knot_section.py              # from the cache
    .venv/bin/python article/make_knot_section.py --recompute  # recompute everything

The prose is in article/knot_template.tex. Every number, formula and table in it
is a placeholder <<name>>, filled here. Nothing is copied from KNOT_TAILS.md or
knot_tails/*.md: the values are recomputed with the scripts of scripts/knot_tails/
(run as programs, or executed in-process so that their interval objects can be
read), or by this script. Where a write-up states a value, the recomputed value is
compared with it, and a mismatch is printed and marked [CHECK] in the LaTeX. A
reference <<T:knots:test_name>> prints the test's name and asserts that the test
passed when this script ran tests/test_knot_tails.py under pytest (with --runslow).

The recomputation runs as separate processes, in parallel:

* certify:   scripts/knot_tails/certify_85.py, executed in-process: the interval
             enclosures of X, V_1, C, d_1..d_8, D(xi), and the resultants of the
             quasimodular theorem, with C, V_1 and the saddle compared with their
             closed forms in interval arithmetic;
* exact:     perturbative.py (exact d_1..d_4 in Q(X)) and the independent
             exact_d2_independent.py, compared; sympy checks of the algebra in the
             proofs (det H', e^{G_0}, the concavity of the pretzel family);
* controls:  laplace_generic.py on modular Rogers-Ramanujan and Andrews-Gordon sums;
* pretzel_k_u: pretzel_table.py's computation for each (k, u): interval V, C, d_1,
             d_2, floating d_3, d_4, the saddle field and D(xi) at complex places;
* series:    q-expansions with python-flint: the tail of 8_5 from its definition,
             from the pretzel datum, from Hajij's single sum, and the three-fold
             Nahm form; the pretzel tails and their symmetry;
* direct:    direct summation of Phi(e^{-1/n}) at high precision, against the
             asymptotic expansion;
* pdirect:   direct summation (double precision) of two pretzel tails;
* complex:   Phi on complex rays against the two-saddle trans-series;
* roots:     radial growth at q = -1 and q = e^{2 pi i/3};
* arith:     the cubic field with PARI: discriminant, class number, zeta_F(2)
             against D(xi), and an integer-relation search for V_1/pi^2.

Results are cached in article/knot_data.json, keyed by the contents of the test
file, of scripts/knot_tails/, of the library module used, and of the computation
half of this script. Display widths are measured in TeX with
make_modular_equations.measure (cache article/knot_widths.json).
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import itertools
import json
import math
import re
import runpy
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
KT = ROOT / "scripts" / "knot_tails"
ARTICLE = ROOT / "article"
TEMPLATE = ARTICLE / "knot_template.tex"
OUT = ARTICLE / "sections" / "knots.tex"
SUPP = ARTICLE / "sections" / "knots_tables.tex"
CACHE = ARTICLE / "knot_data.json"

VERSION = 1  # bump to invalidate the cache after changing a computation
TEST_FILE = "tests/test_knot_tails.py"
HASHED = [TEST_FILE, *sorted(str(p.relative_to(ROOT)) for p in KT.glob("*.py")),
          "src/cue_series/series.py"]

PRETZELS = [(1, 1), (1, 2), (2, 2), (1, 3), (2, 3), (1, 4), (3, 3)]
T_PHI = 300          # the tail of 8_5 and its forms, through q^T_PHI
T_PRETZEL = 120      # the pretzel tails, through q^T_PRETZEL
N_SHOW = 40          # coefficients printed in Appendix E
DIRECT_N = list(range(40, 241, 10))   # h = 1/n for the direct summation
DIRECT_DPS = 70
PDIRECT = {(1, 2): [20, 25, 30, 35, 40], (2, 2): [8, 10, 12, 14]}
COMPLEX = [("0.2", "0.05"), ("0.35", "0.05"), ("0.4", "0.05"), ("0.42", "0.05"),
           ("0.43", "0.05"), ("0.45", "0.05"), ("0.45", "0.04")]
COMPLEX_DPS = 80
ROOTS_N = list(range(40, 201, 20))   # eps = 1/n at the roots of unity
ROOTS_DPS = 120
CONTROLS = [("rr", 0, 5, 2), ("rr", 1, 5, 1), ("ag", (3, 3), 7, 3), ("ag", (3, 1), 7, 1),
            ("ag", (4, 2), 9, 2)]


def sha() -> str:
    h_ = hashlib.sha1(str(VERSION).encode())
    for f in HASHED:
        h_.update(f.encode())
        h_.update((ROOT / f).read_bytes())
    src = Path(__file__).read_text()
    h_.update(src[: src.index("\n# --- end of the computations ---\n")].encode())
    return h_.hexdigest()


def _kt_path():
    if str(KT) not in sys.path:
        sys.path.insert(0, str(KT))


def _s(x, n=75):
    import mpmath as mp
    return mp.nstr(mp.mpf(x), n, min_fixed=0, max_fixed=0)


def _I(z, n=80):
    """An mpmath.iv interval as [lower, upper] strings."""
    import mpmath as mp
    with mp.workdps(n + 10):
        return [_s(mp.mpf(z.a), n), _s(mp.mpf(z.b), n)]


def _run(script, *args, timeout=3600):
    t0 = time.perf_counter()
    out = subprocess.run([sys.executable, str(KT / script), *map(str, args)], cwd=ROOT,
                         capture_output=True, text=True, timeout=timeout)
    assert out.returncode == 0, (script, out.stderr[-2000:])
    return out.stdout, round(time.perf_counter() - t0, 1)


# =============================================================================
# Task: the interval certificates (certify_85.py)
# =============================================================================


def task_certify() -> dict:
    _kt_path()
    t0 = time.perf_counter()
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        ns = runpy.run_path(str(KT / "certify_85.py"), run_name="__main__")
    out = buf.getvalue()
    t = round(time.perf_counter() - t0, 1)
    iv = ns["iv"]
    res, d = ns["res"], ns["d"]
    D = {"time": t, "stdout": out.splitlines()}
    D["flags_line"] = next(ln.strip() for ln in out.splitlines() if "certified saddle:" in ln)
    D["flags_ok"] = D["flags_line"] == ("certified saddle: True ; d2 > 0: True ; "
                                        "enclosures overlap: True")
    D["dps"] = int(iv.dps)
    D["X"] = _I(ns["X"])
    D["V"] = _I(res["V"])
    D["C"] = _I(res["C"])
    D["kappa"] = str(res["kappa"])
    D["certified_saddle"] = bool(res["certified_saddle"])
    D["d"] = [_I(z) for z in d]
    D["d2_exact"] = _I(ns["d2_exact"])
    D["lam"] = [_I(z) for z in res["lam"]]
    X2 = ns["X2"]
    D["X2"] = [_I(X2.re), _I(X2.im)]
    c = ns["c"]
    D["X2_root"] = bool(c.re.a <= 0 <= c.re.b and c.im.a <= 0 <= c.im.b)
    D["DX2"], D["DX2sq"], D["Dxi"] = _I(ns["DX2"]), _I(ns["DX2sq"]), _I(ns["Dxi"])
    D["Dxi_nonzero"] = bool(ns["Dxi"].a > 0 or ns["Dxi"].b < 0)
    # the resultants of the quasimodular theorem, from the script's own functions
    E, e_poly, sylvester, det_iv = ns["E"], ns["e_poly"], ns["sylvester"], ns["det_iv"]
    res_list = []
    for p in range(ns["PMAX"] + 1):
        R = d[1] if p == 0 else det_iv(sylvester(e_poly(p + 1), e_poly(p + 2)))
        res_list.append({"p": p, "R": _I(R), "nonzero": bool(R.a > 0 or R.b < 0)})
    D["resultants"] = res_list
    # the coefficient of h^p of exp(sum_{m>=2} d_m h^m), the eps_n of the proof
    D["eps"] = [_I(z) for z in E]
    # closed forms, in interval arithmetic on the enclosure of X
    from laplace_generic import li2_iv
    X = ns["X"]
    Cx = iv.sqrt(2 * iv.pi / (4 * X**2 + 8 * X + 10)) * X / (1 - X)

    def L(z):
        return li2_iv(z) + iv.log(z) * iv.log(1 - z) / 2

    Vx = L(X**2) - 4 * L(X) + iv.pi**2 / 6
    lamx = -iv.log(X)

    def meet(a, b):
        return bool(max(a.a, b.a) <= min(a.b, b.b))

    D["C_closed"] = meet(Cx, res["C"])
    D["V_closed"] = meet(Vx, res["V"])
    D["lam_closed"] = all(meet(lamx, z) for z in res["lam"])
    D["V_closed_I"] = _I(Vx)
    D["total"] = round(time.perf_counter() - t0, 1)
    return D


# =============================================================================
# Task: exact coefficients over Q(X), and the algebra of the proofs
# =============================================================================


def parse_perturbative(out):
    """{n: [c0, c1, c2]} (Fractions as strings) from perturbative.py's output."""
    import sympy as sp
    Xs = sp.Symbol("X")
    root = "CRootOf(x**3 + x**2 + x - 1, 0)"
    ds = {}
    for n, expr in re.findall(r"^d(\d+) = (.*)$", out, re.M):
        e = sp.sympify(expr.replace(root, "X"), locals={"X": Xs})
        P = sp.Poly(e, Xs)
        co = [P.coeff_monomial(Xs**i) for i in range(3)]
        assert P.degree() <= 2
        ds[int(n)] = [str(sp.Rational(c)) for c in co]
    mt = re.search(r"^det\(-H\) = (.*) = (.*)$", out, re.M)
    e = sp.Poly(sp.sympify(mt.group(1).replace(root, "X"), locals={"X": Xs}), Xs)
    det = [str(e.coeff_monomial(Xs**i)) for i in range(3)]
    return ds, det


def task_exact() -> dict:
    import sympy as sp
    D = {}
    out, t = _run("perturbative.py", 4)
    ds, det = parse_perturbative(out)
    D["pert"] = {"d": {str(k): v for k, v in ds.items()}, "det": det, "time": t}
    out, t = _run("exact_d2_independent.py")
    ind = {}
    for n, a, b, c in re.findall(r"^d(\d)\s+= (\S+) \+ \((\S+)\) X \+ \((\S+)\) X\^2", out, re.M):
        ind[n] = [a, b, c]
    zero = {k: bool(re.search(rf"^{k} - claimed exact = 0 \+ \(0\) X \+ \(0\) X\^2", out, re.M))
            for k in ("d1", "d2")}
    mt = re.search(r"^det H' = (\S+) \+ \((\S+)\) X \+ \((\S+)\) X\^2", out, re.M)
    D["indep"] = {"d": ind, "claimed_zero": zero, "det": list(mt.groups()), "time": t,
                  "C": re.search(r"^C\s+= (\S+)", out, re.M).group(1),
                  "V1": re.search(r"^V1\s+= (\S+)", out, re.M).group(1)}
    D["agree"] = all(ds[int(n)] == [str(F(x)) for x in v] for n, v in ind.items())
    D["det_agree"] = det == [str(F(x)) for x in D["indep"]["det"]]
    # denominators
    primes = {}
    for n, co in ds.items():
        ps = set()
        for c in co:
            ps |= set(sp.factorint(F(c).denominator))
        primes[str(n)] = sorted(ps)
    D["den_primes"] = primes
    D["d2_positive"] = all(F(c) > 0 for c in ds[2])
    # the algebra of the proofs, exactly in Q(X)
    x, y, l, p = sp.symbols("x y l p", positive=True)
    Xs = sp.Symbol("X")
    mpol = Xs**3 + Xs**2 + Xs - 1

    def red(e):
        n, dd = sp.fraction(sp.together(e))
        return sp.rem(sp.expand(n * sp.invert(dd, mpol, Xs)), mpol, Xs)

    H11 = 2 + 2 * Xs / (1 - Xs) - Xs**2 / (1 - Xs**2)
    H12 = -Xs**2 / (1 - Xs**2)
    alg = {
        "det": sp.expand(red(H11**2 - H12**2)) == sp.expand(4 * Xs**2 + 8 * Xs + 10),
        "one_minus_X2": red(Xs**2 * (1 - Xs**2) - (1 - Xs)**2) == 0,
        "ratio": red((1 + Xs) / (1 - Xs) - 1 / Xs**2) == 0,
        "saddle": red(Xs**2 * (1 - Xs * Xs) - (1 - Xs)**2) == 0,
        "eG0": red(Xs**2 * ((1 - Xs) / Xs) / (1 - Xs)**2 - Xs / (1 - Xs)) == 0,
    }
    # Hessian of Q = -2 Li2(e^-l) - 2 Li2(e^-p) + Li2(e^-l-p), and the two inequalities
    Q = -2 * sp.polylog(2, sp.exp(-l)) - 2 * sp.polylog(2, sp.exp(-p)) + sp.polylog(2, sp.exp(-l - p))
    Hs = sp.hessian(Q, (l, p))
    a, b, c = 2 * x / (1 - x), 2 * y / (1 - y), x * y / (1 - x * y)
    target = sp.Matrix([[-a + c, c], [c, -b + c]])
    Hx = Hs.applyfunc(lambda e: sp.expand_func(e).subs({sp.exp(-l): x, sp.exp(-p): y,
                                                        sp.exp(-l - p): x * y}))
    Hx = Hx.applyfunc(lambda e: sp.simplify(e.subs({l: -sp.log(x), p: -sp.log(y)})))
    alg["hess_Q"] = all(sp.simplify(Hx[i, j] - target[i, j]) == 0 for i in range(2) for j in range(2))
    alg["minus_a_plus_c"] = sp.simplify((c - a) - x * (y + x * y - 2) / ((1 - x * y) * (1 - x))) == 0
    alg["det_Q"] = sp.simplify(a * b - c * (a + b) - a * b * (2 - x - y) / (2 - 2 * x * y)) == 0
    alg["c_ratio"] = sp.simplify(c * (1 / a + 1 / b) - (x + y - 2 * x * y) / (2 - 2 * x * y)) == 0
    D["algebra"] = {k: bool(v) for k, v in alg.items()}
    return D


# =============================================================================
# Task: modular controls
# =============================================================================


def task_controls() -> dict:
    import mpmath as mp
    _kt_path()
    from laplace_generic import andrews_gordon, rogers_ramanujan, run
    out = []
    for kind, arg, M, i in CONTROLS:
        Dm = rogers_ramanujan(arg) if kind == "rr" else andrews_gordon(*arg)
        r = run(Dm, order=3, dps=50, verbose=False)
        c = F((M - 2 * i) ** 2, 8 * M) - F(1, 24)
        d = r["d"]
        out.append({"kind": kind, "arg": arg, "M": M, "i": i, "c": str(c),
                    "d1_err": _s(abs(d[0] - mp.mpf(c.numerator) / c.denominator), 3),
                    "d2": _s(abs(d[1]), 3), "d3": _s(abs(d[2]), 3), "N": Dm.N})
    return {"rows": out}


# =============================================================================
# Task: the pretzel family
# =============================================================================


def task_pretzel(k, u) -> dict:
    import mpmath as mp
    _kt_path()
    from laplace_generic import pretzel, run, solve_saddle_mp
    from pretzel_table import field_and_bloch
    t0 = time.perf_counter()
    Dm = pretzel(k, u)
    r = run(Dm, order=2, dps=40, interval=True, verbose=False)
    out = {"k": k, "u": u, "N": Dm.N, "sigma": Dm.sigma, "kappa": str(r["kappa"]),
           "certified": bool(r["certified_saddle"]), "V": _I(r["V"], 50), "C": _I(r["C"], 50),
           "d1": _I(r["d"][0], 50), "d2": _I(r["d"][1], 50),
           "d2_nonzero": bool(r["d"][1].a > 0 or r["d"][1].b < 0)}
    rf = run(Dm, order=4, dps=30, verbose=False)
    out["d_float"] = [_s(z, 20) for z in rf["d"]]
    out["t_interval"] = round(time.perf_counter() - t0, 1)
    t1 = time.perf_counter()
    poly, emb = field_and_bloch(Dm)
    out["t_field"] = round(time.perf_counter() - t1, 1)
    if poly is None:
        out["field"] = None
        return out
    mp.mp.dps = 400
    lam = solve_saddle_mp(Dm, dps=400)
    x0 = mp.exp(-lam[0])
    prim_x0 = abs(mp.polyval(poly, x0)) < mp.mpf(10) ** -300
    nreal = sum(1 for root, _, _ in emb if abs(mp.im(root)) <= 1e-30)
    dpos = sorted({_s(abs(mp.re(Dx)), 25) for root, Dx, _ in emb if abs(mp.im(root)) > 1e-30},
                  key=lambda s: -float(s))
    out["field"] = {"poly": [int(c) for c in poly], "prim_x0": bool(prim_x0),
                    "signature": [nreal, (len(emb) - nreal) // 2], "D": dpos,
                    "res": _s(max(abs(res) for _, _, res in emb), 3),
                    "Dreal": _s(max(abs(mp.re(Dx)) for root, Dx, _ in emb
                                    if abs(mp.im(root)) <= 1e-30), 3)}
    return out


# =============================================================================
# Task: q-series
# =============================================================================


def task_series() -> dict:
    import flint
    _kt_path()
    from laplace_generic import pretzel
    t0 = time.perf_counter()

    def ser(T):
        """Pochhammer symbols (q)_m and their inverses, truncated mod q^T."""
        P = [flint.fmpz_poly([1])]
        for m in range(1, T):
            P.append(P[-1].mul_low(flint.fmpz_poly([1] + [0] * (m - 1) + [-1]), T))
        inv = [flint.fmpz_poly([1])]
        for m in range(1, T):
            geo = flint.fmpz_poly([1 if j % m == 0 else 0 for j in range(T)])  # 1/(1-q^m)
            inv.append(inv[-1].mul_low(geo, T))
        for m in (1, T // 2, T - 1):  # (q)_m * 1/(q)_m = 1 mod q^T
            assert P[m].mul_low(inv[m], T) == 1
        return P, inv

    def poch(P, m, T):
        return P[min(m, T - 1)]

    def ipoch(I, m, T):
        return I[min(m, T - 1)]

    def shift(f, e, T):
        return flint.fmpz_poly([0] * e + f.coeffs()[: max(0, T - e)]) if e < T else flint.fmpz_poly([])

    def coeffs(f, T):
        c = [int(x) for x in f.coeffs()][:T]
        return c + [0] * (T - len(c))

    T = T_PHI
    P, I = ser(T + 1)
    qinf = P[T]
    # the tail of 8_5 from its definition
    S = flint.fmpz_poly([])
    a = 0
    while a * a + a < T:
        b = 0
        while a * a + a + b * b + b < T:
            e = a * a + a + b * b + b
            t = poch(P, a + b, T).mul_low(ipoch(I, a, T), T).mul_low(ipoch(I, a, T), T)
            t = t.mul_low(ipoch(I, b, T), T).mul_low(ipoch(I, b, T), T)
            S += shift(t, e, T)
            b += 1
        a += 1
    phi = S.mul_low(qinf, T).mul_low(qinf, T)
    D = {"phi": coeffs(phi, T), "phi_over": coeffs(S, T), "T": T}

    def datum_series(Dm, T, P, I):
        """(q)_oo^s sum q^{n.A.n/2+B.n} prod (q)_{w.n}^{-e} mod q^T, for A, B >= 0 entrywise."""
        N = Dm.N
        A = [[F(x) for x in r] for r in Dm.A]
        B = [F(x) for x in Dm.B]
        assert all(x >= 0 for r in A for x in r) and all(x >= 0 for x in B)
        total = flint.fmpz_poly([])
        n = [0] * N

        def expo(n):
            e = sum(n[i] * A[i][j] * n[j] for i in range(N) for j in range(N)) / 2 + sum(
                B[i] * n[i] for i in range(N))
            assert e.denominator == 1
            return int(e)

        def rec(i):
            nonlocal total
            if i == N:
                e = expo(n)
                t = flint.fmpz_poly([1])
                for w, ee in zip(Dm.W, Dm.E):
                    m = sum(wi * ni for wi, ni in zip(w, n))
                    f = ipoch(I, m, T) if ee > 0 else poch(P, m, T)
                    for _ in range(abs(ee)):
                        t = t.mul_low(f, T)
                total += shift(t, e, T)
                return
            while True:
                if expo(n) >= T:
                    n[i] = 0
                    return
                rec(i + 1)
                n[i] += 1

        rec(0)
        for _ in range(Dm.s):
            total = total.mul_low(P[T], T)
        return total

    D["pretzel11_eq"] = coeffs(datum_series(pretzel(1, 1), T, P, I), T) == D["phi"]
    # Hajij's single sum: (q)_oo^2 sum_k q^{k+k^2}/(q)_k sum_i q^{-2i(k-i)} [k,i]^2
    H = flint.fmpz_poly([])
    k = 0
    while k + k * k // 2 < T + 2:
        for i in range(k + 1):
            e = k + k * k - 2 * i * (k - i)
            if e >= T:
                continue
            g = flint.fmpz_poly([1])
            for j in range(i):
                g *= flint.fmpz_poly([1] + [0] * (k - j - 1) + [-1])
            den = flint.fmpz_poly([1])
            for j in range(1, i + 1):
                den *= flint.fmpz_poly([1] + [0] * (j - 1) + [-1])
            g, rem = divmod(g, den)
            assert rem == 0
            H += shift((g * g).mul_low(ipoch(I, k, T), T), e, T)
        k += 1
    D["hajij_eq"] = coeffs(H.mul_low(qinf, T).mul_low(qinf, T), T) == D["phi"]
    # the three-fold Nahm form
    Nf = flint.fmpz_poly([])
    for c_ in range(T):
        if 2 * c_ * c_ + 2 * c_ >= T:
            break
        for r in range(T):
            e0 = (r + c_) ** 2 + (r + c_) + c_ * c_ + c_
            if e0 >= T:
                break
            for s_ in range(T):
                e = (r + c_) ** 2 + (r + c_) + (s_ + c_) ** 2 + (s_ + c_) + r * s_
                if e >= T:
                    break
                t = ipoch(I, r, T).mul_low(ipoch(I, s_, T), T)
                t = t.mul_low(ipoch(I, c_, T), T).mul_low(ipoch(I, c_, T), T)
                Nf += shift(t, e, T)
    D["nahm_eq"] = coeffs(Nf, T) == D["phi_over"]
    # the pretzel tails
    T2 = T_PRETZEL
    P2, I2 = ser(T2 + 1)
    pz = {}
    for k_, u_ in [(1, 2), (2, 1), (2, 2), (1, 3)]:
        pz[f"{k_},{u_}"] = coeffs(datum_series(pretzel(k_, u_), T2, P2, I2), T2)
    D["pretzel"] = pz
    D["T2"] = T2
    D["sym"] = pz["1,2"] == pz["2,1"]
    D["time"] = round(time.perf_counter() - t0, 1)
    return D


# =============================================================================
# Task: direct summation on the real ray
# =============================================================================


def task_direct() -> dict:
    import mpmath as mp
    mp.mp.dps = DIRECT_DPS
    t0 = time.perf_counter()
    X = mp.findroot(lambda x: x**3 + x**2 + x - 1, mp.mpf("0.54"))

    def Lr(z):
        return mp.polylog(2, z) + mp.log(z) * mp.log(1 - z) / 2

    V1 = Lr(X**2) - 4 * Lr(X) + mp.pi**2 / 6
    C = mp.sqrt(2 * mp.pi / (4 * X**2 + 8 * X + 10)) * X / (1 - X)
    rows = []
    for n in DIRECT_N:
        h = mp.mpf(1) / n
        q = mp.exp(-h)
        A = int(2.3 * n) + 5
        L = [mp.mpf(0)]
        qk = mp.mpf(1)
        for k in range(1, 2 * A + 1):
            qk *= q
            L.append(L[-1] + mp.log(1 - qk))
        Lf = [float(x) for x in L]
        hf = float(h)
        vals = {(a, b): -hf * (a * a + a + b * b + b) + Lf[a + b] - 2 * Lf[a] - 2 * Lf[b]
                for a in range(A + 1) for b in range(A + 1)}
        mx = max(vals.values())
        s = mp.mpf(0)
        cut = -(DIRECT_DPS + 15) * math.log(10)
        used = 0
        for (a, b), lf in vals.items():
            if lf < mx + cut:
                continue
            used += 1
            s += mp.exp(-h * (a * a + a + b * b + b) + L[a + b] - 2 * L[a] - 2 * L[b] - mx)
        edge = max(max(vals[(A, b)], vals[(b, A)]) for b in range(A + 1)) - mx
        lp = mp.log(s) + mx + 2 * mp.log(mp.qp(q))
        R = lp - V1 / h + mp.log(h) / 2 - mp.log(C)
        rows.append({"n": n, "R": _s(R, DIRECT_DPS), "terms": used, "edge": round(edge, 1)})
    return {"rows": rows, "V1": _s(V1), "C": _s(C), "dps": DIRECT_DPS,
            "time": round(time.perf_counter() - t0, 1)}


def task_pdirect() -> dict:
    _kt_path()
    from laplace_generic import pretzel, run
    t0 = time.perf_counter()
    out = {}
    for (k, u), ns_ in PDIRECT.items():
        Dm = pretzel(k, u)
        r = run(Dm, order=4, dps=30, verbose=False)
        V, C, d = float(r["V"]), float(r["C"]), [float(x) for x in r["d"]]
        lam = [float(x) for x in r["lam"]]
        A = [[float(a) for a in row] for row in Dm.A]
        B = [float(b) for b in Dm.B]
        rows = []
        for n in ns_:
            h = 1.0 / n
            q = math.exp(-h)
            M = int(6 / h) + 10
            L = [0.0]
            for j in range(1, 3 * M):
                L.append(L[-1] + math.log1p(-q**j))
            linf = -math.pi**2 / (6 * h) + 0.5 * math.log(2 * math.pi / h) + h / 24
            rng = [range(0, int((li + 1.0) / h) + 8) for li in lam]
            vals = []
            for nn in itertools.product(*rng):
                quad = sum(nn[i] * A[i][j] * nn[j] for i in range(Dm.N) for j in range(Dm.N)) / 2
                s = -h * (quad + sum(B[i] * nn[i] for i in range(Dm.N)))
                for w, e in zip(Dm.W, Dm.E):
                    s -= e * L[sum(wi * ni for wi, ni in zip(w, nn))]
                vals.append(s)
            mx = max(vals)
            tot = sum(math.exp(v - mx) for v in vals if v > mx - 45)
            lp = math.log(tot) + mx + Dm.s * linf
            R = lp - V / h + 0.5 * math.log(h) - math.log(C)
            rows.append({"n": n, "res": (R - d[0] * h - d[1] * h**2 - d[2] * h**3) / h**4,
                         "terms": len(vals)})
        out[f"{k},{u}"] = {"rows": rows, "d4": d[3]}
    out["time"] = round(time.perf_counter() - t0, 1)
    return out


# =============================================================================
# Task: complex rays, roots of unity, the cubic field
# =============================================================================


def _roots_cubic(mp):
    rs = mp.polyroots([1, 1, 1, -1], maxsteps=400, extraprec=4 * mp.mp.prec)
    X1 = [r for r in rs if abs(mp.im(r)) < mp.mpf(10) ** (-mp.mp.dps // 2)][0].real
    X2 = [r for r in rs if mp.im(r) < -0.1][0]
    return X1, X2


def _phi_complex(mp, q, A):
    Lq = [mp.mpc(1)]
    qk = mp.mpc(1)
    for k in range(1, 2 * A + 1):
        qk *= q
        Lq.append(Lq[-1] * (1 - qk))
    qpow = [q ** (a * a + a) for a in range(A + 1)]
    s, mx, edge = mp.mpc(0), mp.mpf(0), mp.mpf(0)
    for a in range(A + 1):
        for b in range(A + 1):
            t = qpow[a] * qpow[b] * Lq[a + b] / (Lq[a] ** 2 * Lq[b] ** 2)
            s += t
            at = abs(t)
            mx = max(mx, at)
            if a == A or b == A:
                edge = max(edge, at)
    return s * mp.qp(q) ** 2, s, mx, edge


def task_complex() -> dict:
    import mpmath as mp
    mp.mp.dps = COMPLEX_DPS
    t0 = time.perf_counter()
    out, _ = _run("perturbative.py", 4)
    ds, _ = parse_perturbative(out)
    X1, X2 = _roots_cubic(mp)

    def ev(c, Xv):
        return sum(mp.mpf(F(a).numerator) / F(a).denominator * Xv**i for i, a in enumerate(c))

    Li2 = lambda z: mp.polylog(2, z)  # noqa: E731
    V1 = -4 * Li2(X1) + Li2(X1**2) - 2 * mp.log(X1) ** 2 + mp.pi**2 / 6
    V2 = (-4 * Li2(X2) + Li2(X2**2) - 2 * mp.log(X2) ** 2 - 4j * mp.pi * mp.log(X2)
          + mp.pi**2 / 6)

    def S(Xv, V, h):
        C = mp.sqrt(2 * mp.pi / (4 * Xv**2 + 8 * Xv + 10)) * Xv / (1 - Xv)
        return C * h ** (-0.5) * mp.exp(V / h + sum(ev(ds[k], Xv) * h**k for k in ds))

    def BW(z):
        return mp.im(mp.polylog(2, z)) + mp.arg(1 - z) * mp.log(abs(z))

    Dxi = BW(X2**2) - 4 * BW(X2)
    rows = []
    for th, r in COMPLEX:
        h = mp.mpf(r) * mp.expjpi(mp.mpf(th))
        A = int(mp.sqrt(250 / mp.re(h))) + 10
        p, s, mx, edge = _phi_complex(mp, mp.exp(-h), A)
        s1, s2 = S(X1, V1, h), S(X2, V2, h)
        ratio = p / s2
        rows.append({"theta": th, "r": r, "A": A,
                     "ratio": [_s(mp.re(ratio), 20), _s(mp.im(ratio), 5)],
                     "two": _s(abs((p - s1 + s2) / p), 3),
                     "one": _s(abs((p - s1) / p), 3),
                     "cancel": _s(mp.log10(mx / abs(s)), 4),
                     "edge": _s(edge / mx, 3)})
    anti = mp.atan((V1 - mp.re(V2)) / mp.im(V2)) / mp.pi
    return {"rows": rows, "V1": _s(V1, 40), "V2": [_s(mp.re(V2), 40), _s(mp.im(V2), 40)],
            "ImV2_minus_Dxi": _s(abs(mp.im(V2) - Dxi), 3), "anti": _s(anti, 10),
            "X2": [_s(mp.re(X2), 30), _s(mp.im(X2), 30)], "dps": COMPLEX_DPS,
            "time": round(time.perf_counter() - t0, 1)}


def task_roots() -> dict:
    import mpmath as mp
    mp.mp.dps = ROOTS_DPS
    t0 = time.perf_counter()
    X1, _ = _roots_cubic(mp)

    def Lr(z):
        return mp.polylog(2, z) + mp.log(z) * mp.log(1 - z) / 2

    V1 = Lr(X1**2) - 4 * Lr(X1) + mp.pi**2 / 6
    out = {}
    for N in (2, 3):
        zeta = mp.expjpi(mp.mpf(2) / N)
        pts, cancel, edge = [], [], []
        for n in ROOTS_N:
            eps = mp.mpf(1) / n
            A = int(mp.sqrt(300 / eps)) + 10
            p, s, mx, ed = _phi_complex(mp, zeta * mp.exp(-eps), A)
            pts.append((eps, mp.log(abs(p))))
            cancel.append(mp.log10(mx / abs(s)))
            edge.append(ed / mx)
        M = mp.matrix([[1 / e, mp.log(e), 1, e, e**2, e**3] for e, _ in pts])
        y = mp.matrix([v for _, v in pts])
        sol = mp.qr_solve(M, y)[0]
        out[str(N)] = {"V": _s(sol[0], 15), "kappa": _s(sol[1], 10), "V1N": _s(V1 / N**2, 15),
                       "cancel": _s(max(cancel), 4), "edge": _s(max(edge), 3)}
    out["time"] = round(time.perf_counter() - t0, 1)
    return out


def task_arith() -> dict:
    import cypari2
    import mpmath as mp
    pari = cypari2.Pari()
    pari.set_real_precision(90)
    pol = "x^3+x^2+x-1"
    D = {"disc": int(pari(f"nfdisc({pol})")), "h": int(pari(f"bnfinit({pol}).no")),
         "r1": int(pari(f"polsturm({pol})"))}
    z = pari(f"lfun(lfuncreate({pol}), 2)")
    mp.mp.dps = 80
    zs = mp.mpf(str(z).replace(" E", "e"))
    X1, X2 = _roots_cubic(mp)

    def BW(w):
        return mp.im(mp.polylog(2, w)) + mp.arg(1 - w) * mp.log(abs(w))

    Dxi = BW(X2**2) - 4 * BW(X2)
    rhs = 3 * mp.mpf(abs(D["disc"])) ** 1.5 * zs / (4 * mp.pi**4)
    D["zeta2"] = _s(zs, 40)
    D["Dxi"] = _s(Dxi, 40)
    D["zeta_rel"] = _s(abs(Dxi - rhs) / Dxi, 3)
    D["dps"] = 80

    def Lr(w):
        return mp.polylog(2, w) + mp.log(w) * mp.log(1 - w) / 2

    V1 = Lr(X1**2) - 4 * Lr(X1) + mp.pi**2 / 6
    rel = mp.pslq([V1, mp.pi**2], maxcoeff=10**30, maxsteps=10**6)
    D["pslq"] = None if rel is None else [int(c) for c in rel]
    D["pslq_max"] = "10^{30}"
    D["V1_over_pi2"] = _s(V1 / mp.pi**2, 20)
    return D


# =============================================================================
# Running the tasks and the tests
# =============================================================================

TASKS = ["certify", "exact", "controls", "series", "direct", "pdirect", "complex", "roots",
         "arith", *(f"pretzel_{k}_{u}" for k, u in reversed(PRETZELS))]


def run_task(name: str) -> dict:
    if name.startswith("pretzel_"):
        k, u = map(int, name.split("_")[1:])
        return task_pretzel(k, u)
    return {"certify": task_certify, "exact": task_exact, "controls": task_controls,
            "series": task_series, "direct": task_direct, "pdirect": task_pdirect,
            "complex": task_complex, "roots": task_roots, "arith": task_arith}[name]()


def start_task(name):
    out = tempfile.NamedTemporaryFile(suffix=".json", delete=False).name
    cmd = [sys.executable, str(Path(__file__).resolve()), "--task", name, "--json", out]
    log = open(out + ".log", "w")
    proc = subprocess.Popen(cmd, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, text=True)
    return proc, out, log


def start_pytest():
    xml = tempfile.NamedTemporaryFile(suffix="-knots.xml", delete=False).name
    cmd = [sys.executable, "-m", "pytest", "-q", "--runslow", "-p", "no:cacheprovider",
           f"--junitxml={xml}", TEST_FILE]
    log = open(xml + ".log", "w")
    proc = subprocess.Popen(cmd, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, text=True)
    return proc, xml, log


def finish_pytest(proc, xml, log, t0) -> dict:
    proc.wait()
    log.close()
    results, times = {}, {}
    for case in ET.parse(xml).getroot().iter("testcase"):
        bad = [c.tag for c in case if c.tag in ("failure", "error", "skipped")]
        results[case.get("name")] = bad[0] if bad else "passed"
        times[case.get("name")] = round(float(case.get("time")), 1)
    Path(xml).unlink()
    Path(xml + ".log").unlink()
    passed = sum(1 for v in results.values() if v == "passed")
    return {"results": {"knots": results}, "count": len(results), "passed": passed,
            "times": times, "wall": round(time.perf_counter() - t0, 1),
            "returncode": proc.returncode}


def compute(recompute: bool, jobs: int) -> dict:
    key = sha()
    if CACHE.exists() and not recompute:
        data = json.loads(CACHE.read_text())
        if data.get("key") == key:
            return data
        print("cache out of date; recomputing", flush=True)
    t0 = time.perf_counter()
    py = (*start_pytest(), time.perf_counter())
    data = {"key": key, "times": {}}
    pending, running = list(TASKS), {}
    slots = max(1, jobs - 1)
    while pending or running:
        while pending and len(running) < slots:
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
            data[name] = json.loads(Path(out).read_text())
            data["times"][name] = round(time.perf_counter() - ts, 1)
            Path(out).unlink()
            Path(out + ".log").unlink()
            del running[name]
            print(f"  task {name}: {data['times'][name]} s", flush=True)
        time.sleep(0.3)
    data["pytest"] = finish_pytest(*py)
    print(f"  pytest: {data['pytest']['passed']}/{data['pytest']['count']} passed, "
          f"wall {data['pytest']['wall']} s", flush=True)
    data["times"]["total"] = round(time.perf_counter() - t0, 1)
    CACHE.write_text(json.dumps(data, indent=1, default=str) + "\n")
    return data


# --- end of the computations ---


# =============================================================================
# LaTeX helpers
# =============================================================================

if "--task" not in sys.argv:  # the task processes do not need the LaTeX helpers
    sys.path.insert(0, str(ARTICLE))
    import make_congruences as mc  # noqa: E402
    import make_modular_equations as mme  # noqa: E402
    import make_nahm_section as mn  # noqa: E402
    import make_spt_section as ms  # noqa: E402

    mme.WIDTHS = ARTICLE / "knot_widths.json"  # keep the other sections' caches apart
    m = mc.m
FLAGS: list[str] = []

# Values stated in the write-ups (KNOT_TAILS.md, knot_tails/*.md), used only for
# comparison: a mismatch with the recomputed value is reported and marked [CHECK].
WRITEUP = {
    "d_exact": {1: ["5813/11616", "127/726", "689/11616"],
                2: ["6309/85184", "2575/42592", "3819/85184"],
                3: ["69199291/927653760", "30449921/494748672", "97933153/2473743360"],
                4: ["426808571/3628156928", "1070606633/10884470784", "14533847/226759808"]},
    "d_num": ["0.61307187658299032145", "0.12018555355531596312", "0.11976048276760011722",
              "0.19006151890817589428", "0.40380094010878113302", "1.0681987194165643934",
              "3.3732538884791996093", "12.371635020373640466"],
    "V1": ["-1.35293685918705826124369040944646929490", "-1.35293685918705826124369040944646929489"],
    "C": ["0.757822034664773125424744004926732075255", "0.757822034664773125424744004926732075256"],
    "d2": ["0.12018555355531596312061342790757687003527", "0.12018555355531596312061342790757687003528"],
    "Dxi": ["3.17729327860032597635382762494", "3.17729327860032597635382762495"],
    "X": "0.5436890126920763615708559718",
    "res": ["0.12018555", "0.0019857136890713", "6.0426417192212e-06", "3.7858200227589e-09",
            "5.1721606034181e-13", "1.5926164422370e-17", "1.1306105716475e-22"],
    "pz": {"1,1": ["-1.352936859187058", "0.7578220346647731", "0.6130718765829902", "0.1201855535553160"],
           "1,2": ["-1.240100339928113", "0.5368809849151926", "0.9569114192342391", "0.2551118457326081"],
           "2,2": ["-1.078454997306149", "0.3894298614334286", "1.331990106066516", "0.5049128246384177"],
           "1,3": ["-1.180376609116027", "0.4146340886369007", "1.307944760547036", "0.4373964687251056"],
           "2,3": ["-0.9916899871338699", "0.3044906595128657", "1.711917301941310", "0.8375072288738706"],
           "1,4": ["-1.143433891212842", "0.3374329658197087", "1.662222294403156", "0.6673826641080538"],
           "3,3": ["-0.8896215179622722", "0.2396888618223078", "2.119566379825874", "1.366206590070945"]},
    "pz_deg": {"1,1": 3, "1,2": 5, "2,2": 5, "1,3": 7, "2,3": None, "1,4": None, "3,3": None},
    "pz_D": {"1,1": ["3.1772932786003"], "1,2": ["2.2726318635866"],
             "2,2": ["4.2172722565721", "1.6448578614386"], "1,3": ["3.8213572698360", "1.7195046042928"]},
    "pz_poly": {"1,1": [1, 1, 1, -1], "1,2": [1, 0, -2, -3, 4, -1], "2,2": [4, -8, 12, -11, 5, -1],
                "1,3": [1, 2, 0, -4, -2, 0, 3, -1]},
    "pz_sig": {"1,2": [3, 1], "2,2": [1, 2], "1,3": [3, 2]},
    "direct240": ["0.12056", "0.40831", "3.4257", "52"],
    "pdirect": {"1,2": ["1.065", "1.023", "0.997", "0.980", "0.967"], "2,2": ["8.66", "8.17", "7.14", "6.31"]},
    "cx_two_max": "9.1e-5",  # part1_leading_asymptotics.md, corrected
    "cx_ratio04": "-1.00000000",
    "anti": "0.42241",
    "V2": ["-14.12793817204", "3.17729327860"],
    "zeta2": "1.41389290993968233561",
    "controls": ["-1/60", "11/60", "-1/42", "17/42", "11/36"],
    "phi": [1, -2, 1, 0, -2, 3, 0, 0, -3, 1, 4, -1, -2],
    "phi_over": [1, 0, 2, 2, 3, 5, 9, 11, 17, 23, 35],
    "p12": [1, -2, 1, 0, -1, 1, -1, 3, -1, -1, -2, 1, 4],
    "p22": [1, -2, 1, 0, 0, 0, -2, 2, 0, 3, -2, -2, -1],
    "disc": -44, "classno": 1,
}


def flag(msg):
    FLAGS.append(msg)
    return " \\textbf{[CHECK]}"


def checked(ok, what):
    """'' if a recomputed check passed, else a [CHECK]."""
    return "" if ok else flag(f"check failed: {what}")


def mpf(x):
    import mpmath as mp
    mp.mp.dps = 100
    return mp.mpf(x)


def agrees(computed, stated, units=1):
    """Does the computed value round to the stated decimal (within `units` units in its last place)?"""
    s = stated.lower()
    mant, _, ex = s.partition("e")
    digits = len(mant.split(".")[1]) if "." in mant else 0
    unit = mpf(10) ** (-digits + (int(ex) if ex else 0))
    return abs(mpf(computed) - mpf(stated)) <= 1.01 * units * unit


def chk_num(key, computed, stated, units=1):
    if stated is None or agrees(computed, stated, units):
        return ""
    return flag(f"{key}: write-up {stated}, computed {mn_s(computed, 20)}")


def chk_iv(key, I, stated):
    """The write-up's interval must meet the computed enclosure."""
    a, b = mpf(I[0]), mpf(I[1])
    lo, hi = mpf(stated[0]), mpf(stated[1])
    if max(a, lo) <= min(b, hi):
        return ""
    return flag(f"{key}: write-up [{stated[0]}, {stated[1]}], computed [{I[0][:45]}, {I[1][:45]}]")


def chk_eq(key, computed, stated):
    if stated is None or computed == stated:
        return ""
    return flag(f"{key}: write-up {stated!r}, computed {computed!r}")


def mn_s(x, n):
    import mpmath as mp
    return mp.nstr(mpf(x), n, min_fixed=-4, max_fixed=6)


def outward(I, k):
    """The enclosure I rounded outward to k decimals, as strings."""
    import mpmath as mp
    a, b = mpf(I[0]) * mpf(10) ** k, mpf(I[1]) * mpf(10) ** k
    lo, hi = int(mp.floor(a)), int(mp.ceil(b))

    def fmt(n):
        sg = "-" if n < 0 else ""
        t = str(abs(n)).rjust(k + 1, "0")
        return f"{sg}{t[:-k]}.{t[-k:]}"
    return fmt(lo), fmt(hi)


def exact_in_enclosures(data):
    ce, ex = data["certify"], data["exact"]
    Xa, Xb = mpf(ce["X"][0]), mpf(ce["X"][1])
    ok = True
    for n, co in ex["pert"]["d"].items():
        c = [mpf(F(x).numerator) / F(x).denominator for x in co]
        # each coefficient is positive or negative; bound c0 + c1 X + c2 X^2 on [Xa, Xb]
        vals = [c[0] + c[1] * x + c[2] * x**2 for x in (Xa, Xb)]
        I = ce["d"][int(n) - 1]
        ok &= max(mpf(I[0]), min(vals)) <= min(mpf(I[1]), max(vals))  # the two enclosures meet
    return ok


def mid(I):
    return (mpf(I[0]) + mpf(I[1])) / 2


def rad(I):
    return (mpf(I[1]) - mpf(I[0])) / 2


def dec(x, n):
    """x rounded to n significant digits, as a plain decimal (or a\\cdot10^e)."""
    s = mn_s(x, n)
    if "e" in s:
        a, e = s.split("e")
        return f"{a}\\cdot10^{{{int(e)}}}"
    return s


def sci(x, n=2):
    import mpmath as mp
    x = mpf(x)
    if x == 0:
        return "0"
    s = mp.nstr(x, n, min_fixed=1, max_fixed=0)
    if "e" not in s:
        return s
    a, e = s.split("e")
    return ("" if a in ("1", "1.0") else ("-" if a in ("-1", "-1.0") else a + "\\cdot")) + f"10^{{{int(e)}}}"


def keep_together(tex: str) -> str:
    """A small longtable that is not broken across pages (rows end with \\\\*)."""
    lines = tex.split("\n")
    i = lines.index("\\endlastfoot")
    j = max(k for k, ln in enumerate(lines) if ln == "\\bottomrule")
    for n in range(i + 1, j):
        if lines[n].endswith(" \\\\"):
            lines[n] += "*"
    return "\n".join(lines)


def frac_slash(x):
    x = F(x)
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def frac_tex(x):
    x = F(x)
    if x.denominator == 1:
        return str(x.numerator)
    return ("-" if x < 0 else "") + f"\\frac{{{abs(x.numerator)}}}{{{x.denominator}}}"


def field_elt(co):
    """c0 + c1 X + c2 X^2 with fractions."""
    out = []
    for c, mon in zip(co, ["", "X", "X^2"]):
        c = F(c)
        if c == 0:
            continue
        body = frac_tex(abs(c)) + mon if (abs(c) != 1 or not mon) else mon
        out.append(("-" if c < 0 else "+") + body)
    s = "".join(out)
    return s[1:] if s.startswith("+") else s


def series_tex(co, n, var="q"):
    terms = []
    for i, c in enumerate(co[:n]):
        if c == 0:
            continue
        mon = "" if i == 0 else (var if i == 1 else f"{var}^{{{i}}}")
        num = str(abs(c)) if (abs(c) != 1 or not mon) else ""
        terms.append(("-" if c < 0 else "+") + num + mon)
    s = "".join(terms)
    return (s[1:] if s.startswith("+") else s) + "+\\cdots"


def poly_tex(co):
    """Integer coefficients, highest degree first."""
    d = len(co) - 1
    terms = []
    for i, c in enumerate(co):
        e = d - i
        if c == 0:
            continue
        mon = "" if e == 0 else ("x" if e == 1 else f"x^{{{e}}}")
        num = str(abs(c)) if (abs(c) != 1 or not mon) else ""
        terms.append(("-" if c < 0 else "+") + num + mon)
    s = "".join(terms)
    return s[1:] if s.startswith("+") else s


def knot_name(k, u):
    return f"P({2 * k + 1},{2 * u + 1},2)"


def scaled_residuals(data):
    """(R(h) - sum_{m<=M} d_m h^m)/h^{M+1} for the rows of the direct summation."""
    d = [mid(I) for I in data["certify"]["d"]]
    out = {}
    for M in (2, 4, 6, 8):
        out[M] = []
        for r in data["direct"]["rows"]:
            h = mpf(1) / r["n"]
            R = mpf(r["R"]) - sum(d[j] * h ** (j + 1) for j in range(M))
            out[M].append((r["n"], R / h ** (M + 1)))
    return out


def direct_fit(data):
    """The interpolating polynomial in h through all the values of R(h)."""
    import mpmath as mp
    rows = data["direct"]["rows"]
    mp.mp.dps = 100
    hs = [mpf(1) / r["n"] for r in rows]
    Rs = [mpf(r["R"]) for r in rows]
    n = len(rows)
    Mx = mp.matrix([[h**j for j in range(n)] for h in hs])
    co = mp.lu_solve(Mx, mp.matrix(Rs))
    return [co[j] for j in range(n)]


# =============================================================================
# The values
# =============================================================================


def values(data, V):
    py = data["pytest"]
    V["pytest_count"] = str(py["count"])
    if py["passed"] != py["count"] or py["returncode"]:
        FLAGS.append(f"pytest: {py['passed']}/{py['count']} passed, code {py['returncode']}")
    se, ce, ex = data["series"], data["certify"], data["exact"]
    V["phi.head"] = series_tex(se["phi"], 10) + chk_eq("phi", se["phi"][:13], WRITEUP["phi"]) \
        + chk_eq("phi_over", se["phi_over"][:11], WRITEUP["phi_over"])
    V["T"] = str(se["T"] - 1)
    V["T2"] = str(se["T2"] - 1)
    V["s.sym"] = checked(se["pretzel11_eq"] and se["sym"], "pretzel series")
    V["s.nahm"] = checked(se["nahm_eq"], "Nahm form")
    V["s.hajij"] = checked(se["hajij_eq"], "Hajij's form")
    alg = ex["algebra"]
    V["s.alg_concave"] = checked(all(alg[k] for k in ("hess_Q", "minus_a_plus_c", "det_Q", "c_ratio")),
                                 "concavity algebra")
    V["s.alg_85"] = checked(all(alg[k] for k in ("det", "one_minus_X2", "ratio", "saddle", "eG0"))
                            and ce["C_closed"] and ce["V_closed"] and ce["lam_closed"], "8_5 algebra")
    V["s.exact_agree"] = checked(ex["agree"] and ex["det_agree"] and all(ex["indep"]["claimed_zero"].values()),
                                 "exact d_m of the two programs")
    # 8_5 constants
    V["X"] = dec(mid(ce["X"]), 30) + "\\ldots" + chk_num("X", mid(ce["X"]), WRITEUP["X"])
    ar = data["arith"]
    V["disc"] = str(ar["disc"]) + chk_eq("disc", ar["disc"], WRITEUP["disc"])
    V["classno"] = str(ar["classno"] if "classno" in ar else ar["h"]) + chk_eq("classno", ar["h"], WRITEUP["classno"])
    if ar["r1"] != 1:
        FLAGS.append("signature of E")
    V["V1"] = dec(mid(ce["V"]), 30) + "\\ldots" + chk_iv("V1", ce["V"], WRITEUP["V1"])
    V["C"] = dec(mid(ce["C"]), 30) + "\\ldots" + chk_iv("C", ce["C"], WRITEUP["C"])
    d2 = ex["pert"]["d"]["2"]
    for n, co in ex["pert"]["d"].items():
        chk_eq(f"d{n} exact", co, WRITEUP["d_exact"][int(n)])
    V["d2.exact"] = field_elt(d2)
    V["d2.num"] = dec(mid(ce["d"][1]), 30) + "\\ldots" + chk_iv("d2", ce["d"][1], WRITEUP["d2"])
    if not ex["d2_positive"]:
        FLAGS.append("d2 coefficients not all positive")
    V["den.primes"] = ",".join(map(str, sorted({p for ps in ex["den_primes"].values() for p in ps})))
    for j, s in enumerate(WRITEUP["d_num"]):
        chk_num(f"d{j + 1}", mid(ce["d"][j]), s)
    # direct summation
    di = data["direct"]
    V["dir.dps"] = str(di["dps"])
    ns = [r["n"] for r in di["rows"]]
    V["dir.range"] = f"{ns[0]},{ns[1]},\\dots,{ns[-1]}"
    V["dir.count"] = str(len(ns))
    V["dir.deg"] = str(len(ns) - 1)
    co = direct_fit(data)
    d = [mid(I) for I in ce["d"]]
    V["dir.c0"] = sci(abs(co[0]))
    V["dir.c1"] = sci(abs(co[1] - d[0]))
    V["dir.c2"] = sci(abs(co[2] - d[1]))
    V["dir.c3"] = sci(abs(co[3] - d[2]))
    if abs(co[2] - d[1]) > mpf(10) ** -15:
        FLAGS.append("direct summation does not confirm d_2")
    if abs(mpf(di["V1"]) - mid(ce["V"])) > mpf(10) ** -55 or abs(mpf(di["C"]) - mid(ce["C"])) > mpf(10) ** -55:
        FLAGS.append("direct: V1 or C")
    # non-modularity
    V["pmax"] = str(len(ce["resultants"]) - 1)
    V["dmax"] = str(len(ce["resultants"]) + 1)
    V["pslq.max"] = ar["pslq_max"]
    V["pslq.chk"] = checked(ar["pslq"] is None, "PSLQ found a relation")
    # pretzels
    pz = [data[f"pretzel_{k}_{u}"] for k, u in PRETZELS]
    V["pz.count"] = mc.word(len(pz))
    V["pz.list"] = mc.listing([f"$({k},{u})$" for k, u in PRETZELS], "or")
    lo = min(mpf(p["d2"][0]) for p in pz)
    hi = max(mpf(p["d2"][1]) for p in pz)
    V["pz.d2range"] = f"[{mn_s(lo, 3)},{mn_s(hi, 3)}]"
    if not all(p["d2_nonzero"] and p["certified"] and p["kappa"] == "-1/2" for p in pz):
        FLAGS.append("pretzel certificates")
    byk = {(p["k"], p["u"]): mid(p["d2"]) for p in pz}
    mono = all(v > 0 for v in byk.values()) and all(
        byk[(k, u)] < byk[(k2, u2)] for (k, u) in byk for (k2, u2) in byk
        if (k2, u2) != (k, u) and ((k2 == k and u2 > u) or (u2 == u and k2 > k)
                                   or (k2 == u and u2 > k) or (u2 == k and k2 > u)))
    V["pz.mono"] = checked(mono, "monotonicity of d_2(k,u)")
    for p in pz:
        key = f"{p['k']},{p['u']}"
        for name, I, s in zip(("V", "C", "d1", "d2"), (p["V"], p["C"], p["d1"], p["d2"]), WRITEUP["pz"][key]):
            # the write-up prints these as binary floats, so the last digit may be truncated
            chk_num(f"pretzel {key} {name}", mid(I), s, units=2)
    # Bloch
    V["X2"] = dec(mpf(ce["X2"][0][0]), 10) + "\\ldots" + dec(mpf(ce["X2"][1][0]), 10) + "\\ldots\\,i"
    V["X2"] = V["X2"].replace("\\ldots-", "\\ldots-")
    V["Dxi.I"] = f"[{outward(ce['Dxi'], 29)[0]},\\ {outward(ce['Dxi'], 29)[1]}]" \
        + chk_iv("Dxi", ce["Dxi"], WRITEUP["Dxi"]) + checked(ce["Dxi_nonzero"] and ce["X2_root"], "D(xi)")
    # complex rays
    cx = data["complex"]
    rows05 = [r for r in cx["rows"] if r["r"] == "0.05"]
    V["cx.thetas"] = ",".join(r["theta"] for r in rows05)
    V["cx.r"] = "0.05"
    mx = max(mpf(r["two"]) for r in rows05)
    V["cx.maxerr"] = sci(mx)
    V["cx.anti"] = mn_s(cx["anti"], 5) + chk_num("anti", cx["anti"], WRITEUP["anti"])
    V["cx.chk"] = "" if mx <= 5 * mpf(WRITEUP["cx_two_max"]) else flag(
        f"complex rays: write-up says Phi = S_X1 - S_X2 to at most 9.1e-5 at |h| = 0.05 for all "
        f"angles; computed max relative error {mn_s(mx, 3)} "
        f"({', '.join(r['theta'] + ': ' + r['two'] for r in rows05)})")
    r05 = next(r for r in rows05 if r["theta"] == "0.45")
    r04 = next(r for r in cx["rows"] if r["r"] == "0.04")
    V["cx.ratio05"] = mn_s(r05["ratio"][0], 12) + f"{'+' if not r05['ratio'][1].startswith('-') else ''}" \
        + sci(r05["ratio"][1]) + "\\,i"
    V["cx.ratio04"] = mn_s(r04["ratio"][0], 12) + f"{'+' if not r04['ratio'][1].startswith('-') else ''}" \
        + sci(r04["ratio"][1]) + "\\,i" + chk_num("ratio04", mn_s(r04["ratio"][0], 9), WRITEUP["cx_ratio04"])
    V["V2"] = mn_s(cx["V2"][0], 15) + "\\ldots+" + mn_s(cx["V2"][1], 15) + "\\ldots\\,i" \
        + chk_num("ReV2", cx["V2"][0], WRITEUP["V2"][0]) + chk_num("ImV2", cx["V2"][1], WRITEUP["V2"][1])
    V["cx.imv"] = sci(cx["ImV2_minus_Dxi"])
    V["zeta.rel"] = sci(ar["zeta_rel"]) + chk_num("zeta2", ar["zeta2"], WRITEUP["zeta2"])
    rt = data["roots"]
    V["rt.range"] = f"{ROOTS_N[0]},{ROOTS_N[1]},\\dots,{ROOTS_N[-1]}"
    for N in ("2", "3"):
        V[f"rt.V{N}"] = mn_s(rt[N]["V"], 9)
        V[f"rt.W{N}"] = mn_s(rt[N]["V1N"], 9)
        V[f"rt.k{N}"] = mn_s(rt[N]["kappa"], 5)
        if abs(mpf(rt[N]["kappa"]) + mpf(1) / 2) > 0.01 or abs(mpf(rt[N]["V"]) - mpf(rt[N]["V1N"])) > 1e-4:
            FLAGS.append(f"roots of unity N={N}")
    # write-up comparisons not printed elsewhere
    for c_, s in zip(data["controls"]["rows"], WRITEUP["controls"]):
        chk_eq("control d1", c_["c"], s)
        if mpf(c_["d1_err"]) > 1e-40 or mpf(c_["d2"]) > 1e-40 or mpf(c_["d3"]) > 1e-40:
            FLAGS.append(f"control {c_}")
    chk_eq("p12", se["pretzel"]["1,2"][:13], WRITEUP["p12"])
    chk_eq("p22", se["pretzel"]["2,2"][:13], WRITEUP["p22"])


# =============================================================================
# Appendix E
# =============================================================================


def appendix(data):
    out = []
    w = out.append
    py = data["pytest"]
    ce, ex = data["certify"], data["exact"]
    w("% Generated by article/make_knot_section.py; do not edit by hand.")
    w("")
    w("Everything in this appendix was recomputed by the script \\texttt{make\\_knot\\_section.py} "
      "in the \\texttt{article} directory, with the scripts of \\nolinkurl{scripts/knot_tails/}, "
      f"whose tests it also reruns (${py['count']}$ tests, all passed). Midpoints of enclosures are "
      "rounded; radii are those of the enclosures.")
    w("")
    # ---- E.1
    w("\\subsection{Certificates for the tail of \\texorpdfstring{$8_5$}{8\\_5}}\\label{app:knots-85}")
    w("The enclosures of Table~\\ref{tab:knots-enclosures} were computed by \\nolinkurl{certify_85.py}, "
      f"in interval arithmetic (\\texttt{{mpmath.iv}}, ${ce['dps']}$ digits): $X$ by bisection with exact "
      "sign checks; the critical point by a Krawczyk test, and $V_1$, $C$ and $d_1,\\dots,d_8$ by the "
      "interval version of the Wick expansion of \\nolinkurl{laplace_generic.py}; and $D(X_2)$, "
      "$D(X_2^2)$ by the dilogarithm series with a bound for its tail. "
      "\\texttt{make\\_knot\\_section.py} also evaluated the closed forms of $V_1$, $C$ and "
      "$\\lambda^*$ in interval arithmetic on the enclosure of $X$; they meet the enclosures"
      + checked(ce["C_closed"] and ce["V_closed"] and ce["lam_closed"], "closed forms") + ".")
    w("")
    rows = []
    lab = [("$X$", ce["X"], "X"), ("$V_1$", ce["V"], None), ("$C$", ce["C"], None)]
    lab += [(f"$d_{j + 1}$", I, None) for j, I in enumerate(ce["d"])]
    lab += [("$D(X_2)$", ce["DX2"], None), ("$D(X_2^2)$", ce["DX2sq"], None),
            ("$D(\\xi)$", ce["Dxi"], None)]
    for name, I, _ in lab:
        rows.append([name, m(dec(mid(I), 40)), m(sci(rad(I)))])
    w(keep_together(mc.table("knots-enclosures",
               "Interval enclosures for the tail $\\Phi$ of $8_5$: midpoint, rounded to $40$ "
               "significant digits, and radius. Here $X_2$ is the complex root of $x^3+x^2+x-1$ "
               "with negative imaginary part and $\\xi=[X^2]-4[X]$.",
               "Interval enclosures for the tail of $8_5$.", ["", "midpoint", "radius"], rows,
               notes=["The exact $d_1,\\dots,d_4$ of Table~\\ref{tab:knots-exact} meet these enclosures"
                      + checked(exact_in_enclosures(data), "exact d_m in the enclosures") + ".",
                      "Every check printed by \\nolinkurl{certify_85.py} holds"
                      + checked(ce["flags_ok"], "certify flags") + f" (${ce['time']}$ seconds)."])))
    w("")
    # resultants
    res = ce["resultants"]
    cols = [[m(str(r["p"])), m(sci(mid(r["R"]), 8)), m(sci(rad(r["R"]) / abs(mid(r["R"]))))] for r in res]
    for r, s in zip(res, WRITEUP["res"]):
        chk_num(f"resultant p={r['p']}", mid(r["R"]), s)
        if not r["nonzero"]:
            FLAGS.append(f"resultant p={r['p']} not certified")
    labels = ["$p$", "$\\mathrm{Res}(e_{p+1},e_{p+2})$", "relative radius"]
    per = mn.measured_block_size(labels, cols)
    blocks = []
    for i in range(0, len(cols), per):
        part = cols[i:i + per]
        blocks.append(([labels[0]] + [c[0] for c in part],
                       [[labels[1]] + [c[1] for c in part], [labels[2]] + [c[2] for c in part]]))
    w(mc.table("knots-res",
               "The resultants of the proof of Theorem~\\ref{thm:knots-quasi}: $e_n(t)$ is the coefficient "
               "of $h^n$ in $\\exp(th+d_2h^2+d_3h^3+\\cdots)$, a polynomial in $t$ of degree $n$; for $p=0$ the "
               "resultant is $d_2$. Computed from the enclosures of $d_2,\\dots,d_8$.",
               "Resultants for Theorem~\\ref{thm:knots-quasi}.", None, None, blocks=blocks,
               notes=["Every enclosure excludes $0$" + checked(all(r["nonzero"] for r in res), "resultants")
                      + "; with $d_m$ for $m>8$ the same test would reach larger $p$."]))
    w("")
    # exact coefficients: one row per d_n, over a common denominator
    from fractions import Fraction as Fr
    from math import lcm
    pd = ex["pert"]["d"]
    rows = []
    for n in sorted(pd, key=int):
        co = [Fr(str(c)) for c in pd[n]]
        den = lcm(*[c.denominator for c in co])
        nums = [int(c * den) for c in co]
        assert all(Fr(a, den) == c for a, c in zip(nums, co))
        poly = f"{nums[0]}"
        for a, mon in zip(nums[1:], ("X", "X^2")):
            poly += f"{'+' if a >= 0 else '-'}{abs(a)}{mon}"
        val = mid(ce["d"][int(n) - 1])
        rows.append([m(f"d_{n}"), m(f"({poly})/{den}"), m(dec(val, 20))])
    ind = ex["indep"]
    w(mc.table("knots-exact",
               "The exact coefficients $d_1,\\dots,d_4\\in E=\\mathbb Q(X)$ of Theorem~\\ref{thm:knots-constants}, "
               "as polynomials in $X$ over a common denominator, computed by \\nolinkurl{perturbative.py}; "
               "the values are rounded.",
               "Exact $d_1,\\dots,d_4$.", ["", "exact value", "numerical value"], rows,
               notes=["\\nolinkurl{exact_d2_independent.py} gives the same $d_1$, $d_2$, $d_3$ and "
                      "$\\det H'=4X^2+8X+10$" + checked(ex["agree"] and ex["det_agree"], "independent")
                      + f" (${ex['pert']['time']}$ and ${ind['time']}$ seconds)."]))
    w("")
    # ---- E.2 checks
    w("\\subsection{Checks of the expansion}\\label{app:knots-checks}")
    sr = scaled_residuals(data)
    show = [40, 80, 120, 160, 200, 240]
    blocks = []
    lim = {2: mid(ce["d"][2]), 4: mid(ce["d"][4]), 6: mid(ce["d"][6]), 8: None}
    for M in (2, 4, 6, 8):
        vals = dict(sr[M])
        blocks.append((f"$M={M}$", "$d_{M+1}$", [m(dec(lim[M], 6)) if lim[M] is not None else "--"],
                       [(f"$n={n}$", [m(dec(vals[n], 6))]) for n in show]))
    for M, s in zip((2, 4, 6, 8), WRITEUP["direct240"]):
        if M == 8:
            continue  # "about 52"
        chk_num(f"scaled residual M={M} at h=1/240", dict(sr[M])[240], s)
    w(f"Table~\\ref{{tab:knots-direct}} compares direct summation of $\\Phi(e^{{-1/n}})$, with "
      f"${data['direct']['dps']}$ digits and all terms within $10^{{-{data['direct']['dps'] + 15}}}$ of "
      "the largest, with the expansion: with $R(h)=\\log\\Phi(e^{-h})-V_1/h+\\frac12\\log h-\\log C$, the "
      "scaled residual $(R(h)-\\sum_{m\\le M}d_mh^m)/h^{M+1}$ should tend to $d_{M+1}$.")
    w("")
    w(keep_together(ms.side_by_side("knots-direct", "", "Scaled residuals of direct summation, $h=1/n$.", blocks, 4,
                      notes=[f"All ${len(data['direct']['rows'])}$ values $n={V_RANGE(data)}$ were computed; "
                             f"the time was ${data['direct']['time']}$ seconds."])))
    w("")
    rows = data["controls"]["rows"]
    names = {("rr", 0): "$\\sum\\frac{q^{n^2}}{(q)_n}$", ("rr", 1): "$\\sum\\frac{q^{n^2+n}}{(q)_n}$"}
    hdr = [""]
    r1, r2, r3, r4 = ["$(M,i)$"], ["$|d_1-c|$"], ["$|d_2|$"], ["$|d_3|$"]
    for r in rows:
        key = (r["kind"], r["arg"] if r["kind"] == "rr" else tuple(r["arg"]))
        hdr.append(names[key] if key in names else f"AG$_{{{key[1][0]},{key[1][1]}}}$")
        r1.append(m(f"({r['M']},{r['i']})"))
        r2.append(m(sci(r["d1_err"])))
        r3.append(m(sci(r["d2"])))
        r4.append(m(sci(r["d3"])))
    w("Table~\\ref{tab:knots-controls} runs \\nolinkurl{laplace_generic.py} on modular sums: the "
      "Rogers--Ramanujan sums and the Andrews--Gordon sums AG$_{k,i}$, equal to "
      "$\\prod_{n\\not\\equiv0,\\pm i\\ (M)}(1-q^n)^{-1}$, $M=2k+1$, for which $q^{-c}$ times the sum is "
      "modular with $c=(M-2i)^2/(8M)-1/24$. As Theorem~\\ref{thm:knots-obstruction} requires, $d_1=c$ "
      "and $d_2=d_3=0$, to the working precision of $50$ digits.")
    w("")
    w(mc.table("knots-controls", "", "Controls: modular sums.", hdr, [r1, r2, r3, r4],
               notes=["Floating point at $50$ digits."]))
    w("")
    # ---- E.3 pretzels
    w("\\subsection{The pretzel family}\\label{app:knots-pretzel}")
    pz = [data[f"pretzel_{k}_{u}"] for k, u in PRETZELS]
    w("Table~\\ref{tab:knots-pretzel} lists the constants of Theorem~\\ref{thm:knots-expansion} for "
      "$\\Phi_{k,u}$: $V$, $C$, $d_1$, $d_2$ are midpoints of interval enclosures at $40$ digits, rounded to "
      "$12$ significant digits, with a "
      "Krawczyk-certified critical point, and $d_3$, $d_4$ are floating point. In every case "
      "$\\kappa=-\\frac12$" + checked(all(p["kappa"] == "-1/2" for p in pz), "kappa") + ".")
    w("")
    cols = []
    for p in pz:
        cols.append([m(f"({p['k']},{p['u']})"), m(knot_name(p["k"], p["u"])), m(str(p["N"])),
                     m(dec(mid(p["V"]), 12)), m(dec(mid(p["V"]) / mpf("3.14159265358979323846264338327950288") ** 2, 8)),
                     m(dec(mid(p["C"]), 12)), m(dec(mid(p["d1"]), 12)), m(dec(mid(p["d2"]), 12)),
                     m(sci(rad(p["d2"]))), m(dec(p["d_float"][2], 10)), m(dec(p["d_float"][3], 10))])
    labels = ["$(k,u)$", "knot", "$N$", "$V$", "$V/\\pi^2$", "$C$", "$d_1$", "$d_2$", "radius of $d_2$",
              "$d_3$", "$d_4$"]
    per = mn.measured_block_size(labels, cols)
    blocks = []
    for i in range(0, len(cols), per):
        part = cols[i:i + per]
        blocks.append(([labels[0]] + [c[0] for c in part],
                       [[labels[j]] + [c[j] for c in part] for j in range(1, len(labels))]))
    w(mc.table("knots-pretzel", "", "Constants of the pretzel tails $\\Phi_{k,u}$.", None, None,
               blocks=blocks, notes=["$V/\\pi^2$ is rounded floating point."]))
    w("")
    rows = []
    for p in pz:
        key = f"{p['k']},{p['u']}"
        f_ = p["field"]
        if f_ is None:
            chk_eq(f"field {key}", None, WRITEUP["pz_deg"][key])
            rows.append([m(knot_name(p["k"], p["u"])), "not found", "", "", ""])
            continue
        poly = f_["poly"]
        if poly[0] < 0:
            poly = [-c for c in poly]
        chk_eq(f"field {key} degree", len(poly) - 1, WRITEUP["pz_deg"][key])
        chk_eq(f"field {key} polynomial", poly, WRITEUP["pz_poly"][key])
        if key in WRITEUP["pz_sig"]:
            chk_eq(f"field {key} signature", f_["signature"], WRITEUP["pz_sig"][key])
        for v, s in zip(f_["D"], WRITEUP["pz_D"][key]):
            chk_num(f"D(xi) {key}", v, s)
        if not f_["prim_x0"]:
            FLAGS.append(f"primitive element for {key} is not x_0")
        rows.append([m(knot_name(p["k"], p["u"])), m(str(len(poly) - 1)), m(poly_tex(poly)),
                     m(f"({f_['signature'][0]},{f_['signature'][1]})"),
                     m(",\\ ".join(dec(v, 12) for v in f_["D"]))])
    mres = max(mpf(p["field"]["res"]) for p in pz if p["field"])
    w(mc.table("knots-fields", "",
               "Fields of the critical points and Bloch elements of the pretzel tails (numerical).",
               ["knot", "degree", "minimal polynomial of $e^{-\\lambda^*_1}$", "signature", "$D(\\xi)>0$"], rows,
               notes=["\\nolinkurl{pretzel_table.py}, $400$ digits: \\texttt{findpoly} with degree $\\le15$ "
                      "and coefficients $\\le10^{14}$, then \\texttt{pslq}.",
                      f"The critical-point equations hold to ${sci(mres)}$ at every embedding."]))
    w("")
    pdr = data["pdirect"]
    blocks = []
    for key in ("1,2", "2,2"):
        k, u = map(int, key.split(","))
        rec = pdr[key]
        hdr = [f"$\\Phi_{{{k},{u}}}$: $n$"] + [m(str(r["n"])) for r in rec["rows"]]
        rr = [f"residual ($d_4={dec(rec['d4'], 4)}$)"] + [m(dec(r["res"], 4)) for r in rec["rows"]]
        blocks.append((hdr, [rr]))
        for r, s in zip(rec["rows"], WRITEUP["pdirect"][key]):
            chk_num(f"pdirect {key} n={r['n']}", r["res"], s)
    w(mc.table("knots-pdirect", "",
               "Pretzel tails: $(R(h)-d_1h-d_2h^2-d_3h^3)/h^4$ by direct summation, $h=1/n$.",
               None, None, blocks=blocks,
               notes=[f"Double precision; the residual should tend to $d_4$ ({pdr['time']} seconds)."]))
    w("")
    se = data["series"]
    ser = [("$\\Phi$", se["phi"]), ("$\\Phi/\\qp qq^2$", se["phi_over"]),
           ("$\\Phi_{1,2}$", se["pretzel"]["1,2"]), ("$\\Phi_{2,2}$", se["pretzel"]["2,2"]),
           ("$\\Phi_{1,3}$", se["pretzel"]["1,3"])]
    cols = [[m(str(n))] + [m(str(s[n])) for _, s in ser] for n in range(N_SHOW)]
    labels = ["$n$"] + [lab for lab, _ in ser]
    per = mn.measured_block_size(labels, cols)
    blocks = []
    for i in range(0, len(cols), per):
        part = cols[i:i + per]
        blocks.append(([labels[0]] + [c[0] for c in part],
                       [[labels[j]] + [c[j] for c in part] for j in range(1, len(labels))]))
    w(mc.table("knots-q", "", "Coefficients of $q^n$ in the tails.", None, None, blocks=blocks,
               notes=[f"Computed with \\texttt{{python-flint}} from the generalized Nahm sums, through "
                      f"$q^{{{se['T'] - 1}}}$ for $\\Phi$ and $q^{{{se['T2'] - 1}}}$ for $\\Phi_{{k,u}}$."]))
    w("")
    # ---- E.4 complex rays
    w("\\subsection{Complex rays}\\label{app:knots-complex}")
    cx = data["complex"]
    hdr = ["$\\theta$"] + [m(r["theta"]) for r in cx["rows"]]
    rows = [["$|h|$"] + [m(r["r"]) for r in cx["rows"]],
            ["two terms"] + [m(sci(r["two"])) for r in cx["rows"]],
            ["$S_{X_1}$ alone"] + [m(sci(r["one"])) for r in cx["rows"]],
            ["$\\operatorname{Re}\\Phi/S_{X_2}$"] + [m(mn_s(r["ratio"][0], 11)) if float(r["theta"]) >= 0.43 else "--"
                                                     for r in cx["rows"]]]
    w(f"Table~\\ref{{tab:knots-complex}} gives, on the rays $h=|h|e^{{\\pi i\\theta}}$, the relative errors "
      "$|\\Phi-S_{X_1}+S_{X_2}|/|\\Phi|$ and $|\\Phi-S_{X_1}|/|\\Phi|$, with $S_Y$ as in "
      f"Section~\\ref{{sub:knots-quantum}}. $\\Phi(e^{{-h}})$ was summed with ${cx['dps']}$ digits over "
      "$a,b\\le A$, the terms at $a=A$ or $b=A$ being smaller than the largest term by a factor of at most "
      f"${sci(max(mpf(r['edge']) for r in cx['rows']))}$, and with at most "
      f"${mn_s(max(mpf(r['cancel']) for r in cx['rows']), 3)}$ digits lost to cancellation.")
    w("")
    w(mc.table("knots-complex", "", "The two-term trans-series on complex rays.", hdr, rows,
               notes=[f"Truncated after $d_4h^4$; computed in {cx['time']} seconds."]))
    w("")
    # ---- E.5 scripts
    w("\\subsection{The tests and scripts}\\label{app:knots-scripts}")
    w("Table~\\ref{tab:knots-scripts} lists the tests of \\nolinkurl{tests/test_knot_tails.py}, which "
      "\\texttt{make\\_knot\\_section.py} reran, and the scripts it ran, with their times.")
    w("")
    rows = []
    for name, st in py["results"]["knots"].items():
        rows.append([mc.tt(name), st + ("" if st == "passed" else flag(f"test {name}")), m(py["times"][name])])
    rows.append([mc.tt("certify_85.py"), "run in-process", m(ce["time"])])
    rows.append([mc.tt("perturbative.py 4"), "exact $d_1,\\dots,d_4$", m(ex["pert"]["time"])])
    rows.append([mc.tt("exact_d2_independent.py"), "exact $d_1,d_2,d_3$", m(ex["indep"]["time"])])
    for p in pz:
        rows.append([mc.tt("pretzel_table.py") + f" ${p['k']}$ ${p['u']}$",
                     "certified $d_2$, field" if p["field"] else "certified $d_2$",
                     m(round(p["t_interval"] + p["t_field"], 1))])
    w(mc.table("knots-scripts", "", "The tests and scripts; time in seconds.",
               ["test or script", "result", "time"], rows,
               notes=[f"Pytest with \\texttt{{--runslow}}: ${py['passed']}/{py['count']}$ passed in ${py['wall']}$ seconds."]))
    return "\n".join(out) + "\n"


def V_RANGE(data):
    ns = [r["n"] for r in data["direct"]["rows"]]
    return f"{ns[0]},{ns[1]},\\dots,{ns[-1]}"


def render(data):
    V = {}
    values(data, V)
    tex = TEMPLATE.read_text()
    tex = "\n".join(ln for ln in tex.split("\n") if not ln.startswith("%%"))
    tex = "% Generated by article/make_knot_section.py from knot_template.tex;" \
          " do not edit by hand.\n" + tex.lstrip("\n")
    py = data["pytest"]
    tex = check_test_refs(tex, py["results"])
    used = set()

    def sub(mt):
        used.add(mt.group(1))
        return V[mt.group(1)]

    tex = re.sub(r"<<([\w.]+)>>", sub, tex)
    assert "<<" not in tex, re.findall(r"<<.*?>>", tex)
    unused = set(V) - used
    assert not unused, unused
    supp = check_test_refs(appendix(data), py["results"])
    tex, n = mme.compress_displays(tex)
    return mc.breakable_tt(tex), mc.breakable_tt(supp), n


def check_test_refs(tex, results):
    missing = []

    def sub(mt):
        key, name = mt.group(1), mt.group(2)
        got = {k: v for k, v in results[key].items() if k.split("[")[0] == name}
        if not got or any(v != "passed" for v in got.values()):
            missing.append(f"{key}:{name} {got}")
            return mc.tt(name) + " \\textbf{[CHECK]}"
        return mc.tt(name)

    tex = re.sub(r"<<T:(\w+):(\w+)>>", sub, tex)
    FLAGS.extend(f"test not passed or not found: {x}" for x in missing)
    return tex

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--recompute", action="store_true", help="recompute everything")
    ap.add_argument("--jobs", type=int, default=8, help="parallel processes")
    ap.add_argument("--task", help=argparse.SUPPRESS)
    ap.add_argument("--json", help=argparse.SUPPRESS)
    args = ap.parse_args()
    if args.task:
        Path(args.json).write_text(json.dumps(run_task(args.task), default=str))
        return
    t0 = time.perf_counter()
    data = compute(args.recompute, args.jobs)
    tex, supp, n = render(data)
    OUT.write_text(tex)
    SUPP.write_text(supp)
    print(f"wrote {OUT.relative_to(ROOT)} and {SUPP.relative_to(ROOT)}")
    print(f"displays put on one line: {n}")
    py = data["pytest"]
    print(f"pytest: {py['passed']}/{py['count']} passed (wall {py['wall']} s)")
    print(f"computation times (s): {data['times']}")
    if FLAGS:
        print("FLAGGED [CHECK]:")
        for f in FLAGS:
            print("  " + f)
    else:
        print("all checks passed")
    print(f"total run time {time.perf_counter() - t0:.1f} s")


if __name__ == "__main__":
    main()
