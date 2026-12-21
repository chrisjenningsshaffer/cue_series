"""Write the article's Section 7 (truncated theta series) and Appendix F.

Run from the repository root:

    .venv/bin/python article/make_merca_section.py              # from the cache
    .venv/bin/python article/make_merca_section.py --recompute  # recompute everything

The prose is in article/merca_template.tex. Every number, formula and table in it
is a placeholder <<name>>, filled here. Nothing is copied from MERCA_SERIES.md or
merca_series/*.md: the values are recomputed by running the scripts of
scripts/merca/ on a fresh copy (their output files are deleted first), or by this
script. Where a write-up states a value, the recomputed value is compared with it,
and a mismatch is printed and marked [CHECK] in the LaTeX. A reference
<<T:merca:test_name>> prints the test's name and asserts that the test passed when
this script ran tests/test_merca_series.py under pytest (with --runslow).

The computations run as separate processes, in parallel:

* c615:     c615/numerics.py, twovar.py, verify_proof.py, zeros.py (Theorems A, B);
* c615_ids: c615/verify_identities.py (every identity of the proof of Theorem A);
* dprime:   small/dprime.py (the inequality D' <= 0 for all S < R);
* small:    small/ds_numerics.py, ds_large.py (Ding--Sun), zhou_numerics.py, and
            checks/conj40_41.py (KMR's Conjecture 40);
* search:   second_class/search_all.py, runs A--E in full, then check_hits.py,
            first_class.py and qneg_check.py on their output;
* crit:     second_class/criterion_scan.py, both scans in full, and crit_summary.py;
* sc_misc:  second_class/kmr_structure.py, prove_hits.py (all identities),
            validate.py, asymptotics.py; and, with the library functions of these
            scripts, the characters of KMR's Theorems 1--10 and of their q -> -q
            images, exact cusp-order ratios rho, the formula for n_theta, and the
            constants c_n of the heuristic, in exact arithmetic;
* display:  sympy checks of the identities displayed in the proofs, as typeset.

Each task's result is cached in article/merca_data.json under a key made from the
scripts, the test file, the library module they use, and the source of the task;
pytest is cached the same way. Display widths are measured in TeX with
make_modular_equations.measure (cache article/merca_widths.json).
"""

from __future__ import annotations

import argparse
import hashlib
import inspect
import json
import re
import shutil
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MS = ROOT / "scripts" / "merca"
ARTICLE = ROOT / "article"
TEMPLATE = ARTICLE / "merca_template.tex"
OUT = ARTICLE / "sections" / "merca.tex"
SUPP = ARTICLE / "sections" / "merca_tables.tex"
CACHE = ARTICLE / "merca_data.json"

VERSION = 1  # bump to invalidate the cache after changing a computation
TEST_FILE = "tests/test_merca_series.py"
LIBRARY = ["src/cue_series/mock.py", "src/cue_series/generalized_eta.py", "src/cue_series/series.py"]
PROCS = 10   # processes for the searches and the criterion scans

# the runs, with the arguments recorded in merca_series/*.md
C615_RUNS = [("numerics.py", "12", "8", "5000"), ("twovar.py", "200", "8"),
             ("verify_proof.py", "150", "8"), ("zeros.py", "20", "6", "1500")]
DPRIME_ARGS = ("200", "8", "30", "50", "12", "8", "1500")
DS_NUM_ARGS = ("5", "6", "800")
DS_LARGE = ("20000", "3,1,4,2;5,2,4,2;3,1,3,1;5,1,5,3")
DS_LEMMA = ("40000", "3,1,4,2;5,2,4,2;7,3,5,1;7,5,5,3;2,1,3,1;5,3,2,1", "lemma")
ZHOU_ARGS = ("300", "12", "10")
SEARCHES = [("A", "all", "2", "20000"), ("B", "24P", "1", "5000"), ("C", "all", "2", "2000", "--H=4"),
            ("D", "all", "2", "3000", "--B=12"), ("E", "all", "2", "1500", "--allb=1")]
CRITS = [("all", "all", "2", "12000"), ("pr", "24pr", "200")]
SEARCH8 = ("F", "all", "2", "900", "--H=8")   # outside the space: sign period 8h
PROVE_WHICH = ("kmr240", "qneg240", "first", "h4odd", "kmr840", "qneg840")


def _files_hash(h_):
    for p in sorted(MS.rglob("*.py")):
        h_.update(str(p.relative_to(ROOT)).encode())
        h_.update(p.read_bytes())
    for f in [TEST_FILE, *LIBRARY]:
        h_.update(f.encode())
        h_.update((ROOT / f).read_bytes())


def task_key(name: str) -> str:
    h_ = hashlib.sha1(f"{VERSION}:{name}".encode())
    _files_hash(h_)
    fn = TASK_FUNCS[name] if name in TASK_FUNCS else None
    srcs = [inspect.getsource(f) for f in (_copy_scripts, _run, _outs)]
    if fn is not None:
        srcs.append(inspect.getsource(fn))
    else:
        srcs += [inspect.getsource(start_pytest), inspect.getsource(finish_pytest)]
    for s in srcs:
        h_.update(s.encode())
    return h_.hexdigest()


# =============================================================================
# Running the scripts on a copy
# =============================================================================


def _copy_scripts() -> Path:
    """A fresh copy of scripts/merca with every output file removed."""
    d = Path(tempfile.mkdtemp(prefix="merca-")) / "merca"
    shutil.copytree(MS, d, ignore=shutil.ignore_patterns("__pycache__"))
    for p in list(d.rglob("*.out")) + list(d.rglob("*.jsonl")) + list(d.rglob("*.log")):
        p.unlink()
    return d


def _run(d: Path, sub: str, script: str, *args, timeout=7200):
    """Run d/sub/script with args in its folder; (stdout, seconds)."""
    t0 = time.perf_counter()
    out = subprocess.run([sys.executable, script, *args], cwd=d / sub, capture_output=True,
                         text=True, timeout=timeout)
    assert out.returncode == 0, (sub, script, args, out.stderr[-3000:])
    return out.stdout, round(time.perf_counter() - t0, 1)


def _outs(d: Path, sub: str, names) -> dict:
    return {n: (d / sub / n).read_text() for n in names}


# =============================================================================
# The tasks
# =============================================================================


def task_c615() -> dict:
    d = _copy_scripts()
    D = {"times": {}, "args": {}}
    for script, *args in C615_RUNS:
        _, t = _run(d, "c615", script, *args)
        D["times"][script] = t
        D["args"][script] = list(args)
    D["out"] = _outs(d, "c615", [s.replace(".py", ".out") for s, *_ in C615_RUNS])
    shutil.rmtree(d.parent)
    return D


def task_c615_ids() -> dict:
    d = _copy_scripts()
    _, t = _run(d, "c615", "verify_identities.py")
    D = {"time": t, "out": (d / "c615" / "verify_identities.out").read_text()}
    shutil.rmtree(d.parent)
    return D


def task_dprime() -> dict:
    d = _copy_scripts()
    _, t = _run(d, "small", "dprime.py", *DPRIME_ARGS)
    D = {"time": t, "args": list(DPRIME_ARGS), "out": (d / "small" / "dprime.out").read_text()}
    shutil.rmtree(d.parent)
    return D


def task_small() -> dict:
    d = _copy_scripts()
    D = {"times": {}}
    _, D["times"]["ds_numerics"] = _run(d, "small", "ds_numerics.py", *DS_NUM_ARGS)
    _, D["times"]["ds_large"] = _run(d, "small", "ds_large.py", *DS_LARGE)
    _, D["times"]["ds_lemma"] = _run(d, "small", "ds_large.py", *DS_LEMMA)
    _, D["times"]["zhou_numerics"] = _run(d, "small", "zhou_numerics.py", *ZHOU_ARGS)
    D["out"] = _outs(d, "small", ["ds_numerics.out", "ds_large.out", "zhou_numerics.out"])
    D["conj40"], D["times"]["conj40_41"] = _run(d, "checks", "conj40_41.py")
    D["args"] = {"ds_numerics": DS_NUM_ARGS, "ds_large": DS_LARGE, "ds_lemma": DS_LEMMA,
                 "zhou": ZHOU_ARGS}
    shutil.rmtree(d.parent)
    return D


def task_search() -> dict:
    d = _copy_scripts()
    D = {"times": {}, "out": {}}
    for tag, *args in SEARCHES:
        _, D["times"][tag] = _run(d, "second_class", "search_all.py", tag, *args, f"--procs={PROCS}")
        D["out"][tag] = (d / "second_class" / f"search_{tag}.out").read_text()
    # the hits with ntheta >= 4, from the jsonl files (b, signs, period, max|e|)
    D["hits4"] = {}
    for tag, *_ in SEARCHES:
        rows = []
        for line in (d / "second_class" / f"search_{tag}.jsonl").read_text().splitlines():
            r = json.loads(line)
            for h in r["hits"]:
                if r["ntheta"] >= 4:
                    rows.append([r["K"], r["ntheta"], h[0], h[1], h[2], h[3]])
        D["hits4"][tag] = sorted(rows)
    _, D["times"]["check_hits"] = _run(d, "second_class", "check_hits.py", "A", "B", "C", "D")
    _, D["times"]["first_class"] = _run(d, "second_class", "first_class.py", "A", "B")
    _, D["times"]["qneg_check"] = _run(d, "second_class", "qneg_check.py")
    D["out"].update(_outs(d, "second_class", ["check_hits.out", "first_class.out", "qneg_check.out"]))
    shutil.rmtree(d.parent)
    return D


def task_crit() -> dict:
    d = _copy_scripts()
    D = {"times": {}, "out": {}}
    for tag, *args in CRITS:
        _, D["times"][tag] = _run(d, "second_class", "criterion_scan.py", tag, *args, f"--procs={PROCS}")
        D["out"][tag] = (d / "second_class" / f"crit_{tag}.out").read_text()
    _, D["times"]["summary"] = _run(d, "second_class", "crit_summary.py")
    D["out"]["summary"] = (d / "second_class" / "crit_summary.out").read_text()
    # exact ntheta = 4 shapes of the 24pr scan are in crit_pr.out; keep the per-K maxima of
    # the full scan too (rho rounded as the scan stores it)
    best = {}
    for line in (d / "second_class" / "crit_all.jsonl").read_text().splitlines():
        r = json.loads(line)
        if r["skipped"]:
            continue
        nonprod = [t[1] for t in r["types"] if t[2] != 0]
        prods = [t[0] for t in r["types"] if t[2] == 0]
        best[r["K"]] = [r["ntheta"], max(nonprod) if nonprod else None, prods, len(r["types"])]
    D["all_best"] = best
    shutil.rmtree(d.parent)
    return D


def task_sc_misc() -> dict:
    d = _copy_scripts()
    sc = d / "second_class"
    D = {"times": {}}
    _, D["times"]["kmr_structure"] = _run(d, "second_class", "kmr_structure.py")
    _, D["times"]["prove_hits"] = _run(d, "second_class", "prove_hits.py", *PROVE_WHICH)
    _, D["times"]["validate"] = _run(d, "second_class", "validate.py")
    _, D["times"]["asymptotics"] = _run(d, "second_class", "asymptotics.py")
    D["out"] = _outs(d, "second_class", ["kmr_structure.out", "prove_hits.out", "validate.out",
                                         "asymptotics.out"])
    # in-process computations with the scripts' own library functions
    t0 = time.perf_counter()
    sys.path.insert(0, str(sc))
    import os
    cwd = os.getcwd()
    os.chdir(sc)
    try:
        from charlib import decompose, even_characters, pure_tensor_patterns
        from criterion import criterion
        from engine import ntheta, period_U, roots_mod, search_class
        from kmr_structure import KMR

        # (1) characters of KMR 1--10 and of their q -> -q images
        chars = {}
        for th, (K, b, tf) in KMR.items():
            h = period_U(K)
            H = 2 * h
            RH = roots_mod(K, b, H)
            pos = [S for S in range(b, b + H) if (S % H) in set(RH)]
            psi = {S % H: (-1) ** tf(n) for n, S in enumerate(pos)}
            free = {S: psi[S] for S in RH if 2 * S <= H}
            dec, names, g = decompose(K, b, H, free)
            per_h = all(psi[s] == psi[(s + h) % H] for s in psi)
            alt_h = all(psi[s] == -psi[(s + h) % H] for s in psi)
            # q -> -q: psi(S)(-1)^{(S^2-b^2)/K}, at sign period 2H
            H2 = 2 * H
            RH2 = roots_mod(K, b, H2)
            img = {S: psi[S % H] * (-1) ** ((S * S - b * b) // K) for S in RH2}
            img_per_H = all(img[S] == img[(S + H) % H2] for S in RH2)
            Hq = H if img_per_H else H2
            freeq = {S: img[S] for S in roots_mod(K, b, Hq) if 2 * S <= Hq}
            decq, namesq, gq = decompose(K, b, Hq, freeq)
            chars[th] = {"K": K, "b": b, "h": h, "dec": {k: str(v) for k, v in dec.items()},
                         "per_h": per_h, "alt_h": alt_h, "img_period": Hq,
                         "dec_img": {k: str(v) for k, v in decq.items()}}
        D["chars"] = chars

        # (2) exact rho of the even characters (pure tensors) at 840 and 240
        rho = {}
        for K, Hm in ((840, 2), (840, 4), (240, 2), (420, 2), (210, 2)):
            H = Hm * period_U(K)
            rows = []
            for nm, psi in even_characters(K, 1, H):
                r = criterion(K, 1, psi, H)
                rows.append([nm, str(24 * r[0]), str(r[1])])
            rho[f"{K}:{Hm}"] = rows
        D["rho_chars"] = rho

        # (3) exact best rho over pure tensors at period 2h, for the moduli named in the text
        best = {}
        for K in (165, 336, 462, 672, 840, 960, 1320, 1560, 1680, 1848, 1920, 2184):
            H = 2 * period_U(K)
            res = [criterion(K, 1, psi, H) for _, psi in pure_tensor_patterns(K, 1, H)]
            if any(r is None for r in res):
                best[K] = None
                continue
            vals = [24 * r[0] for r in res]
            non = [v for v in vals if v != 1]
            best[K] = [str(max(vals)), str(max(non)) if non else None, len(vals),
                       sum(1 for v in vals if v == 1)]
        D["best_exact"] = best

        # (4) the formula for ntheta against direct counting
        import sympy

        def nth_formula(K):
            f = sympy.factorint(K)
            om = len([p for p in f if p > 2])
            v2 = f.get(2, 0)
            if om == 0 and v2 <= 3:
                return 1
            return 2 ** (om - 1) if v2 <= 3 else 2 ** om
        NTH_MAX = 5000
        bad = [K for K in range(2, NTH_MAX) if nth_formula(K) != ntheta(K)]
        D["ntheta"] = {"max": NTH_MAX, "bad": bad,
                       "values": {K: ntheta(K) for K in (15, 16, 20, 21, 48, 120, 168, 210, 240, 420,
                                                         840, 1680)}}

        # (5) the product forms of the KMR theorems (b = 1 classes searched directly)
        prods = {}
        for K in (840, 240):
            r = search_class(K, 1)
            prods[K] = [[sorted(p.items()), L, e] for p, L, e in r["hits"]]
        D["hits_b1"] = prods
    finally:
        os.chdir(cwd)
        sys.path.remove(str(sc))

    # (6) the constants c_n of the heuristic, exactly: Y = distance from w (uniform on R/12Z)
    # to {+-1, +-5} + 12Z, S(u) = P(Y > u), c_n = int_0^2 2u S(u)^n du
    import sympy as sp
    u = sp.symbols("u")
    gaps = [4, 2, 4, 2]   # 1 -> 5 -> 7 -> 11 -> 13

    def S_(lo, hi):
        # S(u) on [lo, hi]: sum over gaps g with 2u < g of (g - 2u)/12
        return sum((g - 2 * u) for g in gaps if g > 2 * lo) / 12
    cn = {}
    for n in (1, 2, 3, 4, 8, 16):
        val = sp.integrate(2 * u * S_(0, 1) ** n, (u, 0, 1)) + sp.integrate(2 * u * S_(1, 2) ** n, (u, 1, 2))
        cn[n] = str(sp.nsimplify(val))
    EX = sp.integrate(2 * u * S_(0, 1), (u, 0, 1)) + sp.integrate(2 * u * S_(1, 2), (u, 1, 2))
    D["cn"] = cn
    D["EX"] = str(EX)
    D["time_inprocess"] = round(time.perf_counter() - t0, 1)
    shutil.rmtree(d.parent)
    return D


def task_search8() -> dict:
    """Run F: every K <= 900 at sign period 8h, and the least sign period of each hit."""
    d = _copy_scripts()
    sc = d / "second_class"
    D = {}
    _, D["time"] = _run(d, "second_class", "search_all.py", *SEARCH8, f"--procs={PROCS}")
    D["out"] = (sc / f"search_{SEARCH8[0]}.out").read_text()
    import os
    cwd = os.getcwd()
    os.chdir(sc)
    sys.path.insert(0, str(sc))
    try:
        from engine import period_U, roots_mod
        Hm = int(SEARCH8[-1].split("=")[1])
        rows = []
        for line in (sc / f"search_{SEARCH8[0]}.jsonl").read_text().splitlines():
            r = json.loads(line)
            if not r["hits"]:
                continue
            K = r["K"]
            h = period_U(K)
            H = Hm * h
            RH = roots_mod(K, 1, H)
            free = [S for S in RH if 2 * S <= H]
            for hit in r["hits"]:
                pat = {S: (1 if c == "+" else -1) for S, c in zip(free, hit[1])}
                full = {S: (pat[S] if 2 * S <= H else pat[H - S]) for S in RH}
                least = next((m_ for m_ in range(1, Hm + 1) if Hm % m_ == 0
                              and all(full[S] == full[(S + m_ * h) % H] for S in RH)), Hm)
                rows.append([K, r["ntheta"], hit[0], least, hit[2], hit[3]])
        D["hits"] = rows
    finally:
        os.chdir(cwd)
        sys.path.remove(str(sc))
    shutil.rmtree(d.parent)
    return D


def task_display() -> dict:
    """sympy checks of the identities displayed in the proofs, in the article's notation."""
    from itertools import combinations

    import sympy as sp

    t0 = time.perf_counter()
    x, y, a, z, Q, U, X, v, w, t = sp.symbols("x y a z Q U X v w t")
    R = {}

    def zero(e):
        return sp.simplify(sp.together(e)) == 0

    def br(C, var=z):
        return sum(var**i for i in range(C))

    def qp(c, base, n):
        r = sp.Integer(1)
        for i in range(n):
            r *= 1 - c * base**i
        return r

    # Lemma (Ramanujan): g_m, the two recurrences, and g_0 + H_1 = 1 - a
    def g(m, aa):
        return (-1)**m * aa**(2 * m) * Q**(m * (m - 1) // 2) / qp(-aa, Q, m + 1)
    R["lemma_rec"] = all(zero(a**3 * Q * g(m - 1, a * Q) + a * (1 + a) * Q**m * g(m, a)) for m in range(1, 7)) \
        and all(zero((1 + a * Q**m) * g(m, a) - (1 + a * Q**(m + 1)) * g(m + 1, a)
                     - (1 + a * (1 + a) * Q**m) * g(m, a)) for m in range(0, 7)) \
        and zero(g(0, a) + (1 + a * Q) * g(1, a) - (1 - a))
    # the second identity: f_m(a) - a^3 Q^2 f_m(aQ) = r_m - r_{m+1}, r_m = f_m(a)(1 - a^2 Q^{m+1})
    def f(m, aa):
        return (-1)**m * aa**(2 * m) * Q**(m * (m + 1) // 2) / qp(-aa * Q, Q, m)
    R["lemma_rec"] = R["lemma_rec"] and all(
        zero(f(m, a) - a**3 * Q**2 * f(m, a * Q) - (f(m, a) * (1 - a**2 * Q**(m + 1))
                                                   - f(m + 1, a) * (1 - a**2 * Q**(m + 2)))) for m in range(0, 7)) \
        and zero(f(0, a) * (1 - a**2 * Q) - (1 - a**2 * Q))
    # pairing
    R["pairing"] = all(zero(g(2 * j, a) + g(2 * j + 1, a) - a**(4 * j) * Q**(j * (2 * j - 1))
                            * (1 + a * Q**(2 * j + 1) - a**2 * Q**(2 * j)) / qp(-a, Q, 2 * j + 2))
                       for j in range(0, 4))

    # tail identity, exactly as displayed, as series in Q with z symbolic, for k = 1..4
    def tail_ok(k, NQ=60):
        an = lambda n: n * (3 * n - 1) // 2  # noqa: E731
        bn = lambda n: n * (3 * n + 1) // 2  # noqa: E731
        lhs = 0
        for n in range(k, 40):
            for nn in (n, -n):
                e = nn * (3 * nn + 1) // 2
                if e <= NQ:
                    lhs -= Q**e * (z**(-3 * nn) - z**(3 * nn + 1))
        mk = Q**an(k) * z**(1 - 3 * k)

        def Gs(aa):
            return sum(aa**(3 * m) * Q**(m * (3 * m - 1) // 2) * (1 - aa * Q**m) for m in range(0, 12))
        rhs = sp.expand(mk * (Gs(Q**k / z) - z**(6 * k - 1) * Gs(Q**k * z)))
        diff = sp.expand(lhs - rhs)
        return all(sp.degree(term, Q) > NQ for term in sp.Add.make_args(diff)) if diff != 0 else True
    R["tail"] = all(tail_ok(k) for k in range(1, 5))

    # subset expansion (Lemma), M = 1..3, z^L symbolic (w = z^L)
    def lemma_subsets(M):
        xs = sp.symbols(f"xi0:{M}")
        dd = (1 - z)
        pp = 1
        for xi in xs:
            dd *= (1 - xi) * (1 - z**2 * xi)
            pp *= (1 - xi**2) * (1 - z**4 * xi**2)
        Delta = (1 + U - X) / sp.prod([1 + xi for xi in xs]) \
            - w * (1 + U * z**2 - X * z**4) / sp.prod([1 + z**2 * xi for xi in xs])
        rhs = 0
        for r in range(M + 1):
            for I in combinations(range(M), r):
                yI = sp.prod([z**2 * xs[i] for i in I])
                zC = w * z**(-2 * r)
                b_ = lambda e: (1 - zC * z**e) / (1 - z)  # noqa: E731
                rhs += yI * (b_(0) + U * b_(2) - X * b_(4))
        return zero(Delta / dd - rhs / pp)
    R["subsets"] = all(lemma_subsets(M) for M in range(1, 4))

    # (W1), (W0) and J_C, with [C] = (1 - w z^e)/(1 - z) for C + e, w = z^C
    bb = lambda e: (1 - w * z**e) / (1 - z)  # noqa: E731
    Y = X * z**4
    R["W1"] = zero(bb(0) + U * bb(2) - U * v * bb(4)
                   - (bb(0) * (1 - U * v * z**4) + U * bb(2) * (1 - v) + U * v * z**4 * bb(-2)))
    W0 = bb(0) + X * z * bb(2) - X * bb(4)
    R["W0"] = zero(W0 - (bb(0) - X * (1 + w * z**3)))
    JC = w / z / (1 - X) + 1 / (1 - Y) + (z - w / z) / (1 - z) / ((1 - X) * (1 - Y))
    R["JC"] = zero(W0 - (1 - X) * (1 - Y) * JC)
    # the case k = 1, j = 0, in the variables x, y (z = x, Q = xy) as displayed
    zz, QQ = x, x * y
    Xs, bs = y**2, x**2 * y**4
    E = (1 - y**2) * (1 - x**4 * y**2)

    def Jc(C):
        return (br(C, zz) - Xs * (1 + zz**(C + 3))) / E
    lhs = (Jc(5) + (QQ * zz + QQ**2 * zz) * Jc(3) + QQ**3 * zz**2 * Jc(1)) / ((1 - bs) * (1 - x**6 * y**4))
    J5 = x**4 / (1 - y**2) + 1 / (1 - x**4 * y**2) + (x + x**2 + x**3) / E
    J3 = x**2 / (1 - y**2) + 1 / (1 - x**4 * y**2) + x / E
    rhs = ((J5 + x**3 * y**2 * J3 + x**5 * y**3 + x**2 * y * ((x + x**2) / (1 - y**2) + 1 / (1 - x**4 * y**2)))
           / ((1 - x**2 * y**4) * (1 - x**6 * y**4)) + x**7 * y**3 / (E * (1 - x**6 * y**4)))
    R["k1j0"] = zero(lhs - rhs) and zero(Jc(5) - J5) and zero(Jc(3) - J3)
    # the D' combination: W_C(w, wv) + w z^2 W_{C-2}(w, wv) = K_C numerator
    Wc = lambda C, uu, ww: br(C) + uu * br(C + 2) - ww * br(C + 4)  # noqa: E731
    R["dprime_comb"] = all(sp.expand(Wc(C, w, w * v) + w * z**2 * Wc(C - 2, w, w * v)
                                     - (br(C) * (1 + w) * (1 + w * z**2) - w * v * (br(C + 4) + w * z**2 * br(C + 2))))
                           == 0 for C in range(4, 12))
    # Wu's Lemma 2.3 coefficient formulas (2.21), (2.22), against the series of K_C
    def hseq(aa, tt):
        return sum(tt**i for i in range(aa + 1)) if aa >= 0 else 0
    tt = z**2
    ok23 = True
    CMAX, AMAX, BMAX = 9, 3, 2
    R["lemma23_range"] = [CMAX, AMAX, BMAX]
    for C in range(4, CMAX + 1):
        num = br(C) * (1 + w) * (1 + w * tt) - w * v * (br(C + 4) + w * tt * br(C + 2))
        # series of num / ((1-v)(1-v t)(1-w^2)(1-w^2 t^2)) to v^4 w^6
        ser = sp.expand(num * sum(v**A * hseq(A, tt) for A in range(5))
                        * sum(w**(2 * B) * hseq(B, tt**2) for B in range(4)))
        P = sp.Poly(ser, v, w)
        for A in range(AMAX + 1):
            for B in range(BMAX + 1):
                odd = P.coeff_monomial(v**A * w**(2 * B + 1))
                f21 = hseq(B, tt**2) * (z**4 * br(C - 4) * hseq(A - 1, tt) + br(C) * (tt + tt**A))
                even = P.coeff_monomial(v**A * w**(2 * B))
                if B == 0:
                    f22 = br(C) * hseq(A, tt)
                else:
                    f22 = br(C) * hseq(A, tt) * tt**(2 * B) + hseq(B - 1, tt**2) * (
                        (br(2) + z**4 * br(C - 4)) * hseq(A - 1, tt) + br(C) * (tt + tt**A))
                ok23 &= sp.expand(odd - f21) == 0 and sp.expand(even - f22) == 0
    R["lemma23"] = bool(ok23)
    # symmetric form: dividing the numerator by 1 - x
    n_ = sp.symbols("n", integer=True, positive=True)
    R["symmetric"] = all(sp.expand(sp.cancel((x**(1 - 3 * n) - x**(3 * n)) / (1 - x))
                                   - sum(x**s for s in range(1 - 3 * n, 3 * n))) == 0
                         and sp.expand(sp.cancel((x**(-3 * n) - x**(3 * n + 1)) / (1 - x))
                                       - sum(x**s for s in range(-3 * n, 3 * n + 1))) == 0
                         for n in range(1, 6))
    # Ding--Sun: the first moments of the numerators
    mom = True
    for k in range(1, 9):
        rng = range(-k, k)
        mom &= sum((-1)**j * j * (j + 1) // 2 for j in rng) == 0
        mom &= sum((-1)**j * j for j in rng) == -k * (-1)**k
    R["ds_moments"] = bool(mom)
    R["time"] = round(time.perf_counter() - t0, 1)
    return {k: (bool(v) if k not in ("time", "lemma23_range") else v) for k, v in R.items()}


TASK_FUNCS = {"c615": task_c615, "c615_ids": task_c615_ids, "dprime": task_dprime, "small": task_small,
              "search": task_search, "search8": task_search8, "crit": task_crit, "sc_misc": task_sc_misc, "display": task_display}
# the long tasks first
TASKS = ["crit", "search", "sc_misc", "c615_ids", "dprime", "c615", "small", "search8", "display"]


# =============================================================================
# Running the tasks and the tests
# =============================================================================


def start_task(name):
    out = tempfile.NamedTemporaryFile(suffix=".json", delete=False).name
    cmd = [sys.executable, str(Path(__file__).resolve()), "--task", name, "--json", out]
    log = open(out + ".log", "w")
    proc = subprocess.Popen(cmd, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, text=True)
    return proc, out, log


def start_pytest():
    xml = tempfile.NamedTemporaryFile(suffix="-merca.xml", delete=False).name
    cmd = [sys.executable, "-m", "pytest", "-q", "--runslow", "-p", "no:cacheprovider",
           f"--junitxml={xml}", TEST_FILE]
    log = open(xml + ".log", "w")
    proc = subprocess.Popen(cmd, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, text=True)
    return proc, xml, log


SUITE_TIME = [0.0]


def finish_pytest(proc, xml, log, t0) -> dict:
    proc.wait()
    log.close()
    results, times = {}, {}
    tree = ET.parse(xml).getroot()
    suites = [tree] if tree.tag == "testsuite" else list(tree.iter("testsuite"))
    SUITE_TIME[0] = round(sum(float(x.get("time")) for x in suites), 1)
    for case in tree.iter("testcase"):
        bad = [c.tag for c in case if c.tag in ("failure", "error", "skipped")]
        results[case.get("name")] = bad[0] if bad else "passed"
        times[case.get("name")] = round(float(case.get("time")), 1)
    Path(xml).unlink()
    Path(xml + ".log").unlink()
    passed = sum(1 for v in results.values() if v == "passed")
    return {"results": {"merca": results}, "count": len(results), "passed": passed,
            "times": times, "wall": SUITE_TIME[0],
            "returncode": proc.returncode}


def compute(recompute: bool, jobs: int, only=()) -> dict:
    cache = json.loads(CACHE.read_text()) if CACHE.exists() else {}
    tasks = cache.get("tasks", {})
    t0 = time.perf_counter()
    keys = {n: task_key(n) for n in TASKS}  # now, before this file can change on disk
    todo = [n for n in TASKS if recompute or n in only or tasks.get(n, {}).get("key") != keys[n]]
    pkey = task_key("pytest")
    py_todo = recompute or "pytest" in only or cache.get("pytest", {}).get("key") != pkey
    if not todo and not py_todo:
        return cache
    print(f"computing: {', '.join(todo + (['pytest'] if py_todo else []))}", flush=True)
    py = (*start_pytest(), time.perf_counter()) if py_todo else None
    pending, running = list(todo), {}
    slots = max(1, jobs - (1 if py else 0))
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
            tasks[name] = {"key": keys[name], "data": json.loads(Path(out).read_text()),
                           "wall": round(time.perf_counter() - ts, 1)}
            Path(out).unlink()
            Path(out + ".log").unlink()
            del running[name]
            print(f"  task {name}: {tasks[name]['wall']} s", flush=True)
            cache["tasks"] = tasks
            CACHE.write_text(json.dumps(cache, indent=1, default=str) + "\n")
        time.sleep(0.5)
    if py:
        cache["pytest"] = {"key": pkey, **finish_pytest(*py)}
        print(f"  pytest: {cache['pytest']['passed']}/{cache['pytest']['count']} passed, "
              f"wall {cache['pytest']['wall']} s", flush=True)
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
    import make_modular_equations as mme  # noqa: E402
    import make_nahm_section as mn  # noqa: E402

    mme.WIDTHS = ARTICLE / "merca_widths.json"  # keep the other sections' caches apart
    m = mc.m
FLAGS: list[str] = []
NOTES: list[str] = []  # discrepancies in the write-ups that do not affect the article

# Values stated in the write-ups (MERCA_SERIES.md, merca_series/*.md), used only for
# comparison: a mismatch with the recomputed value is reported and marked [CHECK].
WRITEUP = {
    "bf_series": [-1, -1, -1, -1, -1, 0, -1, -1],       # q^3 .. q^10 (c615.md section 2)
    "num_cases": 528,
    "zeros_cases": 1140,
    "zero_examples": {(5, 1, 1): (3, 5, 1), (7, 3, 2): (20, 5, 3), (13, 1, 2): (60, 11, 1),
                      (20, 1, 2): (95, 75, 20)},       # (D_k, last zero m, number of zeros)
    "k1_iso": [(1, 1), (5, 1), (1, 3), (9, 3)],
    "c40_zeros_k1": [3, 5, 7, 9],
    "ds_last": {(3, 1, 4, 2): (1100, 957), (5, 2, 4, 2): (1827, 1568), (3, 1, 3, 1): (193, 132),
                (5, 1, 5, 3): (6041, 5681)},
    "ds_ratio_3142": ["0.23", "0.55", "0.75"],
    "ds_counts": {"odd": 90, "even": 60, "even_late": 49},
    "dprime_cases": 1056,
    "runs": {"A": dict(patterns=6460252562, nodes=209515, hits={2: 3618, 4: 5, 8: 0}, wall=138),
             "B": dict(patterns=152509002712, nodes=111992, hits={2: 1408, 4: 3, 8: 0}, wall=33),
             "C": dict(patterns=10746012494, nodes=43204, hits={2: 1076, 4: 8, 8: 0}, wall=8),
             "D": dict(patterns=435028, nodes=26832, hits={2: 746, 4: 5, 8: 0}, wall=4),
             "E": dict(patterns=4083170, nodes=875072, hits={2: 31474, 4: 26, 8: 0}, wall=96)},
    "crit_all": dict(K=2961, decided=2953, types=25400, hits=5, max4="0.6667", max4K=462,
                     max8="0.4097", max8K=1680),
    "crit_pr": dict(K=946, types=7568, hits=1, max4="0.6667", max4K=1848),
    "rho840": ["1", "5/9", "19/36", "5/12", "17/48", "49/144", "7/24", "17/72"],
    "best24pr": {1320: "11/18", 1848: "2/3", 1560: "4/7", 2184: "15/28"},
    "far": {(47, 53): "0.427", (19, 131): "0.437"},
    "shape3": "0.4329",  # second_class.md, corrected
    "cn": {1: "1", 2: "23/54", 3: "32/135", 4: "62/405", 8: "14768/295245"},
    "valence": {"240q": (120, 148), "240": (240, 592, 448), "840": (105, 148), "840q": (420, 2036, 960)},
    "first_class": {"A": 3618, "B": 1408},
    "validate": {"local": 132, "patterns": 4620, "classes": 13038},
    "zhou_d3fail": [1, 2, 3, 5],
}


def flag(msg):
    FLAGS.append(msg)
    return " \\textbf{[CHECK]}"


def checked(ok, what):
    """'' if a recomputed check passed, else a [CHECK]."""
    return "" if ok else flag(f"check failed: {what}")


def chk_eq(key, computed, stated):
    if stated is None or computed == stated:
        return ""
    return flag(f"{key}: write-up {stated!r}, computed {computed!r}")


def frac_tex(x):
    x = F(x)
    if x.denominator == 1:
        return str(x.numerator)
    return ("-" if x < 0 else "") + f"{abs(x.numerator)}/{x.denominator}"


def dfrac_tex(x):
    x = F(x)
    if x.denominator == 1:
        return str(x.numerator)
    return ("-" if x < 0 else "") + f"\\tfrac{{{abs(x.numerator)}}}{{{x.denominator}}}"


def dec(x, n=3):
    return f"{float(F(x)):.{n}f}"


def group_digits(n):
    """10746012494 -> '10\\,746\\,012\\,494'."""
    s = str(n)
    out = []
    while len(s) > 3:
        out.insert(0, s[-3:])
        s = s[:-3]
    out.insert(0, s)
    return "\\,".join(out)


def sci(n, d=2):
    """an integer as a\\cdot10^e with d significant digits."""
    e = len(str(n)) - 1
    if e < 4:
        return str(n)
    a = round(n / 10**e, d - 1)
    return f"{a:.{d - 1}f}\\cdot10^{{{e}}}"


def keep_together(tex: str) -> str:
    """A small longtable that is not broken across pages (rows end with \\\\*)."""
    lines = tex.split("\n")
    i = lines.index("\\endlastfoot")
    j = max(k for k, ln in enumerate(lines) if ln == "\\bottomrule")
    for n in range(i + 1, j):
        if lines[n].endswith(" \\\\"):
            lines[n] += "*"
    return "\n".join(lines)


def blocks_by_width(labels, cols):
    """Split transposed columns into blocks by measured width (as in Appendix A)."""
    per = mn.measured_block_size(labels, cols)
    out = []
    for i in range(0, len(cols), per):
        part = cols[i:i + per]
        out.append(([labels[0]] + [c[0] for c in part],
                    [[labels[j]] + [c[j] for c in part] for j in range(1, len(labels))]))
    return out


CHAR_TEX = {"chi-4": "\\chi_{-4}", "t8": "\\chi_8", "t16": "t_{16}"}


def char_tex(name):
    if name == "1":
        return "1"
    parts = name.split("*")
    if "chi-4" in parts and "t8" in parts:
        parts = ["chi-8"] + [p for p in parts if p not in ("chi-4", "t8")]
    out = []
    for p in parts:
        if p == "chi-8":
            out.append("\\chi_{-8}")
        elif p in CHAR_TEX:
            out.append(CHAR_TEX[p])
        else:
            out.append(f"\\varepsilon_{{{p[1:]}}}")
    return "".join(out)


# =============================================================================
# Parsing the outputs
# =============================================================================


def ints(s):
    return [int(x) for x in re.findall(r"-?\d+", s)]


def parse_numerics(out):
    lines = out.splitlines()
    hdr = dict(re.findall(r"(\w+)=(\d+)", lines[0]))
    ce = dict((int(e), int(c)) for c, e in re.findall(r"\((-?\d+)\)q\^(\d+)", lines[1]))
    neg = lines[2].split(":", 1)[1].strip()
    bf = re.search(r"fails \(some positive coeff of F\): (\d+) of (\d+)", lines[3])
    rows = []
    for ln in lines[4:]:
        mt = re.match(r"R=\s*(\d+) S=\s*(\d+) k=(\d+) gcd=(\d+) lowest=(-?\d+) min=(-?\d+) #zeros=(\d+)", ln)
        if mt:
            rows.append(tuple(int(x) for x in mt.groups()))
    return {"R": int(hdr["RMAX"]), "K": int(hdr["KMAX"]), "N": int(hdr["N"]), "ce": ce,
            "neg_none": neg == "none", "bf_fail": int(bf.group(1)), "cases": int(bf.group(2)),
            "rows": rows}


def parse_zeros(out):
    lines = out.splitlines()
    hdr = dict(re.findall(r"(\w+)=(\d+)", lines[0]))
    mt = re.search(r"cases: (\d+); mismatches with predicted zero pattern: (\d+)", lines[1])
    rows = {}
    for ln in lines[3:]:
        p = ln.split()
        if len(p) == 6 and p[0].isdigit():
            R, S, k, D = map(int, p[:4])
            rows[(R, S, k)] = (D, None if p[4] == "None" else int(p[4]), int(p[5]))
    return {"R": int(hdr["RMAX"]), "K": int(hdr["KMAX"]), "N": int(hdr["N"]),
            "cases": int(mt.group(1)), "mismatch": int(mt.group(2)), "rows": rows}


def parse_twovar(out):
    lines = out.splitlines()
    D = int(re.search(r"D=(\d+)", lines[0]).group(1))
    K = int(re.search(r"k <= (\d+)", lines[0]).group(1))
    ks = {}
    for ln in lines:
        mt = re.match(r"k=(\d+): negatives=(\d+) below_m_k=(\d+) coeff\(m_k\)=(\d+) m_k=x\^(-?\d+) u\^(\d+)"
                      r" \|Z\|=(\d+) \(a\+b<=(\d+)\)(.*)", ln)
        if mt:
            k = int(mt.group(1))
            ks[k] = {"neg": int(mt.group(2)), "below": int(mt.group(3)), "coeff": int(mt.group(4)),
                     "mk": (int(mt.group(5)), int(mt.group(6))), "box": int(mt.group(8)),
                     "rest": mt.group(9)}
    iso = {}
    for ln in lines:
        mt = re.match(r"\s+k=1, b=(\d+): isolated zeros a in \[(.*?)\], all a >= (\d+)", ln)
        if mt:
            iso[int(mt.group(1))] = ([int(x) for x in mt.group(2).split(",") if x.strip()], int(mt.group(3)))
    b4 = re.search(r"k=1, b>=(\d+): Z = \{a=0\} u \{a>=2b\+4\}: (\w+)", out)
    uni = re.findall(r"\(x,Q\)-form k=(\d+): Q-degree<=(\d+): symmetric x<->1/x: (\w+); "
                     r"coefficients of each Q\^N nonincreasing in \|t\| and >=0: (\w+)", out)
    return {"D": D, "K": K, "ks": ks, "iso": iso, "b4": (int(b4.group(1)), b4.group(2) == "True"),
            "uni": uni, "HG": "G_k == H_k/(Qx,Q/x;Q) for k=1..8 in the box: True" in out,
            "qpi": "symmetric quintuple identity holds in the box: True" in out}


def k1_zero_rule(tv):
    """The isolated points of Z_1 and the check that the computed zero set is Z_1 in the box."""
    iso_pts = []
    ok = True
    b0, ok4 = tv["b4"]
    for b in range(0, b0):
        zs, thr = tv["iso"][b]
        rule_thr = 5 if b == 0 else 2 * b + 4
        if b == 0:
            ok &= zs == [] and thr == 5
            continue
        ok &= 0 in zs and thr <= rule_thr
        iso_pts += [(a, b) for a in zs if a != 0]
        iso_pts += [(a, b) for a in range(thr, rule_thr)]
    for b in range(b0, max(tv["iso"]) + 1):
        zs, thr = tv["iso"][b]
        ok &= zs == [0] and thr == 2 * b + 4
    return sorted(iso_pts, key=lambda p: (p[1], p[0])), ok and ok4


def parse_ds(small):
    out = small["out"]
    ds = {}
    for ln in out["ds_large.out"].splitlines():
        mt = re.match(r"form (\w) R=(\d+) S=(\d+) k=(\d+) l=(\d+) N=(\d+): #neg=(\d+) last neg=(-?\d+)", ln)
        if mt:
            f_, R, S, k, l, N, nneg, last = mt.groups()
            ds[(int(R), int(S), int(k), int(l), f_)] = (int(last), int(nneg), int(N))
    lem = {}
    for ln in out["ds_large.out"].splitlines():
        mt = re.match(r"lemma check form (\w) R=(\d+) S=(\d+) k=(\d+) l=(\d+): P\(1\)=(-?\d+), "
                      r"P'\(1\)=(-?\d+) \(predicted (-?\d+)\) \| (.*)", ln)
        if mt:
            f_, R, S, k, l, P1, Pp, pred, rest = mt.groups()
            ratios = [(int(n), float(r)) for n, r in re.findall(r"n=(\d+): Y/\(-P'\(1\)Phi\)=(-?[\d.]+)", rest)]
            lem[(int(R), int(S), int(k), int(l), f_)] = (int(P1), int(Pp), int(pred), ratios)
        mt = re.match(r"lemma check P=1-q\^S R=(\d+) S=(\d+): \[q\^(\d+)\]/\(S Phi\) = ([\d.]+)", ln)
        if mt:
            lem[(int(mt.group(1)), int(mt.group(2)), "1-q^S")] = (int(mt.group(3)), float(mt.group(4)))
    num = out["ds_numerics.out"]
    summ = {}
    for f_, par, a, b, c in re.findall(r"\('(\w)', (\d)\): \[(\d+), (\d+), (\d+)\]", num):
        summ[(f_, int(par))] = (int(a), int(b), int(c))
    hdr = re.search(r"R <= (\d+), l < k <= (\d+), n <= (\d+)", num)
    return ds, lem, summ, tuple(int(x) for x in hdr.groups())


def parse_dprime(out):
    p1 = re.findall(r"k=(\d+): (\d+) j-pieces; expansion == -D'_k: (\w+); negatives: (\d+); terms outside "
                    r"m'_k\*Z\[\[x,u\]\]: (\d+); coeff of m'_k = (\d+) \(([\d.]+)s\)", out)
    hdr1 = re.search(r"# Part 1: two-variable check, x-,u-exponents <= (\d+), k <= (\d+)", out)
    hdr2 = re.search(r"# Part 2: Lemma 2.3, 4 <= C <= (\d+), total degree <= (\d+)", out)
    hdr3 = re.search(r"# Part 3: q-series from the definition, R <= (\d+), all 1 <= S < R, k <= (\d+), "
                     r"exponents <= (\d+)", out)
    p3 = re.search(r"Part 3: (\d+) cases \(D' and D\), (\d+) nonzero coefficients in total, "
                   r"all signs as conjectured: (\w+)", out)
    return {"p1": [(int(k), int(j), e == "True", int(n), int(o), int(c), float(t)) for k, j, e, n, o, c, t in p1],
            "D": int(hdr1.group(1)), "K": int(hdr1.group(2)), "C": int(hdr2.group(1)), "TD": int(hdr2.group(2)),
            "R": int(hdr3.group(1)), "KQ": int(hdr3.group(2)), "N": int(hdr3.group(3)),
            "cases": int(p3.group(1)), "nz": int(p3.group(2)), "ok3": p3.group(3) == "True",
            "ok1": "Part 1 ALL OK: True" in out, "ok2": "Part 2 Lemma 2.3 positivity (within truncation) OK: True" in out}


def parse_search(out):
    hdr = re.search(r"# search (\w): mode=(\w+) range=\[(\d+),(\d+)\] B=(\d+) H=(\d+)h\s+wall=(\d+)s\s+cpu=(\d+)s", out)
    l2 = re.search(r"# K values: (\d+); classes: (\d+); patterns \(2\^\(free-1\) summed\): (\d+); DFS nodes: (\d+)", out)
    l3 = re.search(r"# ntheta=1 classes not searched \(both patterns are single JTP products\): (\d+)", out)
    l4 = re.search(r"# hits by ntheta: (\{.*?\}); unresolved leaves: (\d+)", out)
    hits = {int(k): int(v) for k, v in re.findall(r"(\d+): (\d+)", l4.group(1))}
    return {"mode": hdr.group(2), "lo": int(hdr.group(3)), "hi": int(hdr.group(4)), "B": int(hdr.group(5)),
            "H": int(hdr.group(6)), "wall": int(hdr.group(7)), "cpu": int(hdr.group(8)),
            "Ks": int(l2.group(1)), "classes": int(l2.group(2)), "patterns": int(l2.group(3)),
            "nodes": int(l2.group(4)), "skipped": int(l3.group(1)), "hits": hits,
            "unres": int(l4.group(2))}


def parse_crit(out):
    hdr = re.search(r"wall=(\d+)s cpu=(\d+)s", out)
    l2 = re.search(r"# K values: (\d+), decided: (\d+), skipped \(2-part too large\): (\d+); pure-tensor types "
                   r"checked: (\d+)", out)
    hits = re.findall(r"HIT K=(\d+) ntheta=(\d+) type\[(.*?)\] rho=([\d.]+)", out)
    mx = re.findall(r"ntheta=(\d+): rho_max=([\d.]+) at K=(\d+)", out)
    skip = re.search(r"# skipped K: (.*)", out)
    best = {int(K): r for K, r in re.findall(r"K=(\d+) best_rho=([\d.]+)", out)}
    return {"wall": int(hdr.group(1)), "cpu": int(hdr.group(2)), "Ks": int(l2.group(1)),
            "decided": int(l2.group(2)), "skipped": int(l2.group(3)), "types": int(l2.group(4)),
            "hits": [(int(K), int(n), t) for K, n, t, _ in hits],
            "max": {int(n): (r, int(K)) for n, r, K in mx},
            "skiplist": [int(x) for x in skip.group(1).split()] if skip else [], "best": best}


def parse_prove(out):
    rows = []
    for ln in out.splitlines():
        mt = re.match(r"(.*?): K=(\d+) b=(\d+) H=(\d+) RHS period (\d+); (\d+) theta terms \(t=q\^\(1/(\d+)\)\); "
                      r"holds=(\w+); valence formula on Gamma_1\((\d+)\), bound (\d+); checked to t\^(\d+); "
                      r"(\d+) cusps; ([\d.]+)s", ln)
        if mt:
            g = mt.groups()
            rows.append({"label": g[0], "K": int(g[1]), "b": int(g[2]), "H": int(g[3]), "L": int(g[4]),
                         "terms": int(g[5]), "d": int(g[6]), "holds": g[7] == "True", "N": int(g[8]),
                         "bound": int(g[9]), "checked": int(g[10]), "cusps": int(g[11]), "time": float(g[12])})
    return rows


def parse_kmr(out):
    ths = {}
    cur = None
    for ln in out.splitlines():
        mt = re.match(r"=== Theorem (\d+): K=(\d+) b=(\d+)\s+h=(\d+)\s+sign period H=(\d+)", ln)
        if mt:
            cur = int(mt.group(1))
            ths[cur] = {"K": int(mt.group(2)), "b": int(mt.group(3)), "h": int(mt.group(4)),
                        "terms": [], "pairs": [], "lhs": None}
            continue
        if cur is None:
            continue
        mt = re.match(r"\s+theta\[c=(\d+)\]: ([+-])q\^(\d+) (.*)", ln)
        if mt:
            ths[cur]["terms"].append((int(mt.group(1)), mt.group(2), int(mt.group(3)), jparse(mt.group(4))))
        mt = re.match(r"\s+pair \((\d+),(\d+)\) -> ([+-])q\^(\d+) (.*?)\s+\[", ln)
        if mt:
            ths[cur]["pairs"].append((int(mt.group(1)), int(mt.group(2)), mt.group(3), int(mt.group(4)),
                                      jparse(mt.group(5))))
        mt = re.match(r"\s+LHS = ([+-])q\^(\d+) (.*)", ln)
        if mt:
            ths[cur]["lhs"] = (mt.group(1), int(mt.group(2)), jparse(mt.group(3)))
        if ln.startswith("=== transfer"):
            cur = None
    transfer = re.findall(r"K=(\d+) b=(\d+): (\d+) hit types; equal to b=1: (\w+)", out)
    return ths, transfer


def jparse(s):
    """'(q^a,q^{L-a};q^L)^e ... (q^L;q^L)^e' -> (L, {residue: exponent})."""
    E = {}
    L = None
    for a, b, Lm, e in re.findall(r"\(q\^(\d+)(?:,q\^(\d+))?;q\^(\d+)\)\^(-?\d+)", s):
        L = int(Lm)
        E[int(a)] = E.get(int(a), 0) + int(e)
        if b:
            E[int(b)] = E.get(int(b), 0) + int(e)
    return L, E


def pattern(L, factors):
    """exponents {residue mod L: e} of prod (q^a; q^m)^{+-1}, m | L."""
    E = {}
    for a, mod, e in factors:
        for r in range(a % mod, L, mod):
            rr = r if r else L
            E[rr] = E.get(rr, 0) + e
    return {k: v for k, v in E.items() if v}


def theta_J(a, mod, L):
    return pattern(L, [(a, mod, 1), (mod - a, mod, 1), (mod, mod, 1)])


def quint(c, N, L):
    """Q_N(q^c) = (q^c, q^{N-c}, q^N; q^N)(q^{N+2c}, q^{N-2c}; q^{2N})."""
    return pattern(L, [(c, N, 1), (N - c, N, 1), (N, N, 1), (N + 2 * c, 2 * N, 1), (N - 2 * c, 2 * N, 1)])


def fpat(A, B_, L):
    """f(q^A, q^B) = (-q^A, -q^B, q^{A+B}; q^{A+B}) as exponents, with (-x;Q) = (x^2;Q^2)/(x;Q)."""
    M = A + B_
    return pattern(L, [(2 * A, 2 * M, 1), (A, M, -1), (2 * B_, 2 * M, 1), (B_, M, -1), (M, M, 1)])


def pmul(*ps):
    E = {}
    for p in ps:
        for k, v in p.items():
            E[k] = E.get(k, 0) + v
    return {k: v for k, v in E.items() if v}


def pinv(p):
    return {k: -v for k, v in p.items()}


def qpow(e):
    return "q" if e == 1 else f"q^{{{e}}}"


def identify_kmr(ths):
    """TeX of the four theta terms, the two pairs and the right side of each theorem, each checked
    against kmr_structure's computed exponent patterns."""
    res = {}
    ok = True
    for th, T in ths.items():
        K, h = T["K"], T["h"]
        terms, pairs = [], []
        for c, sg, s, (L, E) in T["terms"]:
            sgn = "" if sg == "+" else "-"
            pre = sgn + ("" if s == 0 else ("q" if s == 1 else f"q^{{{s}}}"))
            if K == 840:
                a = (105 - c) // 2
                ok &= theta_J(a, 105, L) == E
                terms.append(f"{c}\\colon {pre}J_{{{a},105}}")
            else:
                ok &= fpat(60 + c, 60 - c, L) == E
                terms.append(f"{c}\\colon {pre}f(q^{{{60 + c}}},q^{{{60 - c}}})")
        for c1, c2, sg, s, (L, E) in T["pairs"]:
            sgn = "" if sg == "+" else "-"
            pre = sgn + ("" if s == 0 else ("q" if s == 1 else f"q^{{{s}}}"))
            ok &= (c1 - c2) % (h // 3) == 0 or (c1 + c2) % (h // 3) == 0
            ok &= (c1 - c2) % 3 != 0 or (c1 + c2) % 3 != 0
            if K == 840:
                d = next(g for g in range(1, 18) if pmul(theta_J(2 * g, 35, L), {35: 1}, pinv(theta_J(g, 35, L))) == E)
                pairs.append(f"({c1},{c2})\\colon {pre}J_{{{2 * d},35}}J_{{35}}/J_{{{d},35}}")
            else:
                cc = next(g for g in range(1, 20) if quint(g, 40, L) == E)
                pairs.append(f"({c1},{c2})\\colon {pre}Q({qpow(cc)})")
        sg, s, (L, E) = T["lhs"]
        ok &= sg == "+" and s == 0
        rhs = None
        for den in (1, 2):
            dpat = pattern(L, [(den, 5, -1), (5 - den, 5, -1)])
            for a in ((1, 2, 3) if K == 840 else (1, 3)):
                num = theta_J(a, 7, L) if K == 840 else quint(a, 8, L)
                if pmul(num, dpat) == E:
                    nm = f"J_{{{a},7}}" if K == 840 else f"Q_8({qpow(a)})"
                    rhs = f"{nm}/\\qp{{{qpow(den)},{qpow(5 - den)}}}{{q^5}}"
                    rhs_data = (a, den)
        ok &= rhs is not None
        res[th] = {"terms": terms, "pairs": pairs, "rhs": rhs, "rhs_data": rhs_data, "b": T["b"], "K": K}
    return res, ok


# =============================================================================
# The values
# =============================================================================


def T(data, name):
    return data["tasks"][name]["data"]


def values(data, V):
    py = data["pytest"]
    V["pytest_count"] = str(py["count"])
    if py["passed"] != py["count"] or py["returncode"]:
        FLAGS.append(f"pytest: {py['passed']}/{py['count']} passed, code {py['returncode']}")
    c6 = T(data, "c615")
    sm = T(data, "small")
    disp = T(data, "display")
    # --- KMR's Conjecture 40 (checks/conj40_41.py)
    lines = sm["conj40"].splitlines()
    z1 = ints(re.search(r"Conj40 k=1: .*?zeros at n>=g_k: \[(.*?)\]", sm["conj40"]).group(1))
    ok40 = "k=1: zero below g_k: True" in sm["conj40"] and "negatives: []" in lines[0]
    for k in range(2, 6):
        ln = next(x for x in lines if x.startswith(f"Conj40 k={k}:"))
        g = k * (3 * k + 1) // 2
        ok40 &= f"zeros at n>=g_k: [{g + 1}]" in ln and ln.endswith("negatives: []") and "below g_k: True" in ln
    extra = [n for n in z1 if n != 2 + 1]  # the conjecture allows only g_1 + 1 = 3
    V["c40.extra"] = ",".join(str(n) for n in extra)
    V["c40.chk"] = checked(ok40, "Conjecture 40 numerics") + chk_eq("c40", z1, WRITEUP["c40_zeros_k1"])
    # --- numerics.py
    nu = parse_numerics(c6["out"]["numerics.out"])
    ce = [nu["ce"].get(e, 0) for e in range(3, 11)]
    terms = []
    for e in sorted(nu["ce"])[:8]:
        c = nu["ce"][e]
        terms.append(("-" if c < 0 else "+") + (str(abs(c)) if abs(c) != 1 else "") + f"q^{{{e}}}")
    s = "".join(terms) + "-\\cdots"
    V["bf.series"] = (s[1:] if s.startswith("+") else s) + chk_eq("bf series", ce, WRITEUP["bf_series"])
    if any(c > 0 for c in nu["ce"].values()) or min(nu["ce"]) != 3:
        FLAGS.append("BF counterexample is not -q^3 - ...")
    V["num.cases"] = str(nu["cases"]) + chk_eq("numerics cases", nu["cases"], WRITEUP["num_cases"])
    V["num.R"], V["num.K"], V["num.N"] = str(nu["R"]), str(nu["K"]), str(nu["N"])
    V["num.chk"] = checked(nu["neg_none"] and nu["bf_fail"] == nu["cases"]
                           and len(nu["rows"]) == nu["cases"], "numerics.py signs")
    # lowest exponents against D_k
    okD = all(low == (3 * k - 1) * (k * R - 2 * S) // 2 for R, S, k, g, low, mn_, nz in nu["rows"])
    V["num.chk"] += checked(okD, "lowest exponent D_k")
    # --- verify_identities, verify_proof, display checks
    ids = T(data, "c615_ids")["out"]
    V["disp.A"] = checked(all(disp[k] for k in ("lemma_rec", "pairing", "tail", "subsets", "W1", "W0", "JC",
                                                 "k1j0", "symmetric")), "display checks (Theorem A)") \
        + checked("ALL OK: True" in ids, "verify_identities")
    vp = c6["out"]["verify_proof.out"]
    vph = re.search(r"# D=(\d+) \(x- and u-exponents <= D\), k <= (\d+)", vp)
    V["vp.D"], V["vp.K"] = vph.group(1), vph.group(2)
    V["vp.chk"] = checked("ALL OK: True" in vp and "False" not in vp, "verify_proof")
    # --- twovar, zeros
    tv = parse_twovar(c6["out"]["twovar.out"])
    iso, _ = k1_zero_rule(tv)
    assert len(iso) == 4, iso  # the four isolated points of Z_1 in the proof of Proposition merca-k1
    V["k1.iso"] = ",".join(f"({a},{b})" for a, b in iso) + chk_eq("k1 isolated zeros", iso,
                                                                     sorted(WRITEUP["k1_iso"], key=lambda p: (p[1], p[0])))
    Ns = sorted({b + 1 for a, b in iso})
    V["k1.isoN"] = ",".join(str(n) for n in Ns)
    okiso = all(a - (b + 1) - 1 in (-(b + 1), b + 1) for a, b in iso)
    # the isolated points lie on t = +-N, as the proof says, and G_1 >= 0 (Theorem A) in the box
    assert okiso and tv["ks"][1]["neg"] == 0, "k = 1 isolated zeros"
    okB = all(tv["ks"][k]["neg"] == 0 and tv["ks"][k]["coeff"] == 1 and "True" in tv["ks"][k]["rest"]
              and "False" not in tv["ks"][k]["rest"] for k in range(2, tv["K"] + 1))
    okmk = all(tv["ks"][k]["mk"] == (k * (3 * k - 1) // 2 + 1 - 3 * k, k * (3 * k - 1) // 2) for k in tv["ks"])
    # Theorems A and B and Lemma merca-sym in the box of twovar.py
    assert tv["HG"] and tv["qpi"] and okB and okmk, "twovar"
    # zeros.py: the zeros of -(T_- + T_+) agree with Theorem B (k >= 2) and the zero set Z_1 (k = 1)
    assert parse_zeros(c6["out"]["zeros.out"])["mismatch"] == 0, "zeros.py"
    # --- Ding--Sun
    ds, lem, summ, (dR, dK, dN) = parse_ds(sm)
    V["ds.331C"], V["ds.331A"] = str(ds[(3, 1, 3, 1, "C")][0]), str(ds[(3, 1, 3, 1, "A")][0])
    V["ds.5153C"], V["ds.5153A"] = str(ds[(5, 1, 5, 3, "C")][0]), str(ds[(5, 1, 5, 3, "A")][0])
    for key, (c, a) in WRITEUP["ds_last"].items():
        chk_eq(f"Ding-Sun last negative {key}", (ds[(*key, "C")][0], ds[(*key, "A")][0]), (c, a))
    assert len({v[2] for v in ds.values()}) == 1  # one range for all the cases
    V["ds.N"] = str(ds[(3, 1, 3, 1, "C")][2])
    r3142 = lem[(3, 1, 4, 2, "C")][3]
    chk_eq("ratios 3142", [f"{r:.2f}" for _, r in r3142], WRITEUP["ds_ratio_3142"])
    lem_forms = {k: v for k, v in lem.items() if len(k) == 5}
    V["ds.lemmacases"] = str(len(lem_forms))
    okL = all(P1 == 0 and Pp == pred for P1, Pp, pred, _ in lem_forms.values())
    for (R, S, k, l, f_), (P1, Pp, pred, _) in lem_forms.items():
        sig = S if f_ == "C" else R + S
        kap = k - l if (k - l) % 2 == 0 else k + l
        okL &= Pp == -sig * kap
    V["ds.lemmachk"] = checked(okL, "P(1), P'(1)")
    V["disp.ds"] = checked(disp["ds_moments"], "moments")
    V["dsn.R"], V["dsn.K"], V["dsn.N"] = str(dR), str(dK), str(dN)
    V["dsn.odd"] = str(summ[("C", 1)][0])
    V["dsn.even"] = str(summ[("C", 0)][0])
    okn = all(summ[(f_, 1)][1] == 0 and summ[(f_, 0)][1] == summ[(f_, 0)][0] for f_ in "AC") \
        and summ[("A", 1)][0] == summ[("C", 1)][0] and summ[("A", 0)][0] == summ[("C", 0)][0]
    V["dsn.chk"] = checked(okn, "ds_numerics") + chk_eq("ds counts", (summ[("C", 1)][0], summ[("C", 0)][0],
                                                                      summ[("C", 0)][2]),
                                                        tuple(WRITEUP["ds_counts"].values()))
    # --- D'
    dp = parse_dprime(T(data, "dprime")["out"])
    V["dp.D"], V["dp.K"], V["dp.C"], V["dp.TD"] = str(dp["D"]), str(dp["K"]), str(dp["C"]), str(dp["TD"])
    V["dp.R"], V["dp.KQ"], V["dp.N"] = str(dp["R"]), str(dp["KQ"]), str(dp["N"])
    V["dp.cases"] = str(dp["cases"])
    V["dp.nz"] = group_digits(dp["nz"])
    ok1 = dp["ok1"] and all(e and n == 0 and o == 0 and c == 1 for _, _, e, n, o, c, _ in dp["p1"]) \
        and len(dp["p1"]) == dp["K"]
    V["dp.chk"] = checked(ok1 and dp["ok2"] and dp["ok3"], "dprime") + chk_eq("dprime cases", dp["cases"],
                                                                             WRITEUP["dprime_cases"])
    V["disp.D"] = checked(disp["dprime_comb"] and disp["lemma23"], "display checks (D')")
    V["disp.Cmax"], V["disp.amax"], V["disp.bmax"] = map(str, disp["lemma23_range"])
    values_second(data, V)


def values_second(data, V):
    se, cr, sc = T(data, "search"), T(data, "crit"), T(data, "sc_misc")
    be = sc["best_exact"]
    # n_theta
    nt = sc["ntheta"]
    V["nth.max"] = str(nt["max"])
    V["nth.chk"] = checked(not nt["bad"] and nt["values"]["840"] == 4 and nt["values"]["240"] == 4,
                           "n_theta formula")
    V["sc.K1"], V["sc.K2"] = "840", "240"
    # characters
    ch = sc["chars"]
    c1 = {ch[str(t)]["dec"].get(k) for t in range(1, 7) for k in ch[str(t)]["dec"]}
    names1 = {k for t in range(1, 7) for k in ch[str(t)]["dec"]}
    names2 = {k for t in range(7, 11) for k in ch[str(t)]["dec"]}
    namesq1 = {k for t in range(1, 7) for k in ch[str(t)]["dec_img"]}
    namesq2 = {k for t in range(7, 11) for k in ch[str(t)]["dec_img"]}
    okc = len(names1) == len(names2) == len(namesq1) == len(namesq2) == 1 and c1 == {"1"}
    okc &= all(set(ch[str(t)]["dec"].values()) == {"1"} and set(ch[str(t)]["dec_img"].values()) == {"1"}
               for t in range(1, 11))
    okc &= all(ch[str(t)]["alt_h"] for t in range(1, 7)) and all(ch[str(t)]["per_h"] for t in range(7, 11))
    okc &= all(ch[str(t)]["img_period"] == 2 * ch[str(t)]["h"] * 2 for t in range(1, 7))
    okc &= all(ch[str(t)]["img_period"] == 2 * ch[str(t)]["h"] for t in range(7, 11))
    n1, n2 = names1.pop(), names2.pop()
    V["sc.char1"] = char_tex(n1)
    V["sc.char2"] = char_tex(n2)
    V["sc.charq1"] = char_tex(namesq1.pop())
    V["sc.charq2"] = char_tex(namesq2.pop())
    V["sc.H1"] = str(2 * ch["1"]["h"])
    V["sc.h2"] = str(ch["7"]["h"])
    V["sc.charchk"] = checked(okc, "characters of KMR 1-10")
    full_odd = [r[0] for r in sc["rho_chars"]["840:2"] if len(r[0].split("*")) == 4]
    V["sc.oddchk"] = checked(full_odd == [n1] and len(sc["rho_chars"]["840:2"]) == 8, "totally odd character")
    if sorted(n1.split("*")) != sorted(["chi-4", "s3", "s5", "s7"]) or sorted(n2.split("*")) != ["s3", "s5"]:
        FLAGS.append(f"characters {n1}, {n2}")
    # pairings
    ko = sc["out"]["kmr_structure.out"]
    ths, transfer = parse_kmr(ko)
    ident, okid = identify_kmr(ths)
    okp = all(len(t["pairs"]) == 2 for t in ths.values()) and okid
    V["sc.pairchk"] = checked(okp, "pairings of KMR 1-10")
    # transfer example: Theorem 5 -> Theorem 1 under g -> 19 g
    a5, d5 = ident[5]["rhs_data"]
    a1, d1 = ident[1]["rhs_data"]
    oktr = (19 * a5) % 7 in (a1, 7 - a1) and {(19 * d5) % 5, (19 * (5 - d5)) % 5} == {d1, 5 - d1}
    oktr &= all(x[3] == "True" for x in transfer) and len(transfer) == 10
    # runs
    runs = {tag: parse_search(se["out"][tag]) for tag in "ABCDE"}
    for tag, r in runs.items():
        w = WRITEUP["runs"][tag]
        chk_eq(f"run {tag} patterns", r["patterns"], w["patterns"])
        chk_eq(f"run {tag} nodes", r["nodes"], w["nodes"])
        chk_eq(f"run {tag} hits", {k: r["hits"].get(k, 0) for k in (2, 4, 8)}, w["hits"])
    V["srA.K"], V["srA.B"] = str(runs["A"]["hi"]), str(runs["A"]["B"])
    V["srB.P"] = str(runs["B"]["hi"])
    V["srC.K"], V["srD.K"], V["srD.B"], V["srE.K"] = (str(runs["C"]["hi"]), str(runs["D"]["hi"]),
                                                      str(runs["D"]["B"]), str(runs["E"]["hi"]))
    V["sr.unres"] = checked(all(r["unres"] == 0 for r in runs.values()), "unresolved leaves")
    # the n_theta >= 4 hits
    h4 = se["hits4"]
    hitK = {tag: sorted({(r[0], r[3]) for r in h4[tag] if r[2] == 1}) for tag in "ABCD"}
    Ks2h = sorted({K for K, _ in hitK["A"]})
    okh = Ks2h == [210, 240, 420, 840] and [K for K, _ in hitK["A"]].count(240) == 2 and len(hitK["A"]) == 5
    okh &= sorted({K for K, _ in hitK["B"]}) == [240, 840] and sorted(hitK["D"]) == sorted(hitK["A"])
    okh &= len(hitK["C"]) == 8 and sorted({K for K, _ in hitK["C"]}) == [210, 240, 420, 840]
    okh &= all(r[1] < 8 for tag in "ABCDE" for r in h4[tag])
    V["sr.resc"] = ",".join(str(K) for K in Ks2h if K not in (240, 840))
    # run F, sign period 8h
    s8 = T(data, "search8")
    rF = parse_search(s8["out"])
    least8 = sorted((r for r in s8["hits"] if r[3] == 8 and r[1] >= 2), key=lambda r: r[0])
    V["srF.K"] = str(rF["hi"])
    V["srF.Ks"] = ",".join(sorted({str(r[0]) for r in least8}, key=int))
    Ls = {}
    for r in least8:
        Ls.setdefault(r[0], set()).add(r[4])
    V["srF.Ls"] = mc.math_list([",".join(map(str, sorted(v))) for K, v in sorted(Ls.items())])
    F4 = sorted((r[0], r[4], r[5]) for r in s8["hits"] if r[1] >= 4 and r[2] == 1)
    C4 = sorted((r[0], r[4], r[5]) for r in se["hits4"]["C"] if r[2] == 1)
    V["srF.n4"] = mc.word(len(F4))
    V["srF.chk"] = checked(F4 == C4 and all(r[1] == 2 for r in least8) and rF["unres"] == 0
                           and not any(r[1] >= 8 for r in s8["hits"]), "run F") \
        + chk_eq("run F least 8h", sorted({r[0] for r in least8}), [30, 60, 120])
    data.setdefault("_runF", rF)
    # run E: every class
    E4 = h4["E"]
    okE = sorted({r[0] for r in E4}) == [210, 240, 420, 840] and len(E4) == runs["E"]["hits"].get(4, 0)
    V["srE.chk"] = checked(okE and okh, "run E")
    # qneg_check
    qn = se["out"]["qneg_check.out"]
    qlines = re.findall(r"run (\w) K=(\d+) hit (\d+) \(product period (\d+)\): F\(-q\) has sign period (\w+); "
                        r"equals hit (.*)", qn)
    okq = len(qlines) == 13 and all(m_ != "none (outside this space)" for t, K, i, L, per, m_ in qlines
                                    if not (t == "A" and K == "840"))
    okq &= any(t == "A" and K == "840" and per == "2H" for t, K, i, L, per, m_ in qlines)
    V["sc.qnegchk"] = checked(okq, "q -> -q images")
    # first class
    fc = se["out"]["first_class.out"]
    fcl = {t: (int(a), int(b), un) for t, a, b, un in
           re.findall(r"== search (\w): first-class hits (\d+); proved to be quintuple specialisations: (\d+); "
                      r"by eps: \{.*?\}; unmatched: \[(.*?)\]", fc)}
    V["fc.A"], V["fc.B"] = str(fcl["A"][0]), str(fcl["B"][0])
    V["fc.chk"] = checked(all(a == b and un == "" for a, b, un in fcl.values())
                          and fcl["A"][0] == runs["A"]["hits"][2] and fcl["B"][0] == runs["B"]["hits"][2],
                          "first class") + chk_eq("first class counts", {t: v[0] for t, v in fcl.items()},
                                                  WRITEUP["first_class"])
    V["fc.exchk"] = checked(example_168(), "the 168m+1 example")
    # validate
    va = sc["out"]["validate.out"]
    v1 = re.search(r"1\. odd local formula vs brute force: (\d+) cases, (\d+) mismatches", va)
    v2 = re.search(r"2\. K < (\d+): (\d+) pure-tensor patterns, criterion vs DFS disagreements: (\d+); "
                   r"DFS hits (\d+), of which not pure tensors: (\d+)", va)
    v3 = re.search(r"3\. transfer, K < (\d+): (\d+) classes, (\d+) whose product patterns differ", va)
    V["val.classes"], V["val.K2"] = v3.group(2), v3.group(1)
    V["val.chk"] = checked(v1.group(2) == "0" and v2.group(3) == "0" and v2.group(5) == "0" and v3.group(3) == "0",
                           "validate.py") + checked(oktr, "transfer example and kmr_structure transfer")
    # criterion
    ca, cp = parse_crit(cr["out"]["all"]), parse_crit(cr["out"]["pr"])
    V["cr.K"] = CRITS[0][3]
    chk_eq("crit K", ca["Ks"], WRITEUP["crit_all"]["K"])
    V["cr.skip"] = mc.word(ca["skipped"])
    V["cr.skiplist"] = mc.math_list([str(K) for K in ca["skiplist"]])
    okskip = all(F(K).numerator % 256 == 0 for K in ca["skiplist"])
    V["cr.prmax"] = CRITS[1][2]
    fmax = re.search(r"^MAX_2ADIC_F = (\d+)$", (MS / "second_class" / "criterion.py").read_text(), re.M)
    V["cr.fmax"] = fmax.group(1)
    assert "local_classes_exact(M, 2 * M" in (MS / "second_class" / "criterion.py").read_text()
    hitsA = sorted({K for K, n, t in ca["hits"]})
    okcr = hitsA == [210, 240, 420, 840] and len(ca["hits"]) == 5 and [K for K, n, t in cp["hits"]] == [840]
    V["cr.hits840"] = ",".join(str(K) for K in hitsA if K != 240)
    V["cr.types"] = group_digits(ca["types"])
    rho = sc["rho_chars"]
    r4 = [r for r in rho["840:4"] if sorted(r[0].split("*")) == sorted(["chi-4", "t8", "s3", "s5", "s7"])]
    V["cr.rho4h"] = frac_tex(r4[0][1]) if r4 else "?" + flag("840 at 4h")
    okcr &= bool(r4) and r4[0][1] == "1" and r4[0][2] == "0"
    V["cr.max4"], V["cr.max4K"] = ca["max"][4][0], str(ca["max"][4][1])
    V["cr.max8K"] = str(ca["max"][8][1])
    V["cr.max8"] = frac_tex(be[str(ca["max"][8][1])][1])
    okcr &= abs(float(F(be[str(ca["max"][8][1])][1])) - float(ca["max"][8][0])) < 1e-4
    be = sc["best_exact"]
    okcr &= be["462"][1] is not None and F(be["462"][1]) == F(2, 3) and abs(float(ca["max"][4][0]) - 2 / 3) < 1e-4
    V["cr.max4"] = frac_tex(be["462"][1])
    r840 = sorted((F(r[1]) for r in rho["840:2"]), reverse=True)
    V["cr.rho840"] = ",".join(frac_tex(x) for x in r840) + chk_eq("rho 840", [frac_tex(x) for x in r840],
                                                                       WRITEUP["rho840"])
    V["cr.chk"] = checked(okcr and okskip and ca["decided"] + ca["skipped"] == ca["Ks"], "criterion scans")
    V["cr.rho840"] += V.pop("cr.chk")
    # 24pr: the only K = 24pr with a pattern of rho = 1 is 840 (Theorem merca-crit)
    best = cp["best"]
    assert sum(1 for K, r in best.items() if float(r) == 1.0) == 1 and float(best[840]) == 1.0, "24pr scan"
    # valence
    pv = parse_prove(sc["out"]["prove_hits.out"])
    q240 = [r for r in pv if r["label"].startswith("q->-q image") and r["K"] == 240]
    k240 = [r for r in pv if r["K"] == 240 and r["label"].startswith("KMR")]
    q840 = [r for r in pv if r["K"] == 840 and r["label"].startswith("q->-q")]
    k840 = [r for r in pv if r["K"] == 840 and r["label"].startswith("KMR")]
    okv = all(r["holds"] and r["checked"] > r["bound"] for r in pv) and len(q240) == 4 and len(q840) == 1
    okv &= len({(r["N"], r["bound"]) for r in q240}) == 1
    V["pv.240qN"], V["pv.240qB"] = str(q240[0]["N"]), str(q240[0]["bound"])
    V["pv.840qN"], V["pv.840qB"], V["pv.840qC"] = str(q840[0]["N"]), str(q840[0]["bound"]), str(q840[0]["cusps"])
    chk_eq("valence 240q", (q240[0]["N"], q240[0]["bound"]), WRITEUP["valence"]["240q"])
    chk_eq("valence 840q", (q840[0]["N"], q840[0]["bound"], q840[0]["cusps"]), WRITEUP["valence"]["840q"])
    chk_eq("valence 240", (k240[0]["N"], k240[0]["bound"], k240[0]["cusps"]), WRITEUP["valence"]["240"])
    chk_eq("valence 840", (k840[0]["N"], k840[0]["bound"]), WRITEUP["valence"]["840"])
    V["pv.840qB"] += checked(okv, "valence proofs")
    data["_parsed"] = {"runs": runs, "ca": ca, "cp": cp, "pv": pv, "ident": ident,
                       "qlines": qlines, "rho": rho, "zrows": None}


def example_168(N=1500):
    """sum (-1)^{floor((n+1)/2)} q^{a_n}, a_n the m with 168m+1 a square, against Q_7(q)."""
    a = []
    S = 1
    while (S * S - 1) // 168 <= N:
        if (S * S - 1) % 168 == 0:
            a.append((S * S - 1) // 168)
        S += 1
    lhs = [0] * (N + 1)
    for n, e in enumerate(sorted(a)):
        if e <= N:
            lhs[e] += (-1) ** ((n + 1) // 2)
    rhs = [0] * (N + 1)
    rhs[0] = 1
    for n in range(1, N + 1):
        e = pattern(14, [(1, 7, 1), (6, 7, 1), (7, 7, 1), (5, 14, 1), (9, 14, 1)]).get(n % 14 or 14, 0)
        for _ in range(abs(e)):
            if e > 0:
                for i in range(N, n - 1, -1):
                    rhs[i] -= rhs[i - n]
            else:
                for i in range(n, N + 1):
                    rhs[i] += rhs[i - n]
    return lhs == rhs


# =============================================================================
# Appendix F
# =============================================================================


def appendix(data, V):
    out = []
    w = out.append
    py = data["pytest"]
    P = data["_parsed"]
    c6, sm, sc, se, cr = (T(data, n) for n in ("c615", "small", "sc_misc", "search", "crit"))
    w("% Generated by article/make_merca_section.py; do not edit by hand.")
    w("")
    w("Everything in this appendix was recomputed by the script \\texttt{make\\_merca\\_section.py} "
      "in the \\texttt{article} directory, which runs the scripts of \\nolinkurl{scripts/merca/} on a fresh "
      f"copy and reruns their tests (${py['count']}$ tests, all passed).")
    w("")
    # ---- F.2 Ding--Sun
    w("\\subsection{The conjecture of Ding and Sun}\\label{app:merca-ds}")
    w("Table~\\ref{tab:merca-ds} gives the last negative coefficients of the doubly truncated series in a "
      "finite range, and Table~\\ref{tab:merca-dsratio} the values $P'(1)$ of the proof of "
      "Theorem~\\ref{thm:merca-ds}, with the ratio of the coefficients to the main term at a few $n$.")
    w("")
    ds, lem, summ, (dR, dK, dN) = parse_ds(sm)
    cases = [(3, 1, 3, 1), (3, 1, 4, 2), (5, 2, 4, 2), (5, 1, 5, 3)]
    cols = [[m(f"{R},{S},{k},{l}"), m(ds[(R, S, k, l, "C")][0]), m(ds[(R, S, k, l, "A")][0]),
             m(ds[(R, S, k, l, "C")][1]), m(ds[(R, S, k, l, "A")][1])] for R, S, k, l in cases]
    N0 = ds[(3, 1, 4, 2, "C")][2]
    labels = ["$R,S,k,\\ell$", "last negative, (C)", "last negative, (A)", "negatives, (C)", "negatives, (A)"]
    w(keep_together(mc.table(
        "merca-ds",
        f"The series $Y^C_{{k,\\ell}}$ and $Y^A_{{k,\\ell}}$ through $q^{{{N0}}}$: the exponent of the last "
        "negative coefficient and the number of negative coefficients.",
        "Last negative coefficients.", None, None, blocks=blocks_by_width(labels, cols),
        notes=[f"\\nolinkurl{{small/ds_large.py}}, exact integers, through $q^{{{N0}}}$."])))
    w("")
    lcases = sorted({k[:4] for k in lem if len(k) == 5})
    cols = []
    for R, S, k, l in lcases:
        rc, ra = lem[(R, S, k, l, "C")], lem[(R, S, k, l, "A")]
        pq = lem[(R, S, "1-q^S")]
        cols.append([m(f"{R},{S},{k},{l}"), m(rc[1]), m(ra[1])] + [m(f"{r:.3f}") for _, r in rc[3]]
                    + [m(f"{r:.3f}") for _, r in ra[3]] + [m(f"{pq[1]:.3f}")])
    nsr = [n for n, _ in lem[(lcases[0][0], lcases[0][1], lcases[0][2], lcases[0][3], "C")][3]]
    labels = (["$R,S,k,\\ell$", "$P'(1)$, (C)", "$P'(1)$, (A)"] + [f"ratio (C), $n={mc.big(n)}$" for n in nsr]
              + [f"ratio (A), $n={mc.big(n)}$" for n in nsr] + [f"$[q^{{{mc.big(nsr[-1])}}}](1-q^S)/(S\\Phi)$"])
    w(mc.table(
        "merca-dsratio",
        "The asymptotic of Theorem~\\ref{thm:merca-ds}: $P'(1)$, and the ratio of the coefficient of $q^n$ in "
        "$Y_{k,\\ell}$ to $-P'(1)\\Phi(n)$, in both readings; the last row is the case $k=1$ of Mao's "
        "asymptotic.",
        "Ratios to the main term.", None, None, blocks=blocks_by_width(labels, cols),
        notes=["\\nolinkurl{small/ds_large.py} with \\texttt{lemma}; $\\gcd(R,S)=1$ in every case."]))
    w("")
    # ---- F.3 D'
    w("\\subsection{The inequality \\texorpdfstring{$D'\\preceq0$}{D' <= 0}}\\label{app:merca-dprime}")
    w("Table~\\ref{tab:merca-dprime} records the exact check of the expansion in the proof of "
      "Theorem~\\ref{thm:merca-dprime}, for each $k$.")
    w("")
    dp = parse_dprime(T(data, "dprime")["out"])
    cols = [[m(k), m(j), "yes" if e else "no" + flag("dprime expansion"), m(n), m(o), m(c), m(t)]
            for k, j, e, n, o, c, t in dp["p1"]]
    labels = ["$k$", "pieces $j$", "equals $T_k/B$", "negative coefficients", "outside $m'_k\\mathbb Z[[x,y]]$",
              "coefficient of $m'_k$", "seconds"]
    w(keep_together(mc.table(
        "merca-dprime", "The expansion of $T_k/B$ in Theorem~\\ref{thm:merca-dprime}.",
        "The expansion of $T_k/B$ in Theorem~\\ref{thm:merca-dprime}.", None, None,
        blocks=blocks_by_width(labels, cols),
        notes=[f"\\nolinkurl{{small/dprime.py}}, exponents of $x$ and $y$ up to ${dp['D']}$."])))
    w("")
    # ---- F.4 second class
    w("\\subsection{The second class}\\label{app:merca-second}")
    ident = P["ident"]
    w("Table~\\ref{tab:merca-kmr} gives, for each of KMR's Theorems~1--10, the four theta products, labelled by "
      "the class $c$ of their roots modulo $h$, the two pairs of KMR's quintuple step with their products, and "
      "the right side, each identified by matching the exponents computed by "
      "\\nolinkurl{second_class/kmr_structure.py}" + V["sc.pairchk"] + ". Here "
      "$J_{a,m}=\\qp{q^a,q^{m-a},q^m}{q^m}$, $J_m=\\qp{q^m}{q^m}$, $f(a,b)=\\qp{-a,-b,ab}{ab}$, and")
    w("\\begin{align*}")
    w("  Q(z)&=\\qp{z,q^{40}/z,q^{40}}{q^{40}}\\qp{q^{40}z^2,q^{40}/z^2}{q^{80}},\\qquad\\\\")
    w("  Q_8(z)&=\\qp{z,q^8/z,q^8}{q^8}\\qp{q^8z^2,q^8/z^2}{q^{16}}.")
    w("\\end{align*}")
    w("")
    blocks = []
    for th in range(1, 11):
        I = ident[th]
        blocks.append([m(th), m(I["K"]), m(I["b"])] + [m(t) for t in I["terms"]] + [m(p) for p in I["pairs"]]
                      + [m(I["rhs"])])
    labels = ["Theorem", "$K$", "$b$", "product 1", "product 2", "product 3", "product 4", "pair 1", "pair 2",
              "right side"]
    w(mc.table("merca-kmr", "", "The structure of KMR's Theorems 1--10.", None, None,
               blocks=blocks_by_width(labels, blocks),
               notes=["Each pair sums to the product shown; the right side is the sum of the four products."]))
    w("")
    rho = P["rho"]
    blocks = []
    for key, lab in (("840:2", "$K=840$, period $2h$"), ("240:2", "$K=240$, period $2h$")):
        rows = sorted(rho[key], key=lambda r: -F(r[1]))
        hdr = [lab] + [m(char_tex(r[0])) for r in rows]
        blocks.append((hdr, [["$\\rho$"] + [m(frac_tex(r[1])) for r in rows],
                             ["zeros"] + [m(group_digits(int(r[2]))) for r in rows]]))
    w(mc.table("merca-rho", "", "Exact $\\rho$ of the even characters at $K=840$ and $240$.", None, None,
               blocks=blocks,
               notes=["\\nolinkurl{criterion.py}; ``zeros'' is the number of zeros of $\\vartheta$ in "
                      "$\\Gamma(N_0)\\backslash\\mathbb H$."]))
    w("")
    runs, ca, cp = P["runs"], P["ca"], P["cp"]
    cols = []
    names = {"A": "all $K$", "B": "$K=24P$", "C": "all $K$", "D": "all $K$", "E": "all $K$, all $b$",
             "F": "all $K$"}
    runs = dict(runs, F=data["_runF"])
    times = dict(se["times"], F=T(data, "search8")["time"])
    for tag in "ABCDEF":
        r = runs[tag]
        rng_ = f"$K\\le{r['hi']}$" if r["mode"] == "all" else f"$P\\le{r['hi']}$"
        cols.append([tag, names[tag], rng_, m(f"{r['H']}h"), m(r["B"]), m(r["Ks"]), m(r["classes"]),
                     m(sci(r["patterns"])), m(group_digits(r["nodes"])), m(r["hits"].get(1, 0)),
                     m(r["hits"].get(2, 0)), m(r["hits"].get(4, 0)), m(r["hits"].get(8, 0)), m(r["unres"]),
                     m(times[tag])])
    labels = ["run", "moduli", "range", "period", "$B$", "moduli", "classes", "patterns", "nodes",
              "hits, $n_\\theta=1$", "hits, $n_\\theta=2$", "hits, $n_\\theta=4$", "hits, $n_\\theta\\ge8$",
              "undecided", "seconds"]
    w(mc.table("merca-runs", "", "The exhaustive searches of Theorem~\\ref{thm:merca-search}, and run F.", None, None,
               blocks=blocks_by_width(labels, cols),
               notes=[f"\\nolinkurl{{search_all.py}} with ${PROCS}$ processes; times are wall-clock seconds.",
                      "Moduli with $n_\\theta=1$ are not searched at period $2h$."]))
    w("")
    # hits with n_theta >= 4, b = 1
    q = {(t, int(K), int(i)): (per, m_) for t, K, i, L, per, m_ in P["qlines"]}
    rows = []
    for tag in ("A", "C"):
        hs = [r for r in se["hits4"][tag] if r[2] == 1]
        byK = {}
        for r in hs:
            byK.setdefault(r[0], []).append(r)
        for K in sorted(byK):
            for r in byK[K]:
                rows.append([tag, m(K), m(r[1]), "\\texttt{" + r[3] + "}", m(r[4]), m(r[5])])
    w(mc.table("merca-hits", "", "The hits with $n_\\theta\\ge4$ in runs A and C ($b=1$).",
               ["run", "$K$", "$n_\\theta$", "signs", "period of $e$", "$\\max|e_n|$"], rows,
               notes=["Signs of the free roots $S\\le H/2$, in increasing order.",
                      "\\nolinkurl{qneg_check.py} identifies each as KMR, a $q\\mapsto-q$ image or a rescaling"
                      + V["sc.qnegchk"] + "."]))
    w("")
    pv = P["pv"]
    rows = []
    odd4 = [r for r in pv if r["label"].startswith("sign period 4h")]
    for r in pv:
        if r in odd4:
            continue
        lab = r["label"].replace("q->-q", "$q\\mapsto-q$")
        rows.append([lab.replace("_", "\\_"), m(r["K"]), m(r["b"]), m(r["terms"]), m(f"\\Gamma_1({r['N']})"),
                     m(r["cusps"]), m(r["bound"]), m(r["checked"]), m(r["time"])])
    w(mc.table("merca-valence", "", "Valence-formula proofs of product identities found by the search.",
               ["identity", "$K$", "$b$", "terms", "group", "cusps", "bound", "checked to", "seconds"], rows,
               notes=["\\nolinkurl{prove_hits.py}, with \\texttt{cue\\_series.mock.prove\\_theta\\_identity}; "
                      "every identity holds" + checked(all(r["holds"] for r in pv), "valence") + ".",
                      f"Not shown: ${len(odd4)}$ patterns at sign period $4h$ for $K\\in\\{{"
                      + ",".join(sorted({str(r["K"]) for r in odd4}, key=int)) + "\\}$, which also hold."]))
    w("")
    # the tests must all pass (the table of tests and scripts is not printed)
    for name, st in py["results"]["merca"].items():
        assert st == "passed", (name, st)
    assert py["passed"] == py["count"], py
    return "\n".join(out) + "\n"


def render(data):
    V = {}
    values(data, V)
    tex = TEMPLATE.read_text()
    tex = "\n".join(ln for ln in tex.split("\n") if not ln.startswith("%%"))
    tex = "% Generated by article/make_merca_section.py from merca_template.tex;" \
          " do not edit by hand.\n" + tex.lstrip("\n")
    py = data["pytest"]
    tex = check_test_refs(tex, py["results"])
    supp = check_test_refs(appendix(data, V), py["results"])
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
    ap.add_argument("--only", default="", help="recompute these tasks (comma separated)")
    ap.add_argument("--jobs", type=int, default=8, help="parallel processes")
    ap.add_argument("--compute-only", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("--task", help=argparse.SUPPRESS)
    ap.add_argument("--json", help=argparse.SUPPRESS)
    args = ap.parse_args()
    if args.task:
        Path(args.json).write_text(json.dumps(TASK_FUNCS[args.task](), default=str))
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
    py = data["pytest"]
    print(f"pytest: {py['passed']}/{py['count']} passed (wall {py['wall']} s)")
    print("computation times (s): " + ", ".join(f"{k} {v['wall']}" for k, v in data["tasks"].items()))
    if FLAGS:
        print("FLAGGED [CHECK]:")
        for f in FLAGS:
            print("  " + f)
    else:
        print("all checks passed")
    for n_ in NOTES:
        print("NOTE (write-up): " + n_)
    print(f"total run time {time.perf_counter() - t0:.1f} s")
    assert py["passed"] == py["count"] and not py["returncode"], "tests/test_merca_series.py did not pass"


if __name__ == "__main__":
    main()
