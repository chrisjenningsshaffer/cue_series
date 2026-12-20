"""Write the article's Section 3 (congruences) and its Appendix B.

Run from the repository root:

    .venv/bin/python article/make_congruences.py              # from the cache
    .venv/bin/python article/make_congruences.py --recompute  # recompute everything

The prose of the section is in article/congruences_template.tex. Every number,
polynomial and linear form in it is a placeholder <<name>>, filled here from the
tests that prove the results (tests/test_congruence_d1_mod5.py,
test_congruence_d1_mod7.py, test_congruence_dk_mod5.py, and Banerjee and Smoot's
genus 1 data in test_localization_genus1.py). Nothing is copied from
LOCALIZATION_CONGRUENCES.md; where the write-up states a value, the value is
recomputed here and compared, and a mismatch is printed and marked [CHECK] in the
LaTeX. A reference <<T:file:test_name>> in the template prints the test's name and
asserts that the test (every parametrization of it) passed when this script ran
the three test files under pytest.

The script writes article/sections/congruences.tex (the section) and
article/sections/congruences_tables.tex (Appendix B). It recomputes:

* the fundamental relations, the modular equations and the z-equations (by the
  tests' own functions, which prove them by the valence formula);
* the base cases of each Theorem A, with the least slack v_p(c) - pi;
* the deviant pairs, the conditions and the F_5 row-span checks for d_k;
* L_1, L_2, ... and the exact powers of p in their numerators;
* the congruences numerically (d_1 for n < 10^7 and 2 * 10^7, d_k for
  n < 200000), with the least p-adic valuation on each progression.

Results are cached in article/congruences_data.json, keyed by the contents of the
test files and of src/cue_series/localization.py. Display widths are measured in
TeX with make_modular_equations.measure (cache article/congruences_widths.json).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tests"))
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "article"))

import make_modular_equations as mme  # noqa: E402
from flint import nmod_poly  # noqa: E402

import test_congruence_d1_mod5 as m5  # noqa: E402
import test_congruence_d1_mod7 as m7  # noqa: E402
import test_congruence_dk_mod5 as mk  # noqa: E402
import test_localization_genus1 as bs  # noqa: E402
from cue_series import GenusZeroLocalization, Localization  # noqa: E402
from cue_series.products import eta_quotient  # noqa: E402

ARTICLE = ROOT / "article"
TEMPLATE = ARTICLE / "congruences_template.tex"
OUT = ARTICLE / "sections" / "congruences.tex"
SUPP = ARTICLE / "sections" / "congruences_tables.tex"
CACHE = ARTICLE / "congruences_data.json"
mme.WIDTHS = ARTICLE / "congruences_widths.json"  # keep Section 2's cache apart

VERSION = 1  # bump to invalidate the cache after changing a computation
TEST_FILES = {
    "mod5": "tests/test_congruence_d1_mod5.py",
    "mod7": "tests/test_congruence_d1_mod7.py",
    "dk": "tests/test_congruence_dk_mod5.py",
}
HASHED = [*TEST_FILES.values(), "tests/test_localization_genus1.py",
          "src/cue_series/localization.py"]

N5 = 10**7  # d_1 mod powers of 5: n < N5
N7 = 2 * 10**7  # d_1 mod powers of 7: n < N7
A5, A7, AK = 8, 7, 7  # largest a checked numerically

# Values stated in LOCALIZATION_CONGRUENCES.md, used only for comparison: a
# mismatch with the recomputed value is reported and marked [CHECK].
WRITEUP = {
    "mod5.exact": [0, 1, 1, 2],
    "mod5.least": [0, 1, 1, 2, 3, 3, 3, 4],
    "mod5.devcoef": [131, -24, 6],
    "mod5.L1": [36, 2153, 48396],
    "mod7.exact": [0, 1, 1],
    "mod7.least": [0, 1, 1, 2, 2, 3, 3],
    "mod7.omegaL1": 30054381,
    "mod7.w0": {7: 25398809, 14: -1},
    "dk.devcount": {15: 84, 19: 124, 25: 45},
    "dk.exact": {15: [1, 1], 19: [0, 0], 25: [1, 2]},
}
FLAGS: list[str] = []
# Fixed-modulus congruences for d_1 quoted from the literature in the write-up
# (p, modulus, residue, power of p, bound on n), checked numerically here.
LIT_D1 = [
    (5, 125, 23, 2, N5),  # Guadalupe
    (7, 49, 17, 1, N7),  # Baruah-Das-Talukdar
    (7, 49, 31, 1, N7),
    (7, 49, 38, 1, N7),
    (7, 49, 45, 1, N7),
]


def v_p(c, p):
    c = Fraction(c)
    if c == 0:
        return math.inf
    v, num, den = 0, c.numerator, c.denominator
    while num % p == 0:
        num, v = num // p, v + 1
    while den % p == 0:
        den, v = den // p, v - 1
    return v


def sha() -> str:
    h = hashlib.sha1(str(VERSION).encode())
    for f in HASHED:
        h.update((ROOT / f).read_bytes())
    return h.hexdigest()


# =============================================================================
# The tests, run under pytest
# =============================================================================


def start_pytest():
    xml = tempfile.NamedTemporaryFile(suffix=".xml", delete=False).name
    cmd = [sys.executable, "-m", "pytest", "-q", "--runslow", "-p", "no:cacheprovider",
           f"--junitxml={xml}", *TEST_FILES.values()]
    proc = subprocess.Popen(cmd, cwd=ROOT, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True)
    return proc, xml


def finish_pytest(proc, xml) -> dict:
    out, _ = proc.communicate()
    results = {key: {} for key in TEST_FILES}
    total = 0.0
    for case in ET.parse(xml).getroot().iter("testcase"):
        module = case.get("classname").split(".")[-1]
        key = next(k for k, f in TEST_FILES.items() if Path(f).stem == module)
        bad = [c.tag for c in case if c.tag in ("failure", "error", "skipped")]
        results[key][case.get("name")] = bad[0] if bad else "passed"
        total += float(case.get("time"))
    Path(xml).unlink()
    tail = out.strip().splitlines()[-1] if out.strip() else ""
    return {"results": results, "summary": tail, "time": round(total, 1),
            "returncode": proc.returncode}


# =============================================================================
# Shared helpers
# =============================================================================


def fit_constant(f, form, grid, lo=-300, hi=300):
    """The unique integer c with f(m, r) == form(m, r, c) on the grid."""
    found = [c for c in range(lo, hi) if all(f(m, r) == form(m, r, c) for m, r in grid)]
    assert len(found) == 1, found
    return found[0]


def floor_form(slope, sign_m, den):
    return lambda m, r, c: max(0, (slope * r + sign_m * m + c) // den)


def matrix_order(rec, modulus, candidates):
    """Least N in candidates with c(n + N) = c(n) for the recurrence
    c(n) = sum_k rec[k-1] c(n - k), from every initial vector, mod modulus."""
    d = len(rec)
    for N in candidates:
        ok = True
        for i in range(d):
            seq = [int(j == i) for j in range(d)]
            while len(seq) < N + d:
                n = len(seq)
                seq.append(sum(rec[k - 1] * seq[n - k] for k in range(1, d + 1)) % modulus)
            if seq[N:N + d] != seq[:d]:
                ok = False
                break
        if ok:
            return N
    raise AssertionError("no period found")


def residue(mult, rhs, p, a):
    """The n in [0, p^a) with mult * n = rhs mod p^a."""
    M = p**a
    return rhs * pow(mult, -1, M) % M


# =============================================================================
# d_1 modulo powers of 5
# =============================================================================


def compute_mod5() -> dict:
    rels = {i: [m5.fundamental_relation(i, j) for j in range(5)] for i in (0, 1)}
    G = GenusZeroLocalization(5, m5.MODULAR_EQUATION, rels)
    D = {}
    D["relations"] = {str(i): [[P, k] for P, k in rels[i]] for i in (0, 1)}
    assert all(k == m5.KAPPA[i] for i in (0, 1) for _, k in rels[i])
    D["b0"] = [G.b0_sign, G.e]

    # the formulas of Theorem A and of the spaces, fitted to the tests' functions
    grid = [(m, r) for m in range(1, 40) for r in range(0, 60)]
    D["pi1"] = fit_constant(lambda m, r: m5.pi(1, m, r), floor_form(5, -1, 6), grid)
    D["pi1_0"] = fit_constant(lambda m, r: m5.pi(1, 0, r), floor_form(5, 0, 6),
                              [(0, r) for r in range(60)])
    D["pi0"] = fit_constant(lambda m, r: m5.pi(0, m, r), floor_form(5, -1, 6),
                            [(m, r) for m in range(0, 40) for r in range(60)])
    D["th1"] = fit_constant(lambda m, r: m5.theta(1, m), floor_form(0, 5, 6), grid)
    D["th0"] = fit_constant(lambda m, r: m5.theta(0, m), floor_form(0, 5, 6), grid)
    D["low1"] = fit_constant(lambda m, r: m5.low(1, m), lambda m, r, c: -((-m - c) // 5),
                             [(m, 0) for m in range(60)])
    D["low0"] = fit_constant(lambda m, r: m5.low(0, m), lambda m, r, c: -((-m - c) // 5),
                             [(m, 0) for m in range(60)])
    # the steps of the induction on m and on n use these two facts
    for i in (0, 1):
        for m in range(5, 80):
            assert all(m5.low(i, m - 5 + j) + 1 >= m5.low(i, m) for j in range(5))
        for m in range(0, 30):
            for r in range(80):
                for t in range(r + 1):
                    assert m5.pi(i, m, r) - m5.pi(i, m, r - t) <= (5 * t + 5) // 6

    # lambda_a
    lam = [residue(12, 1, 5, a) for a in range(1, 41)]
    D["lam"] = lam
    D["lam_odd"] = sorted({(12 * lam[a - 1] - 1) // 5**a for a in range(1, 41, 2)})
    D["lam_even"] = sorted({(12 * lam[a - 1] - 1) // 5**a for a in range(2, 41, 2)})
    D["lam_step_even"] = sorted({(lam[a - 1] - lam[a - 2]) // 5 ** (a - 1)
                                 for a in range(2, 41, 2)})
    D["lam_step_odd"] = sorted({(lam[a - 1] - lam[a - 2]) // 5 ** (a - 1)
                                for a in range(3, 41, 2)})
    assert all((12 * lam[a - 1] - 1) % 5**a == 0 for a in range(1, 41))
    assert all((lam[a - 1] - lam[a - 2]) % 5 ** (a - 1) == 0 for a in range(2, 41))
    assert lam[0] == 3

    # the modular equation and the z-equation
    D["aj"] = []
    for j, a in enumerate(m5.MODULAR_EQUATION):
        slack = min(v_p(c, 5) - (5 * t + j) // 6 for t, c in enumerate(a) if c)
        D["aj"].append({"a0": a[0], "slack": slack})
    D["w"] = []
    for k in range(1, 6):
        w = m5.w_hat(G, k)
        cs = [Fraction(int(c.p), int(c.q)) for c in w.coeffs()]
        assert all(c.denominator == 1 for c in cs)
        cs = [int(c) for c in cs]
        D["w"].append({
            "deg": len(cs) - 1, "c0": cs[0],
            "slack": min(v_p(c, 5) - (5 * t + 5) // 6 for t, c in enumerate(cs) if t and c),
            "vmin": min(v_p(c, 5) for t, c in enumerate(cs) if t and c),
        })
    rec = [D["w"][k]["c0"] for k in range(5)]
    D["period25"] = matrix_order(rec, 25, [1, 5, 25])

    # Theorem A, base cases m <= 4, n <= 5
    base = {}
    for i in (0, 1):
        for m in range(5):
            lows, slack = [], math.inf
            for n in range(1, 6):
                P, _ = G.apply(i, [0] * m + [1], n, denominator=5 * n + m5.KAPPA[i])
                assert all(isinstance(c, int) for c in P)
                nz = [r for r, c in enumerate(P) if c]
                lows.append(min(nz))
                assert min(nz) >= m5.low(i, m)
                slack = min(slack, min(v_p(P[r], 5) - m5.pi(i, m, r) for r in nz))
            base[f"{i},{m}"] = {"low": min(lows), "r": m5.low(i, m), "slack": slack}
    D["base"] = base

    # Lemma B: the deviant pairs
    dev = []
    for m in range(1, 60):
        for r in range(m5.low(1, m), 80):
            if m5.theta(1, m) + m5.pi(1, m, r) - m5.theta(0, r) < 1:
                dev.append([m, r, m5.theta(1, m) + m5.pi(1, m, r)])
        for r in range(m5.low(0, m), 80):
            assert m5.theta(0, m) + m5.pi(0, m, r) - m5.theta(1, r) >= 0
    D["deviants"] = dev

    # the deviant coefficients c_1(m, 2, 1)
    D["devcoef"] = [G.apply(1, [0] * m + [1], 2, denominator=10)[0][1] for m in (1, 2, 3)]

    # Proposition F: Omega(f') on the kernel of Omega
    D["omega"] = {}
    for n in m5.REPRESENTATIVES:
        form = m5.omega_form(G, n)
        D["omega"][str(n)] = [len(form), sum(1 for c in form.values() if c)]

    # L_1, the conclusion for small alpha
    L1 = G.over(*G.apply(0, [1], 0), m5.psi(1))
    assert L1 == rels[0][0][0]
    D["L1"] = L1[:6]
    P, k = G.apply(0, [1], 0)
    exact = []
    for alpha in range(1, 5):
        if alpha > 1:
            P, k = G.apply((alpha - 1) % 2, P, k)
        num = G.over(P, k, m5.psi(alpha))
        exact.append(v_p(math.gcd(*num), 5))
    D["exact"] = exact
    psi = [2]
    for a in range(2, 30):
        psi.append(5 * psi[-1] + (2 if a % 2 else 0))
    assert all(psi[a - 1] == 5 ** (a + 1) // 12 == m5.psi(a) for a in range(1, 30))
    assert all(psi[a - 1] % 5 == 2 for a in range(1, 30, 2))
    return D


# =============================================================================
# d_1 modulo powers of 7
# =============================================================================


def compute_mod7() -> dict:
    t0 = time.perf_counter()
    rels = {}
    for i in (0, 1):
        for b in (0, 1):
            vals = []
            for j in range(14):
                Q, k = bs.fundamental_relation(i, b, j, multiplier=m7.A1)
                assert k == m7.KAPPA[i]
                vals.append(([bs.trim(P) for P in Q], k))
            rels[i, b] = vals
    G = Localization(7, bs.A_COEFFICIENTS, rels, rank=2)
    D = {"relations_time": round(time.perf_counter() - t0, 1)}
    D["shape"] = {
        f"{i},{b}": [[len(Q[0]) - 1, len(Q[1]) - 1, k] for Q, k in rels[i, b]]
        for (i, b) in rels
    }
    for (i, b), vals in rels.items():
        for Q, _ in vals:
            assert all(Fraction(c).denominator == 1 for P in Q for c in P)
    D["b0"] = [G.b0_sign, G.e]

    lam = [residue(12, 1, 7, a) for a in range(1, 41)]
    assert lam == [m7.lam(a) for a in range(1, 41)]
    D["lam"] = lam
    D["lam_odd"] = sorted({(12 * lam[a - 1] - 1) // 7**a for a in range(1, 41, 2)})
    D["lam_even"] = sorted({(12 * lam[a - 1] - 1) // 7**a for a in range(2, 41, 2)})
    D["lam_step_even"] = sorted({(lam[a - 1] - lam[a - 2]) // 7 ** (a - 1)
                                 for a in range(2, 41, 2)})
    D["lam_step_odd"] = sorted({(lam[a - 1] - lam[a - 2]) // 7 ** (a - 1)
                                for a in range(3, 41, 2)})

    # the modular equation and the z-equation
    D["aj_slack"] = min(v_p(c, 7) - (7 * t + j - 6) // 9
                        for j, row in enumerate(bs.A_COEFFICIENTS)
                        for t, c in enumerate(row) if c)
    D["a0_v"] = {str(t): v_p(c, 7) for t, c in enumerate(bs.A_COEFFICIENTS[0]) if c}
    D["w"] = []
    for k in range(1, 15):
        cs = [Fraction(int(a.p), int(a.q)) for a in m7.w(G, k).coeffs()]
        assert all(c.denominator == 1 for c in cs)
        cs = [int(c) for c in cs]
        D["w"].append({
            "deg": len(cs) - 1, "c0": cs[0],
            "slack": min(v_p(c, 7) - (7 * t + 17) // 9 for t, c in enumerate(cs) if t and c),
            "vmin": min(v_p(c, 7) for t, c in enumerate(cs) if t and c),
        })
    rec = [w["c0"] % 49 for w in D["w"]]
    D["period49"] = matrix_order(rec, 49, [1, 7, 49, 343])

    # Theorem A', base cases m <= 13, n <= 14
    base = {}
    special = {(1, 1, 0, 0, 8): None, (1, 1, 1, 0, 6): None}
    for i in (0, 1):
        for b in (0, 1):
            for m in range(14):
                slack = {0: math.inf, 1: math.inf}
                for n in range(1, 15):
                    Q, _ = G.apply(i, m7.monomial(b, m), n, denominator=7 * n + m7.KAPPA[i])
                    for g in (0, 1):
                        for r, c in enumerate(Q[g]):
                            assert isinstance(c, int)
                            if (i, b, m, g, r) == (1, 0, 0, 0, 0):
                                assert c != 0
                                continue
                            if r < 1 - g:
                                assert c == 0
                            elif c:
                                s = v_p(c, 7) - m7.pi(i, b, g, m, r)
                                assert s >= 0
                                slack[g] = min(slack[g], s)
                            if (i, b, g, m, r) in special and c:
                                old = special[i, b, g, m, r]
                                v = v_p(c, 7)
                                special[i, b, g, m, r] = v if old is None else min(old, v)
                for g in (0, 1):
                    base[f"{i},{b},{g},{m}"] = slack[g]
    D["base"] = base
    D["special"] = [[list(key), m7.pi(*key), v] for key, v in special.items()]
    # Banerjee and Smoot's pi^(1), for m >= 4, are max(0, floor((7r - m + c)/9))
    D["bs_c"] = {}
    for b in (0, 1):
        for g in (0, 1):
            D["bs_c"][f"{b},{g}"] = fit_constant(
                lambda m, r, b=b, g=g: bs.pi(1, b, g, m, r), floor_form(7, -1, 9),
                [(m, r) for m in range(4, 30) for r in range(60)], -60, 60)
    D["general_at_0"] = [max(0, (7 * key[4] + D["bs_c"][f"{key[1]},{key[2]}"]) // 9)
                         for key in special]
    # the induction on m, m = 14..17, with the floor bound on the a_j in place of
    # their actual valuations: the inputs where it fails
    fails = set()
    for i in (0, 1):
        for b in (0, 1):
            for g in (0, 1):
                for m in range(14, 18):
                    for r in range(60):
                        target = m7.pi(i, b, g, m, r)
                        for j, row in enumerate(bs.A_COEFFICIENTS):
                            mi = m - 14 + j
                            for t, c in enumerate(row):
                                ri = r - t
                                aux = (i, b, mi, g, ri) == (1, 0, 0, 0, 0)
                                if c == 0 or ri < 0 or (ri < 1 - g and not aux):
                                    continue
                                bound = m7.input_bound(i, b, g, mi, ri)
                                assert v_p(c, 7) + bound >= target
                                if (7 * t + j - 6) // 9 + bound < target:
                                    fails.add((i, b, g, mi, ri, j, t))
    D["floor_fail_inputs"] = sorted({f[:5] for f in fails})
    D["floor_fail_a"] = sorted({f[5:] for f in fails})
    assert D["floor_fail_inputs"] == sorted(special)
    # theta^(0) = 0 and theta^(1) <= 1: the coordinates that matter in F'
    D["theta0_zero"] = [[b, m] for b in (0, 1) for m in range(1 - b, 30)
                        if m7.theta(0, b, m) == 0]
    small = [(b, m) for b in (0, 1) for m in range(1 - b, 30) if m7.theta(1, b, m) <= 1]
    assert small == m7.SMALL
    D["y0_q"] = int(m7.expansion(bs.y0, 3)[1])
    # the deviant pairs of Lemma B'
    dev = []
    for step in (1, 0):
        for b in (0, 1):
            for g in (0, 1):
                for m in range(1 - b, 30):
                    for r in range(1 - g, 45):
                        d = m7.deficit(step, b, g, m, r)
                        if d < 0:
                            dev.append([step, b, g, m, r, d])
    D["deviants"] = dev

    # the deviant coefficients for n = 2 mod 7, n < 343
    c1 = m7.coefficient_tables(G, 1, m7.DEVIANT, [(0, 1)], 14)
    D["devcoef"] = {}
    for b, m in m7.DEVIANT:
        seq = m7.extend(G, [c1[b, m, 0, 1, n] for n in range(1, 15)], 49, 344)
        vs = sorted({(seq[n - 1] % 7) for n in range(2, 344, 7)})
        D["devcoef"][f"{b},{m}"] = vs

    # L_1 and the conclusion
    comps, k = G.apply(0, [[1], []], 0)
    N = G.over(comps, k, m7.psi(1))
    D["L1"] = [N[0][:4], N[1][:3]]
    D["omegaL1"] = sum(o * N[b][m] for o, (b, m) in zip(m7.OMEGA, m7.DEVIANT, strict=True))
    comps, k = [[1], []], 0
    exact = []
    for alpha in range(1, 4):
        comps, k = G.apply((alpha - 1) % 2, comps, k)
        N = G.over(comps, k, m7.psi(alpha))
        exact.append(v_p(math.gcd(*[int(c) for P in N for c in P]), 7))
    D["exact"] = exact
    psi = [2]
    for a in range(2, 30):
        psi.append(7 * psi[-1] + (2 if a % 2 else 0))
    assert all(psi[a - 1] == 7 ** (a + 1) // 24 == m7.psi(a) for a in range(1, 30))
    assert all(psi[a - 1] % 7 == 2 for a in range(1, 30, 2))
    return D


# =============================================================================
# d_15, d_19, d_25 modulo powers of 5
# =============================================================================


def compute_dk() -> dict:
    u1 = [m5.fundamental_relation(1, j) for j in range(5)]
    D = {"k": {}}
    for k in (1, *mk.KS):
        R = {}
        rel0 = [mk.fundamental_relation_0(k, j) for j in range(5)]
        G = GenusZeroLocalization(5, mk.MODULAR_EQUATION, {0: rel0, 1: u1})
        # the formulas, checked against the tests' functions
        assert mk.kappa(k, 0) == k + 1 and mk.kappa(k, 1) == 0
        assert mk.eps0(k) == -(6 * k + 4)
        assert all(mk.low(k, 0, m) == -((-(m + k + 1)) // 5) for m in range(80))
        assert all(mk.pi(k, 1, m, r) == m5.pi(1, m, r) for m in range(30) for r in range(60))
        assert mk.A_k(k).exponents == {1: -(3 * k + 1), 2: k, 25: 3 * k + 1, 50: -k}
        R["shape"] = [[len(P) - 1, min(r for r, c in enumerate(P) if c), kap]
                      for P, kap in rel0]
        T0 = rel0[0][0]
        lead = min(r for r, c in enumerate(T0) if c)
        R["T0"] = [lead, T0[lead], T0[lead + 1]]
        # the leading coefficient of T_0 is d_k(5 N_0 - (k + 1)), N_0 = lead
        dk = eta_quotient({2: k, 1: -(3 * k + 1)}, prec=5 * lead + 1)
        R["T0_n"] = 5 * lead - (k + 1)
        assert T0[lead] == dk[5 * lead - (k + 1)]
        # base cases of Theorem A for U^(0)
        best, lows = math.inf, []
        for m in range(5):
            lo = math.inf
            for n in range(1, 6):
                P = mk.numerator(G, k, 0, {m: 1}, n)
                for r, c in enumerate(P):
                    if c:
                        assert r >= mk.low(k, 0, m) and v_p(c, 5) >= mk.pi(k, 0, m, r)
                        best = min(best, 6 * v_p(c, 5) + 5 - 5 * r + m)
                        lo = min(lo, r)
            lows.append(lo)
        R["best_eps"] = best
        R["lows"] = lows
        R["r0"] = [mk.low(k, 0, m) for m in range(5)]
        # deviants
        R["m_hi"] = [mk.m_hi(k, 0), mk.m_hi(k, 1)]
        R["M"] = [mk.column_bound(k, 0), mk.column_bound(k, 1)]
        R["dev"] = {}
        for i in (0, 1):
            pairs = mk.deviant_pairs(k, i)
            byr = {}
            for m, r in pairs:
                byr.setdefault(r, []).append(m)
            intervals = []
            for r in sorted(byr):
                ms = sorted(byr[r])
                assert ms == list(range(ms[0], ms[-1] + 1))  # an interval
                intervals.append([r, ms[0], ms[-1]])
            R["dev"][str(i)] = {"count": len(pairs), "intervals": intervals,
                                "cols": sorted({m for m, _ in pairs})}
        R["rows_used"] = [mk.rows_used(k, 0), mk.rows_used(k, 1)]
        assert all(mk.theta(k, 1 - i, r) == 0 for i in (0, 1) for r in mk.rows_used(k, i))
        # the step tables, n = 1..10; the row-span checks for n = 1..5
        tables = {(i, n): mk.step_table(G, k, i, n) for i in (0, 1) for n in range(1, 11)}
        R["DEF"] = {}
        for i in (0, 1):
            R["DEF"][str(i)] = [list(mk.check_step(k, i, tables[i, n], mk.PHI[k][i],
                                                    mk.PHI[k][1 - i])) for n in range(1, 6)]
            for n in range(1, 6):
                a, b = tables[i, n], tables[i, n + 5]
                assert all((a[key] - b[key]) % 25 == 0 for key in a)
        R["rank"] = [mk.rank5([[f.get(m, 0) for m in range(1, 40)] for f in mk.PHI[k][i]])
                     if mk.PHI[k][i] else 0 for i in (0, 1)]
        # the conditions are forced
        step = mk.DEVIANTS[k][0]
        W = mk.column_bound(k, step)
        for n in range(1, 6):
            rows = [{m: tables[step, n][m, r] % 5 for m in range(1, W + 1)}
                    for r in mk.deviant_rows(k, step)]
            assert mk.span_equal(rows, mk.PHI[k][step], W)
        R["zero_rows"] = sum(
            1 for r in mk.deviant_rows(k, step)
            if all(tables[step, 1][m, r] % 5 == 0 for m in range(1, W + 1)))
        if step == 0:
            (phi0,), (phi1,) = mk.PHI[k][0], mk.PHI[k][1]
            W1 = mk.column_bound(k, 1)
            scalars = set()
            for n in range(1, 6):
                pull = {m: sum(c * tables[1, n][m, r] for r, c in phi0.items()) // 5 % 5
                        for m in range(1, W1 + 1)}
                sc = [s for s in range(1, 5)
                      if all(pull[m] == s * phi1.get(m, 0) % 5 for m in range(1, W1 + 1))]
                assert len(sc) == 1
                scalars.add(sc[0])
            assert len(scalars) == 1
            R["pull_scalar"] = scalars.pop()
            # pulling Phi_1 back through U^(0) gives nothing new
            for n in range(1, 6):
                pull = {m: sum(c * tables[0, n][m, r] for r, c in phi1.items())
                        for m in range(1, mk.column_bound(k, 0) + 1)}
                assert all(v % 5 == 0 for v in pull.values())
                assert mk.in_span(mk.PHI[k][0], {m: v // 5 for m, v in pull.items()},
                                  mk.column_bound(k, 0))
        # the base case and L_2
        P1, kap = rel0[0]
        assert kap == mk.psi(k, 1) and mk.in_lattice(k, 1, P1)
        R["deg_T0"] = len(P1) - 1
        exact = [min(v_p(c, 5) for c in P1 if c)]
        P2, K2 = G.apply(1, P1, kap)
        P2 = [int(Fraction(c)) for c in G.over(P2, K2, mk.psi(k, 2))]
        if k != 1:
            assert mk.in_lattice(k, 2, P2)
        exact.append(min(v_p(c, 5) for c in P2 if c))
        R["exact"] = exact
        R["e"] = [mk.e(k, a) for a in range(1, 9)]
        D["k"][str(k)] = R
    # the closed form of the d_25 conditions
    offsets = {-6: 4, -4: 1, -3: 1, -2: 1, -1: 2, 0: 1}
    for r in range(1, 8):
        f = {5 * r + o: c for o, c in offsets.items() if 1 <= 5 * r + o < mk.m_hi(25, 1)}
        assert f == mk.d25_row(r)
    D["rho_offsets"] = offsets
    # the progressions
    D["prog"] = {}
    for k in mk.KS:
        res = [(-mk.s(k, a)) % 5**a for a in range(1, AK + 1)]
        assert res[:5] == mk.PROGRESSIONS[k]
        assert all((24 * n - (k + 1)) % 5**a == 0 for a, n in enumerate(res, 1))
        D["prog"][str(k)] = res
        # 24 n = k + 1 is c n = d mod 5^a with c | 24
        assert all(mk.s(k, a) == mk.s(k, a - 1) + (5 ** (a - 1) * (k + 1) if a % 2 else 0)
                   for a in range(2, 30))
    return D


# =============================================================================
# The congruences, numerically
# =============================================================================


def euler_mod(N, M, step=1):
    c = [0] * N
    j = 0
    while True:
        hit = False
        for sign in (1, -1) if j else (1,):
            ex = step * (j * (3 * j - sign) // 2)
            if ex < N:
                c[ex] += (-1) ** j
                hit = True
        if not hit:
            return nmod_poly(c, M)
        j += 1


def least_v(D, ns, p, cap):
    best = cap
    for n in ns:
        c = int(D[n])
        if c == 0:
            continue
        v = 0
        while c % p == 0 and v < cap:
            c //= p
            v += 1
        best = min(best, v)
        if best == 0:
            break
    return best


def compute_numerics() -> dict:
    out = {}
    # d_1, modulo 5^12 7^10 (so valuations up to 12 and 10 are seen exactly)
    M = 5**12 * 7**10
    N = max(N5, N7)
    E1, E2 = euler_mod(N, M), euler_mod(N, M, 2)
    D1 = (E2 * E1.pow_trunc(4, N).inverse_series_trunc(N)).truncate(N)
    for p, top, bound, cap in ((5, A5, N5, 12), (7, A7, N7, 10)):
        rows = []
        for a in range(1, top + 1):
            lam = residue(12, 1, p, a)
            ns = range(lam, bound, p**a)
            rows.append([lam, len(ns), least_v(D1, ns, p, cap)])
        out[f"d1_{p}"] = rows
    out["d1_lit"] = []
    for p, modulus, res, power, bound in LIT_D1:
        ok = all(int(D1[n]) % p**power == 0 for n in range(res, bound, modulus))
        out["d1_lit"].append([p, modulus, res, power, ok])
    # d_k as in tests/test_congruence_dk_mod5.py, modulo 5^20, n < 200000
    E1, E2 = mk.euler(mk.NTERMS), mk.euler(mk.NTERMS, 2)
    for k in mk.KS:
        Dk = (E2.pow_trunc(k, mk.NTERMS)
              * E1.pow_trunc(3 * k + 1, mk.NTERMS).inverse_series_trunc(mk.NTERMS)
              ).truncate(mk.NTERMS)
        rows = []
        for a in range(1, AK + 1):
            lam = (-mk.s(k, a)) % 5**a
            ns = range(lam, mk.NTERMS, 5**a)
            rows.append([lam, len(ns), least_v(Dk, ns, 5, 20)])
        out[f"d{k}"] = rows
        for kk, modulus, res, power in mk.LITERATURE:
            if kk == k:
                assert all(int(Dk[n]) % 5**power == 0 for n in range(res, mk.NTERMS, modulus))
    return out


def compute(recompute: bool) -> dict:
    key = sha()
    if CACHE.exists() and not recompute:
        data = json.loads(CACHE.read_text())
        if data.get("key") == key:
            return data
    t0 = time.perf_counter()
    proc, xml = start_pytest()
    data = {"key": key, "times": {}}
    for name, fn in (("mod5", compute_mod5), ("mod7", compute_mod7), ("dk", compute_dk),
                     ("numerics", compute_numerics)):
        t = time.perf_counter()
        data[name] = fn()
        data["times"][name] = round(time.perf_counter() - t, 1)
        print(f"  computed {name} in {data['times'][name]} s", flush=True)
    data["pytest"] = finish_pytest(proc, xml)
    data["times"]["total"] = round(time.perf_counter() - t0, 1)
    CACHE.write_text(json.dumps(data, indent=1) + "\n")
    return data


# =============================================================================
# LaTeX helpers
# =============================================================================

WORDS = "zero one two three four five six seven eight nine ten eleven twelve".split()


def word(n):
    return WORDS[n] if 0 <= n < len(WORDS) else str(n)


def signed(c):
    """'+4', '-1' or '' (for 0), to follow a term inside a formula."""
    return "" if c == 0 else (f"+{c}" if c > 0 else f"{c}")


def big(n):
    """10^7 -> '10^{7}', 2*10^7 -> '2\\cdot10^{7}', 200000 -> '2\\cdot10^{5}'."""
    e = 0
    while n % 10 == 0 and n > 1:
        n //= 10
        e += 1
    if e < 3:
        return str(n * 10**e)
    return (f"{n}\\cdot" if n != 1 else "") + f"10^{{{e}}}"


def listing(items, last="and"):
    items = list(items)
    if len(items) == 1:
        return items[0]
    return ", ".join(items[:-1]) + f" {last} " + items[-1]


def math_list(items, last="and"):
    return listing([f"${x}$" for x in items], last)


def power(base, e):
    return f"{base}^{{{e}}}" if len(str(e)) > 1 else f"{base}^{e}"


def var_power(var, e):
    if e == 0:
        return ""
    if e == 1:
        return var
    return f"{var}^{{{e}}}"


def poly_terms(coeffs, var="x"):
    """[(sign, body)] for the nonzero terms, lowest power first."""
    out = []
    for r, c in enumerate(coeffs):
        if not c:
            continue
        mono = var_power(var, r)
        a = abs(c)
        body = (str(a) if a != 1 or not mono else "") + mono
        out.append(("-" if c < 0 else "+", body))
    return out


def join_terms(terms, cont=False):
    s = ""
    for k, (sign, body) in enumerate(terms):
        if k == 0 and not cont:
            s = ("-" if sign == "-" else "") + body
        elif k == 0:
            s = "{}" + f"{sign} {body}"
        else:
            s += f" {sign} {body}"
    return s


def poly_head(coeffs, var="x", n=3):
    """The first n terms and '+ \\cdots'."""
    return join_terms(poly_terms(coeffs, var)[:n]) + " + \\cdots"


def eta_tex(exps):
    def part(sign):
        out = []
        for d in sorted(exps):
            r = exps[d]
            if r * sign > 0:
                arg = "\\tau" if d == 1 else f"{d}\\tau"
                out.append(f"\\eta({arg})" + (f"^{{{abs(r)}}}" if abs(r) != 1 else ""))
        return "\\,".join(out) or "1"
    return f"\\frac{{{part(1)}}}{{{part(-1)}}}"


def qprod_tex(exps):
    order = Fraction(sum(d * r for d, r in exps.items()), 24)
    assert order.denominator == 1

    def part(sign):
        out = []
        for d in sorted(exps):
            r = exps[d]
            if r * sign > 0:
                base = "q" if d == 1 else f"q^{{{d}}}"
                out.append(f"\\qp{{{base}}}{{{base}}}" + (f"^{abs(r)}" if abs(r) != 1 else ""))
        return "".join(out) or "1"
    lead = var_power("q", int(order))
    return f"{lead}\\,\\frac{{{part(1)}}}{{{part(-1)}}}"


def cong(k, modulus, res, p_power):
    arg = f"{modulus}n" + (f"+{res}" if res else "")
    return f"d_{{{k}}}({arg})\\equiv0\\pmod{{{p_power}}}"


def form_tex(form, var):
    terms = []
    for m in sorted(form):
        c = form[m] % 5
        if c:
            terms.append(("+", (str(c) if c != 1 else "") + f"{var}({m})"))
    return join_terms(terms)


def coord(b, m):
    return f"s_{b}({m})"


def tt(name):
    return "\\texttt{" + name.replace("_", "\\_") + "}"


def breakable_tt(tex):
    """Allow line breaks after the underscores of names in \\texttt."""
    return re.sub(r"\\texttt\{([^{}]*)\}",
                  lambda mt: "\\texttt{" + mt.group(1).replace("\\_", "\\_\\allowbreak{}") + "}",
                  tex)


def chk(key, computed):
    """'' if the write-up's value agrees with the computed one, else a [CHECK]."""
    want = WRITEUP.get(key)
    if want is None or want == computed:
        return ""
    FLAGS.append(f"{key}: write-up {want!r}, computed {computed!r}")
    return " \\textbf{[CHECK]}"


# =============================================================================
# Displays filled to the measured text width
# =============================================================================


class Filler:
    """Displays 'lhs = t_1 + t_2 + ...', broken where the measured width requires."""

    def __init__(self):
        self.items = []

    def add(self, lhs, terms, end=""):
        self.items.append((lhs, terms, end))
        return f"%%FILL{len(self.items) - 1}%%"

    def add_list(self, items, end="."):
        """A display of items separated by ',\\qquad', filled line by line."""
        self.items.append((None, items, end))
        return f"%%FILL{len(self.items) - 1}%%"

    @staticmethod
    def list_line(items, a, b, end):
        return ",\\qquad ".join(items[a:b]) + ("," if b < len(items) else f" {end}")

    @staticmethod
    def line(lhs, terms, a, b, end):
        body = join_terms(terms[a:b], cont=a > 0)
        pre = f"{lhs} = " + ("\\quad " if a > 0 else "")
        return pre + body + (end if b == len(terms) else "")

    def resolve(self, tex):
        if not self.items:
            return tex
        cands = {"x"}
        for lhs, terms, end in self.items:
            n = len(terms)
            for a in range(n):
                for b in range(a + 1, min(n, a + 40) + 1):
                    cands.add(self.list_line(terms, a, b, end) if lhs is None
                              else self.line(lhs, terms, a, b, end))
        W = mme.measure(sorted(cands))
        tw = W["x"][1]
        out = {}
        for idx, (lhs, terms, end) in enumerate(self.items):
            if lhs is None:
                n, a, rows = len(terms), 0, []
                while a < n:
                    b = a + 1
                    while b < n and W[self.list_line(terms, a, b + 1, end)][0] <= tw:
                        b += 1
                    assert W[self.list_line(terms, a, b, end)][0] <= tw
                    rows.append("  " + self.list_line(terms, a, b, end))
                    a = b
                out[idx] = ("\\[\n" + rows[0] + "\n\\]" if len(rows) == 1 else
                            "\\begin{gather*}\n" + "\\\\\n".join(rows) + "\n\\end{gather*}")
                continue
            n, a, lines = len(terms), 0, []
            while a < n:
                b = a + 1
                while b < n and W[self.line(lhs, terms, a, b + 1, end)][0] <= tw:
                    b += 1
                assert W[self.line(lhs, terms, a, b, end)][0] <= tw, (lhs, a, b)
                lines.append((a, b))
                a = b
            if len(lines) == 1:
                out[idx] = f"\\[\n  {self.line(lhs, terms, 0, n, end)}\n\\]"
                continue
            rows = []
            for a, b in lines:
                body = join_terms(terms[a:b], cont=a > 0) + (end if b == n else "")
                rows.append((f"  {lhs} &= " if a == 0 else "  &\\quad ") + body)
            out[idx] = "\\begin{align*}\n" + "\\\\\n".join(rows) + "\n\\end{align*}"
        return re.sub(r"%%FILL(\d+)%%", lambda m: out[int(m.group(1))], tex)


FILL = Filler()


# =============================================================================
# Tables in the style of Appendix A
# =============================================================================

FULL_CAPTIONS = 3
CAPTIONS = [0]


def table(label, caption, short, header, rows, notes=(), blocks=None):
    """A compact longtable in the style of Appendix A. header is a row of cells,
    or a list of rows; the first column holds the row labels. A row None is a
    rule between groups of rows. With blocks, (header, rows) blocks are stacked
    and separated by rules, as in Appendix A.

    The first header is part of longtable's first head, so it is never left at
    the foot of a page without the rows below it; a single-block table repeats
    it on continuation pages."""
    CAPTIONS[0] += 1
    cap = caption if CAPTIONS[0] <= FULL_CAPTIONS else short
    blocks = blocks or [(header, rows)]
    blocks = [([h] if isinstance(h[0], str) else h, rs) for h, rs in blocks]
    ncol = max(len(h[0]) for h, _ in blocks)
    spec = "@{}l" + "r" * (ncol - 1) + "@{}"

    def head_rows(h):
        return [" & ".join(hr) + " \\\\*" for hr in h] + ["\\midrule"]

    first = head_rows(blocks[0][0])
    cont = first if len(blocks) == 1 else []
    out = ["{\\footnotesize\\setlength{\\tabcolsep}{2.5pt}",
           f"\\begin{{longtable}}{{{spec}}}",
           f"\\caption{{{cap}}}",
           f"\\label{{tab:{label}}}\\\\",
           "\\toprule", *first, "\\endfirsthead",
           f"\\multicolumn{{{ncol}}}{{@{{}}l}}{{\\emph{{Table~\\ref{{tab:{label}}}, continued}}}} \\\\",
           "\\toprule", *cont, "\\endhead",
           f"\\multicolumn{{{ncol}}}{{r@{{}}}}{{\\emph{{continued on the next page}}}} \\\\",
           "\\endfoot", "\\endlastfoot"]
    for bi, (h, rs) in enumerate(blocks):
        if bi:
            out.append("\\midrule")
            out.extend(head_rows(h))
        for r in rs:
            out.append("\\midrule" if r is None else " & ".join(r) + " \\\\")
    out.append("\\bottomrule")
    out.append("\\end{longtable}")
    if notes:
        out.append("\\vspace{-\\LTpost}\\begin{center}")
        out.append("\\begin{tabular}{@{}l@{}}")
        out.append(" \\\\\n".join(notes))
        out.append("\\end{tabular}")
        out.append("\\end{center}")
    out.append("}")
    return "\n".join(out) + "\n"


def m(x):
    return f"${x}$"


def rng(a, b):
    return str(a) if a == b else f"{a}\\text{{--}}{b}"


def slack_cell(s):
    return "--" if s is None or s == math.inf else m(s)


# =============================================================================
# The values
# =============================================================================


def check_test_refs(tex, results):
    """Replace <<T:file:name>> by the test's name; check that it passed."""
    missing = []

    def sub(mt):
        key, name = mt.group(1), mt.group(2)
        got = {k: v for k, v in results[key].items() if k.split("[")[0] == name}
        if not got or any(v != "passed" for v in got.values()):
            missing.append(f"{key}:{name} {got}")
            return tt(name) + " \\textbf{[CHECK]}"
        return tt(name)

    tex = re.sub(r"<<T:(\w+):(\w+)>>", sub, tex)
    FLAGS.extend(f"test not passed or not found: {x}" for x in missing)
    return tex


def proof_assumptions(data):
    """The hand-written proofs in the template use these constants."""
    d5, d7 = data["mod5"], data["mod7"]
    assert (d5["th1"], d5["th0"], d5["pi1"], d5["pi0"], d5["pi1_0"]) == (-13, -10, -1, -10, 4)
    assert [w["c0"] for w in d5["w"]] == [-((-1) ** k) * math.comb(5, k) for k in range(1, 6)]
    assert min(m7.THETA_C.values()) >= -18 and max(m7.THETA_C.values()) <= 2
    assert min([*m7.EPS0.values(), *d7["bs_c"].values()]) >= -18


def values_mod5(data, V):
    D, num = data["mod5"], data["numerics"]["d1_5"]
    lam = D["lam"]
    cases = [cong(1, 5**a, lam[a - 1], 5 ** (a // 2)) for a in (2, 4, 6)]
    V["mod5.cases"] = FILL.add_list(cases)
    V["mod5.A"] = str(A5)
    V["mod5.N"] = big(N5)
    lit = {(p, mo, r): (pw, ok) for p, mo, r, pw, ok in data["numerics"]["d1_lit"]}
    V["mod5.lit_bdt"] = m(cong(1, 25, lam[1], 5))
    pw, ok = lit[5, 125, 23]
    assert lam[2] != 23  # a different progression
    V["mod5.lit_g"] = m(cong(1, 125, 23, 5**pw)) + ("" if ok else " \\textbf{[CHECK]}")
    if not ok:
        FLAGS.append("d_1(125n+23) = 0 mod 25 fails numerically")
    V["mod5.exact"] = math_list([power(5, e) for e in D["exact"]]) + chk("mod5.exact", D["exact"])
    V["mod5.exact_n"] = str(len(D["exact"]))
    least = [row[2] for row in num]
    extra = [(a, least[a - 1] - a // 2) for a in range(1, A5 + 1) if least[a - 1] != a // 2]
    assert all(x > 0 for _, x in extra)
    V["mod5.notsharp"] = math_list([f"a={a}" for a, _ in extra]) + chk("mod5.least", least)
    V["mod5.notsharp_extra"] = (
        "one more power of $5$" if all(x == 1 for _, x in extra) else "more powers of $5$")
    x, z, A = m5.x.exponents, m5.z.exponents, m5.A.exponents
    assert A == {1: -4, 2: 1, 25: 4, 50: -1}  # q^2 D_1(q) / D_1(q^25)
    V["mod5.x_eta"], V["mod5.x_q"] = eta_tex(x), qprod_tex(x)
    V["mod5.z_eta"], V["mod5.A_eta"] = eta_tex(z), eta_tex(A)
    V["mod5.A_ord"] = str(int(m5.A.order_at_cusp(math.inf)))
    V["mod5.lam1"] = str(lam[0])
    (se,), (so,), (lo,), (le,) = D["lam_step_even"], D["lam_step_odd"], D["lam_odd"], D["lam_even"]
    assert lo + 12 * se == 5 * le and le + 12 * so == 5 * lo
    V["mod5.se"], V["mod5.so"], V["mod5.lo"], V["mod5.le"] = map(str, (se, so, lo, le))
    rows = []
    for j, a in enumerate(m5.MODULAR_EQUATION):
        if all(c <= 0 for c in a):
            body = "-(" + join_terms(poly_terms([-c for c in a])) + ")"
        else:
            body = join_terms(poly_terms(a))
        rows.append(f"  a_{j}(x) &= {body}" + ("," if j < 4 else "."))
    V["mod5.aj"] = "\\\\\n".join(rows)
    sign, e = D["b0"]
    V["mod5.B0"] = ("-" if sign < 0 else "") + f"z(5\\tau)^{{{e}}}"
    V["mod5.kappa0"], V["mod5.kappa1"] = str(m5.KAPPA[0]), str(m5.KAPPA[1])
    for key in ("pi1", "pi1_0", "pi0", "th1", "th0", "low1", "low0"):
        V[f"mod5.{key}"] = signed(D[key])
    (omega,) = mk.PHI[1][1]
    V["mod5.omega"] = form_tex(omega, "s")
    devs = D["deviants"]
    pairs = [f"({mm},{r})" for mm, r, _ in devs]
    V["mod5.dev"] = "$, $".join(pairs[:-1]) + "$ and $" + pairs[-1]
    lhs = sorted({v for _, _, v in devs})
    assert len(lhs) == 1
    V["mod5.dev_lhs"] = str(lhs[0])
    w0 = [w["c0"] for w in D["w"]]
    V["mod5.rec"] = join_terms([("-" if c < 0 else "+", (str(abs(c)) if abs(c) != 1 else "") + f"c(n-{k})")
                                for k, c in enumerate(w0, 1)])
    V["mod5.w0"] = ", ".join(map(str, w0))
    assert all(w["vmin"] >= 2 for w in D["w"]) and all(c % 5 == 0 for c in w0[:4])
    assert w0[4] % 5 == 1
    V["mod5.period"] = str(D["period25"])
    assert 25 % D["period25"] == 0
    V["mod5.devcoef"] = ", ".join(map(str, D["devcoef"])) + chk("mod5.devcoef", D["devcoef"])
    res = sorted({c % 5 for c in D["devcoef"]})
    assert res == sorted({omega[mm] % 5 for mm in (1, 2, 3)}) and len(res) == 1
    assert sorted(omega) == [mm for mm, _, _ in devs]
    V["mod5.devres"] = str(res[0])
    V["mod5.reps"] = ", ".join(map(str, m5.REPRESENTATIVES))
    assert all(nz == 0 for _, nz in D["omega"].values())
    L1 = D["L1"]
    assert L1[0] == 0
    V["mod5.L1"] = poly_head(L1) + chk("mod5.L1", L1[1:4])
    s = sum(L1[1:4])
    assert s % 5 == 0
    V["mod5.omegaL1"] = "+".join(map(str, L1[1:4])) + f"={s}"


def values_mod7(data, V):
    D, num = data["mod7"], data["numerics"]["d1_7"]
    lam = D["lam"]
    V["mod7.cases"] = FILL.add_list([cong(1, 7**a, lam[a - 1], 7 ** (a // 2)) for a in (2, 4, 6)])
    V["mod7.A"], V["mod7.N"] = str(A7), big(N7)
    lit = [(r, ok) for p, mo, r, pw, ok in data["numerics"]["d1_lit"] if p == 7]
    V["mod7.bdt"] = ", ".join(str(r) for r, _ in lit)
    if not all(ok for _, ok in lit):
        V["mod7.bdt"] += "\\textbf{[CHECK]}"
        FLAGS.append("a Baruah-Das-Talukdar congruence fails numerically")
    assert lam[1] in [r for r, _ in lit]
    V["mod7.lam2"] = str(lam[1])
    V["mod7.exact"] = math_list([power(7, e) for e in D["exact"]]) + chk("mod7.exact", D["exact"])
    V["mod7.exact_n"] = str(len(D["exact"]))
    least = [row[2] for row in num]
    bad = [a for a in range(1, A7 + 1) if least[a - 1] != a // 2]
    V["mod7.sharp"] = ("$\\lfloor a/2\\rfloor$ for every $a\\le" + str(A7) + "$" if not bad else
                       "$\\lfloor a/2\\rfloor$ except at " + math_list([f"a={a}" for a in bad])
                       ) + chk("mod7.least", least)
    V["mod7.z_eta"], V["mod7.y0_eta"] = eta_tex(bs.z.exponents), eta_tex(bs.y0.exponents)
    V["mod7.y0q"] = str(D["y0_q"])
    assert m7.A1.exponents == {1: -4, 2: 1, 49: 4, 98: -1}  # q^4 D_1(q) / D_1(q^49)
    V["mod7.A_eta"] = eta_tex(m7.A1.exponents)
    V["mod7.A_ord"] = str(int(m7.A1.order_at_cusp(math.inf)))
    V["mod7.lam1"] = str(lam[0])
    (se,), (so,), (lo,), (le,) = D["lam_step_even"], D["lam_step_odd"], D["lam_odd"], D["lam_even"]
    V["mod7.se"], V["mod7.so"], V["mod7.lo"], V["mod7.le"] = map(str, (se, so, lo, le))
    nrel = sum(len(v) for v in D["shape"].values())
    V["mod7.nrel"], V["mod7.nrel_half"] = str(nrel), str(nrel // 2)
    ks = {i: {k for key, v in D["shape"].items() if key[0] == str(i) for _, _, k in v} for i in (0, 1)}
    assert ks == {0: {m7.KAPPA[0]}, 1: {m7.KAPPA[1]}}
    V["mod7.kappa0"], V["mod7.kappa1"] = str(m7.KAPPA[0]), str(m7.KAPPA[1])
    sign, e = D["b0"]
    V["mod7.B0"] = ("-" if sign < 0 else "") + f"z(7\\tau)^{{{e}}}"
    V["mod7.eps"] = ",\\ ".join(f"\\varepsilon_{{{b}{g}}}={c}" for (b, g), c in m7.EPS0.items())
    sp, gen = D["special"], D["general_at_0"]
    assert all(pi == v for _, pi, v in sp) and all(g - pi == 1 for (_, pi, _), g in zip(sp, gen))
    V["mod7.special"] = listing(
        [f"$\\pi^{{(1)}}_{{{key[1]}{key[2]}}}({key[3]},{key[4]})={pi}$" for key, pi, _ in sp]
    ) + (f" instead of ${gen[0]}$" if len(set(gen)) == 1 else " instead of " + math_list(map(str, gen)))
    fa = D["floor_fail_a"]
    assert all(j == 0 for j, _ in fa)
    a0v = D["a0_v"]
    V["mod7.a0v"] = "the coefficients of " + math_list([var_power("x", t) for _, t in fa]) + \
        " in $a_0$ have $v_7$ equal to " + math_list([str(a0v[str(t)]) for _, t in fa]) + \
        ", where the floor bound gives " + math_list([str((7 * t - 6) // 9) for _, t in fa])
    V["mod7.failcoef"] = math_list([var_power("x", t) for _, t in fa])
    units = [(k, w["c0"]) for k, w in enumerate(D["w"], 1) if w["c0"] % 7]
    V["mod7.unitk"] = ", ".join(str(k) for k, _ in units)
    V["mod7.unitw"] = math_list([str(c) for _, c in units]) + chk(
        "mod7.w0", {k: c for k, c in units})
    assert all(w["vmin"] >= 2 for w in D["w"]) and all(w["slack"] >= 0 for w in D["w"])
    V["mod7.C"] = ",\\ ".join(f"C_{{{i}{b}}}={c}" for (i, b), c in m7.THETA_C.items())
    V["mod7.omega"] = join_terms([("-" if o < 0 else "+", coord(b, mm))
                                  for o, (b, mm) in zip(m7.OMEGA, m7.DEVIANT, strict=True)])
    devs = D["deviants"]
    assert all(d[0] == 1 and d[5] == -1 for d in devs)
    (g,), (r,) = {d[2] for d in devs}, {d[4] for d in devs}
    bm = [(d[1], d[3]) for d in devs]
    assert bm == m7.DEVIANT
    V["mod7.dev_g"], V["mod7.dev_r"] = str(g), str(r)
    V["mod7.dev_bm"] = ",".join(f"({b},{mm})" for b, mm in bm)
    V["mod7.Cmin"] = str(min(m7.THETA_C.values()))
    V["mod7.Cmax"] = str(max(m7.THETA_C.values()))
    V["mod7.epsmin"] = str(min([*m7.EPS0.values(), *D["bs_c"].values()]))
    V["mod7.bsc"] = ", ".join(str(D["bs_c"][f"{b},{g}"]) for b in (0, 1) for g in (0, 1))
    V["mod7.period"] = str(D["period49"])
    assert 343 % D["period49"] == 0
    dc = [D["devcoef"][f"{b},{mm}"] for b, mm in m7.DEVIANT]
    assert all(len(v) == 1 for v in dc)
    dc = [v[0] if v[0] <= 3 else v[0] - 7 for v in dc]
    assert dc == m7.OMEGA
    V["mod7.devcoef"] = ", ".join(map(str, dc))
    V["mod7.t0"] = math_list([f"t_{b}({mm})" for b, mm in D["theta0_zero"]])
    V["mod7.nsmall"] = word(len(m7.SMALL))
    groups = {}
    for b, mm in m7.SMALL:
        groups.setdefault(b, []).append(mm)
    V["mod7.small"] = listing(
        [f"$s_{b}({ms[0]}),\\dots,s_{b}({ms[-1]})$" for b, ms in groups.items()])
    for ms in groups.values():
        assert ms == list(range(ms[0], ms[-1] + 1))
    V["mod7.nreps"] = str(len(range(2, D["period49"], 7)))
    others = [("-" if o > 0 else "+", coord(b, mm)) for o, (b, mm) in
              zip(m7.OMEGA[1:], m7.DEVIANT[1:], strict=True)]
    assert m7.OMEGA[0] == 1
    V["mod7.kernel"] = "7u" + " " + join_terms(others, cont=True)[2:]
    a, b = D["L1"]
    V["mod7.L1a"], V["mod7.L1b"] = poly_head(a), poly_head(b)
    om = D["omegaL1"]
    assert om % 7 == 0
    V["mod7.omegaL1"] = f"{om}=7\\cdot{om // 7}" + chk("mod7.omegaL1", om)


E_TEX = {15: (lambda a: (a + 1) // 2, "\\lfloor(a+1)/2\\rfloor"),
         19: (lambda a: (a - 1) // 2, "\\lfloor(a-1)/2\\rfloor"),
         25: (lambda a: a // 2 + 1, "\\lfloor a/2\\rfloor+1")}


def values_dk(data, V):
    D, num = data["dk"], data["numerics"]
    thms = []
    reduced = []
    for k in mk.KS:
        f, etex = E_TEX[k]
        assert all(mk.e(k, a) == f(a) for a in range(1, 60))
        prog = D["prog"][str(k)]
        up = [a for a in range(1, AK + 1) if mk.e(k, a) > 0 and mk.e(k, a) > mk.e(k, a - 1)][:3]
        cases = FILL.add_list([cong(k, 5**a, prog[a - 1], 5 ** mk.e(k, a)) for a in up])
        g = math.gcd(24, k + 1)
        reduced.append(f"{24 // g}n\\equiv{(k + 1) // g}")
        thms.append(
            f"\\begin{{theorem}}\\label{{thm:d{k}}}\n"
            f"Let $n\\ge0$ and $a\\ge1$ with $24n\\equiv{k + 1}\\pmod{{5^a}}$. Then\n"
            f"$d_{{{k}}}(n)\\equiv0\\pmod{{5^{{{etex}}}}}$. In particular, for all $n\\ge0$,\n"
            f"{cases}\n\\end{{theorem}}")
    V["dk.theorems"] = "\n\n".join(thms)
    V["dk.reduced"] = math_list(reduced)
    V["dk.A"], V["dk.N"] = str(AK), big(mk.NTERMS)
    lit = mk.LITERATURE
    assert len(lit) == 9

    def cg(entry):
        k, mo, r, pw = entry
        return cong(k, mo, r, 5**pw)
    V["dk.lit_dhs"] = "The congruences " + math_list([cg(x) for x in lit[0:2]])
    V["dk.lit_bs"] = "The congruence " + m(cg(lit[2]))
    V["dk.lit_g"] = "The congruences " + math_list([cg(x) for x in lit[3:6]])
    V["dk.lit_new"] = math_list([cg(x) for x in lit[6:9]])
    loga = [round(math.log(mo, 5)) for _, mo, _, _ in lit]
    assert loga[:6] == [1, 1, 2, 2, 3, 3]
    assert [lit[i][0] for i in range(6)] == [15, 25, 15, 25, 19, 15]
    assert all(mk.e(k, a + 1) == mk.e(k, a) for (k, *_), a in zip(lit[3:6], loga[3:6]))
    for k in mk.KS:  # the least valuation on each progression is e(a)
        least = [row[2] for row in num[f"d{k}"]]
        assert least == [mk.e(k, a) for a in range(1, AK + 1)], (k, least)
    R = {k: D["k"][str(k)] for k in (1, *mk.KS)}
    for k in (1, *mk.KS):
        assert R[k]["best_eps"] == mk.eps0(k) and R[k]["lows"] == R[k]["r0"]
        assert [s[0] for s in R[k]["shape"]] == [6 * k + 3 + 5 * j for j in range(5)]
        assert [s[1] for s in R[k]["shape"]] == [-((-(j + k + 1)) // 5) for j in range(5)]
        assert all(ok for step in R[k]["DEF"].values() for pair in step for ok in pair)
        assert R[k]["exact"] == [mk.e(k, 1), mk.e(k, 2)]
    for k in mk.KS:
        exact = R[k]["exact"]
        if WRITEUP["dk.exact"][k] != exact:
            FLAGS.append(f"dk.exact {k}: write-up {WRITEUP['dk.exact'][k]}, computed {exact}")
    T0 = [(k, R[k]["T0"]) for k in mk.KS]
    V["dk.T0"] = listing([f"${join_terms(poly_terms([0] * lead + [c0, c1]))} + \\cdots$ ($k={k}$)"
                          for k, (lead, c0, c1) in T0])
    V["dk.T0n"] = math_list([f"d_{{{k}}}({R[k]['T0_n']})" for k in mk.KS])
    # the constants
    head = ["", "$C_1$", "$C_0$", "$g_1$", "$g_0$", "$e(1)$"]
    body = []
    for k in (*mk.KS, 1):
        body.append([f"$d_{{{k}}}$"] + [m(mk.TH[k][1]), m(mk.TH[k][0]), m(mk.GAIN[k][1]),
                                         m(mk.GAIN[k][0]), m(mk.e(k, 1))])
    V["dk.consts"] = ("\\begin{tabular}{@{}l" + "r" * 5 + "@{}}\n\\toprule\n" + " & ".join(head)
                      + " \\\\\n\\midrule\n" + " \\\\\n".join(" & ".join(r) for r in body)
                      + " \\\\\n\\bottomrule\n\\end{tabular}")
    V["dk.mhi"] = listing([f"${R[k]['m_hi'][1]}$ and ${R[k]['m_hi'][0]}$ ($d_{{{k}}}$)"
                           for k in mk.KS])
    for k in mk.KS:
        dev = mk.DEVIANTS[k]
        step = dev[0]
        assert R[k]["dev"][str(step)]["count"] == dev[1] and R[k]["dev"][str(1 - step)]["count"] == 0
    chk("dk.devcount", {k: R[k]["dev"][str(mk.DEVIANTS[k][0])]["count"] for k in mk.KS})
    for k in (15, 19):
        (phi0,), (phi1,) = mk.PHI[k][0], mk.PHI[k][1]
        disp = FILL.add(f"\\varphi_{{{k}}}", [("+", t[1]) if i else t for i, t in enumerate(
            [("+", (str(c % 5) if c % 5 != 1 else "") + f"u({mm})") for mm, c in sorted(phi1.items())])],
            end=".")
        V[f"dk.phi{k}"] = (f"$\\Phi_0=\\{{{form_tex(phi0, 't')}\\}}$ and "
                           f"$\\Phi_1=\\{{\\varphi_{{{k}}}\\}}$, where\n{disp}")
        V[f"dk.nrows{k}"] = str(len(R[k]["dev"]["0"]["intervals"]))
        V[f"dk.zero{k}"] = str(R[k]["zero_rows"])
        s = R[k]["pull_scalar"]
        V[f"dk.pull{k}"] = "$\\Phi_1$" if s == 1 else f"${s}\\Phi_1$"
    off = {int(o): c for o, c in D["rho_offsets"].items()}
    V["dk.rho"] = join_terms([("+", (str(c) if c != 1 else "") + f"u(5r{signed(o)})")
                              for o, c in sorted(off.items())])
    V["dk.rho_top"] = str(R[25]["m_hi"][1])
    V["dk.rho1"] = form_tex(mk.d25_row(1), "u")
    V["dk.rho7"] = form_tex(mk.d25_row(7), "u")
    V["dk.degT0"] = math_list([str(R[k]["deg_T0"]) for k in mk.KS])
    # the deviant rows of d_25 are rho_1, ..., rho_7, and they span Phi_1
    assert [iv[0] for iv in R[25]["dev"]["1"]["intervals"]] == list(range(1, 8))


# =============================================================================
# Appendix B
# =============================================================================


def appendix(data):
    out = []
    w = out.append
    d5, d7, dk, num = data["mod5"], data["mod7"], data["dk"], data["numerics"]
    py = data["pytest"]
    ntests = sum(len(v) for v in py["results"].values())
    w("% Generated by article/make_congruences.py; do not edit by hand.")
    w("")
    w("Everything in this appendix was recomputed by the script \\texttt{make\\_congruences.py} "
      "in the \\texttt{article} directory, from the objects of the three tests named in "
      f"Section~\\ref{{sec:congruences}}, which it also reruns (${ntests}$ tests, all passed, "
      f"in ${py['time']}$\\,s). The \\emph{{slack}} of a bound is the least value of "
      "$v_p(c)$ minus the bound over the coefficients $c$ it covers; a slack of $0$ means "
      "that the bound is attained.")
    w("")
    w("\\subsection{\\texorpdfstring{$d_1$ modulo powers of $5$}{d\\_1 modulo powers of 5}}"
      "\\label{app:cg-mod5}")
    w("The data for Theorem~\\ref{thm:d1mod5}: the progressions, the fundamental relations, "
      "the base cases of Theorem~\\ref{thm:mod5-A}, the polynomials $a_j$ and $w(k)$, and the "
      "check of Proposition~\\ref{prop:mod5-F}.")
    w("")
    lam = d5["lam"]
    head = ["$a$"] + [m(a) for a in range(1, A5 + 1)]
    ex = d5["exact"] + [None] * (A5 - len(d5["exact"]))
    rows = [["$\\lambda_a$"] + [m(lam[a - 1]) for a in range(1, A5 + 1)],
            ["$\\lfloor a/2\\rfloor$"] + [m(a // 2) for a in range(1, A5 + 1)],
            ["least $v_5(d_1(n))$"] + [m(r[2]) for r in num["d1_5"]],
            ["values of $n$"] + [m(r[1]) for r in num["d1_5"]],
            ["$v_5$ of $L_a$"] + [slack_cell(e) for e in ex]]
    w(table("cg-mod5-prog",
            "The progressions $n=5^aN+\\lambda_a$ of Theorem~\\ref{thm:d1mod5}: the exponent "
            "$\\lfloor a/2\\rfloor$ of the theorem, the least $v_5(d_1(n))$ over the "
            f"$n<{big(N5)}$ in the progression, the number of such $n$, and the exact power of "
            "$5$ dividing the numerator of $L_a$.",
            "Theorem~\\ref{thm:d1mod5}: progressions and sharpness.", head, rows,
            notes=[f"$d_1(n)$ computed modulo $5^{{12}}7^{{10}}$ for $n<{big(max(N5, N7))}$."]))
    w("")
    w("The fundamental relations, proved by \\texttt{u\\_polynomial}:")
    rel = d5["relations"]
    for i in ("1", "0"):
        for j, (P, k) in enumerate(rel[i]):
            lhs = (f"z^{{{k}}}" if k else "") + f"U^{{({i})}}({var_power('x', j) or '1'})"
            if j == 0:
                lhs = lhs.replace("U^{(1)}(1)", "U^{(1)}(1)")
            w(FILL.add(lhs, poly_terms(P), end="," if (i, j) != ("0", 4) else "."))
    w("")
    cells = [(i, mm) for i in (1, 0) for mm in range(5)]
    head = [["$i$"] + [m(i) for i, _ in cells], ["$m$"] + [m(mm) for _, mm in cells]]
    rows = [["lowest power"] + [m(d5["base"][f"{i},{mm}"]["low"]) for i, mm in cells],
            ["$r_i(m)$"] + [m(d5["base"][f"{i},{mm}"]["r"]) for i, mm in cells],
            ["slack of $\\pi_i$"] + [m(d5["base"][f"{i},{mm}"]["slack"]) for i, mm in cells]]
    w(table("cg-mod5-base",
            "Base cases of Theorem~\\ref{thm:mod5-A}: for each step $i$ and $0\\le m\\le4$, over "
            "$1\\le n\\le5$, the lowest power of $x$ in $P_{m,n}$, the bound $r_i(m)$, and the "
            "slack of the bound $\\pi_i(m,r)$.",
            "Theorem~\\ref{thm:mod5-A}: base cases.", head, rows))
    w("")
    head = [""] + [f"$a_{j}$" for j in range(5)] + [f"$w({k})$" for k in range(1, 6)]
    aj = m5.MODULAR_EQUATION
    rows = [["degree"] + [m(len(a) - 1) for a in aj] + [m(x["deg"]) for x in d5["w"]],
            ["constant term"] + [m(a[0]) for a in aj] + [m(x["c0"]) for x in d5["w"]],
            ["slack"] + [m(x["slack"]) for x in d5["aj"]] + [m(x["slack"]) for x in d5["w"]],
            ["least $v_5$, $l\\ge1$"] + [m(min(v_p(c, 5) for c in a[1:] if c)) for a in aj]
            + [m(x["vmin"]) for x in d5["w"]]]
    w(table("cg-mod5-w",
            "The coefficients $a_j$ of the modular equation and the polynomials $w(k)$: the "
            "slack of $v_5\\ge\\lfloor(5l+j)/6\\rfloor$ (for $a_j$) and of "
            "$v_5\\ge\\lfloor(5l+5)/6\\rfloor$ (for $w(k)$, $l\\ge1$) at $x^l$.",
            "The $a_j$ and $w(k)$ for $d_1$ modulo powers of $5$.", head, rows,
            notes=[f"The recurrence of Lemma~\\ref{{lem:mod5-C}} has period ${d5['period25']}$ modulo $25$."]))
    w("")
    reps = m5.REPRESENTATIVES
    head = ["$n$"] + [m(n) for n in reps]
    rows = [["coefficients"] + [m(d5["omega"][str(n)][0]) for n in reps],
            ["nonzero mod $5$"] + [m(d5["omega"][str(n)][1]) for n in reps]]
    w(table("cg-mod5-F", "", "Proposition~\\ref{prop:mod5-F}: the form $\\Omega(f')$ on the kernel of $\\Omega$.",
            head, rows, notes=["Parameters $u,s(2),\\dots,s(15)$; every $t(r)$, $r\\le3$, is integral."]))
    w("")
    # ---- mod 7
    w("\\subsection{\\texorpdfstring{$d_1$ modulo powers of $7$}{d\\_1 modulo powers of 7}}"
      "\\label{app:cg-mod7}")
    w("The data for Theorem~\\ref{thm:d1mod7}. The fundamental relations are too long to print; "
      "Table~\\ref{tab:cg-mod7-rel} gives their shape.")
    w("")
    lam = d7["lam"]
    head = ["$a$"] + [m(a) for a in range(1, A7 + 1)]
    ex = d7["exact"] + [None] * (A7 - len(d7["exact"]))
    rows = [["$\\lambda_a$"] + [m(lam[a - 1]) for a in range(1, A7 + 1)],
            ["$\\lfloor a/2\\rfloor$"] + [m(a // 2) for a in range(1, A7 + 1)],
            ["least $v_7(d_1(n))$"] + [m(r[2]) for r in num["d1_7"]],
            ["values of $n$"] + [m(r[1]) for r in num["d1_7"]],
            ["$v_7$ of $L_a$"] + [slack_cell(e) for e in ex]]
    w(table("cg-mod7-prog", "", "Theorem~\\ref{thm:d1mod7}: progressions and sharpness.", head, rows,
            notes=[f"Over $n<{big(N7)}$; $12\\lambda_a\\equiv1\\pmod{{7^a}}$."]))
    w("")
    head = ["$j$"] + [m(j) for j in range(14)]
    rows = []
    for i in (1, 0):
        for b in (0, 1):
            sh = d7["shape"][f"{i},{b}"]
            g = "y" if b else ""
            lab = f"$U^{{({i})}}({g}x^j)$"
            rows.append([lab + ": $Q_0$"] + [m(s[0]) for s in sh])
            rows.append(["\\quad $Q_1$"] + [m(s[1]) for s in sh])
    w(table("cg-mod7-rel", "",
            "The $56$ fundamental relations on $X_0(14)$: degrees of $Q_0,Q_1$.", head, rows,
            notes=[f"$U^{{(i)}}(y^bx^j)=(Q_0+yQ_1)/z^{{\\kappa_i}}$, $\\kappa_1={m7.KAPPA[1]}$, "
                   f"$\\kappa_0={m7.KAPPA[0]}$; computed in ${d7['relations_time']}$\\,s."]))
    w("")
    head = ["$m$"] + [m(mm) for mm in range(14)]
    rows = []
    for i in (1, 0):
        for b in (0, 1):
            for g in (0, 1):
                rows.append([f"$i,b,g={i},{b},{g}$"] + [
                    slack_cell(d7["base"][f"{i},{b},{g},{mm}"]) for mm in range(14)])
    w(table("cg-mod7-base", "", "Theorem~\\ref{thm:mod7-A}: slack of $\\pi^{(i)}_{bg}$ in the base cases.",
            head, rows, notes=["Over $1\\le n\\le14$; $m=0$, $b=0$ is the auxiliary case, without "
                               "the constant term of $U_7(1/z^n)$."]))
    w("")
    ws = d7["w"]
    head = ["$k$", "degree", "$w(k)_0$", "slack, $l\\ge1$", "least $v_7$, $l\\ge1$"]
    rows = [[m(k), m(x["deg"]), m(x["c0"]), m(x["slack"]), m(x["vmin"])] for k, x in enumerate(ws, 1)]
    w(table("cg-mod7-w", "", "The polynomials $w(k)$ on $X_0(14)$.", head, rows,
            notes=["Slack of $v_7\\ge\\lfloor(7l+17)/9\\rfloor$ at $x^l$; "
                   f"the recurrence has period ${d7['period49']}$ modulo $49$."]))
    w("")
    # ---- d_k
    w("\\subsection{\\texorpdfstring{$d_{15}$, $d_{19}$ and $d_{25}$ modulo powers of $5$}"
      "{d\\_15, d\\_19 and d\\_25 modulo powers of 5}}\\label{app:cg-dk}")
    w("The data for Theorems~\\ref{thm:d15}--\\ref{thm:d25}; the column $k=1$ is $d_1$ modulo "
      "powers of $5$, which the tests run through the same checks as a control.")
    w("")
    head = ["$a$"] + [m(a) for a in range(1, AK + 1)]
    rows = []
    for k in mk.KS:
        rk = dk["k"][str(k)]
        rws = num[f"d{k}"]
        ex = rk["exact"] + [None] * (AK - 2)
        if rows:
            rows.append(None)
        rows += [
            [f"$d_{{{k}}}$: residue"] + [m(r[0]) for r in rws],
            ["\\quad $e(a)$"] + [m(mk.e(k, a)) for a in range(1, AK + 1)],
            ["\\quad least $v_5(d_k(n))$"] + [m(r[2]) for r in rws],
            ["\\quad values of $n$"] + [m(r[1]) for r in rws],
            ["\\quad $v_5$ of $L_a$"] + [slack_cell(e) for e in ex]]
    w(table("cg-dk-prog", "", "Theorems~\\ref{thm:d15}--\\ref{thm:d25}: progressions and sharpness.",
            head, rows,
            notes=[f"$n=5^aN+{{}}$residue, over $n<{big(mk.NTERMS)}$; $d_k(n)$ modulo $5^{{20}}$."]))
    w("")
    head = ["$j$"] + [m(j) for j in range(5)]
    rows = []
    for k in mk.KS:
        sh = dk["k"][str(k)]["shape"]
        rows.append([f"$d_{{{k}}}$: degree"] + [m(s[0]) for s in sh])
        rows.append(["\\quad lowest power"] + [m(s[1]) for s in sh])
    w(table("cg-dk-rel", "", "The fundamental relations $T_j=z^{k+1}U^{(0)}(x^j)$.", head, rows,
            notes=["Degree $6k+3+5j$, lowest power $\\lceil(j+k+1)/5\\rceil$."]))
    w("")
    ks = (1, *mk.KS)
    R = {k: dk["k"][str(k)] for k in ks}
    head = [""] + [f"$k={k}$" for k in ks]
    rows = [["$\\kappa_0$"] + [m(mk.kappa(k, 0)) for k in ks],
            ["$\\varepsilon_0=-(6k+4)$"] + [m(mk.eps0(k)) for k in ks],
            ["$r_0(m)$, $m=0,\\dots,4$"] + [m(",".join(map(str, R[k]["r0"]))) for k in ks],
            ["lowest power"] + [m(",".join(map(str, R[k]["lows"]))) for k in ks],
            ["largest $\\varepsilon$ allowed"] + [m(R[k]["best_eps"]) for k in ks]]
    w(table("cg-dk-A", "", "Theorem~\\ref{thm:dk-A}: base cases $m\\le4$, $n\\le5$.", head, rows))
    w("")
    stepname = {0: "$U^{(0)}$", 1: "$U^{(1)}$"}

    def dev(k):
        return R[k]["dev"][str(mk.DEVIANTS[k][0])]
    rows = [["step with deviants"] + [stepname[mk.DEVIANTS[k][0]] for k in ks],
            ["deviant pairs"] + [m(R[k]["dev"][str(mk.DEVIANTS[k][0])]["count"]) for k in ks],
            ["columns $m$"] + [m(rng(min(dev(k)["cols"]), max(dev(k)["cols"]))) for k in ks],
            ["rows $r$"] + [m(rng(dev(k)["intervals"][0][0], dev(k)["intervals"][-1][0])) for k in ks],
            ["$m_{\\mathrm{hi}}$, $U^{(1)}$ and $U^{(0)}$"] + [m(f"{R[k]['m_hi'][1]},{R[k]['m_hi'][0]}") for k in ks],
            ["$M_1$, $M_0$"] + [m(f"{R[k]['M'][1]},{R[k]['M'][0]}") for k in ks],
            ["rank of $\\Phi_1$, $\\Phi_0$"] + [m(f"{R[k]['rank'][1]},{R[k]['rank'][0]}") for k in ks]]
    w(table("cg-dk-dev", "", "Lemma~\\ref{lem:dk-B}: the deviants, and the column bounds $M_i$.",
            head, rows))
    w("")
    rows = []
    for k in ks:
        step = mk.DEVIANTS[k][0]
        ivs = R[k]["dev"][str(step)]["intervals"]
        groups = []
        for r, a, b in ivs:
            if groups and (groups[-1][2], groups[-1][3]) == (a, b) and groups[-1][1] == r - 1:
                groups[-1][1] = r
            else:
                groups.append([r, r, a, b])
        for gi, (r0, r1, a, b) in enumerate(groups):
            lab = f"$d_{{{k}}}$, {stepname[step]}" if gi == 0 else ""
            rr = m(r0) if r0 == r1 else m(f"{r0},\\dots,{r1}")
            rows.append([lab, rr, m(f"{a},\\dots,{b}"), m((r1 - r0 + 1) * (b - a + 1))])
    w(table("cg-dk-devlist", "", "Lemma~\\ref{lem:dk-B}: the deviant pairs $(m,r)$.",
            ["", "rows $r$", "columns $m$", "pairs"], rows,
            notes=["For each row $r$ the deviant columns form an interval."]))
    w("")
    forms = [("$d_{15}$", "$\\Phi_0$", mk.PHI[15][0][0]), ("", "$\\Phi_1$", mk.PHI[15][1][0]),
             ("$d_{19}$", "$\\Phi_0$", mk.PHI[19][0][0]), ("", "$\\Phi_1$", mk.PHI[19][1][0])]
    forms += [("$d_{25}$" if i == 1 else "", f"$\\Phi_1^{{({i})}}$", f)
              for i, f in enumerate(mk.PHI[25][1], 1)]
    top = max(max(f) for _, _, f in forms)
    head = [[""] + [a for a, _, _ in forms], ["$m$"] + [b for _, b, _ in forms]]
    rows = [[m(c)] + [m(f[c] % 5) if f.get(c, 0) % 5 else "" for _, _, f in forms]
            for c in range(1, top + 1)]
    w(table("cg-dk-forms", "", "The conditions $\\Phi_i$ modulo $5$, as in the test.", head, rows,
            notes=["Coefficient of $u(m)$, or of $t(m)$ for $\\Phi_0$; blank is $0$."]))
    w("")
    head = ["", "rows used"] + [f"$n={n}$" for n in range(1, 6)]
    rows = []
    for k in ks:
        for i in (1, 0):
            res = R[k]["DEF"][str(i)]
            rows.append([f"$d_{{{k}}}$, {stepname[i]}", m(len(R[k]["rows_used"][i]))] + [
                ("I, II" if all(x) else "\\textbf{[CHECK]}") for x in res])
    w(table("cg-dk-DEF", "", "Propositions~\\ref{prop:dk-D}--\\ref{prop:dk-F}: the row-span checks.",
            head, rows, notes=["Conditions (I) and (II) hold at each $n$; tables at $n$ and $n+5$ agree modulo $25$."]))
    return "\n".join(out) + "\n"


# =============================================================================


def render(data):
    V = {}
    proof_assumptions(data)
    values_mod5(data, V)
    values_mod7(data, V)
    values_dk(data, V)
    py = data["pytest"]
    V["pytest_count"] = str(sum(len(v) for v in py["results"].values()))
    if py["returncode"] != 0:
        FLAGS.append(f"pytest returned {py['returncode']}: {py['summary']}")
    tex = TEMPLATE.read_text()
    tex = "\n".join(ln for ln in tex.split("\n") if not ln.startswith("%%"))
    tex = "% Generated by article/make_congruences.py from congruences_template.tex;" \
          " do not edit by hand.\n" + tex.lstrip("\n")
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
    both = FILL.resolve(tex + "\n%%SPLIT%%\n" + supp)
    tex, supp = both.split("\n%%SPLIT%%\n")
    tex, n = mme.compress_displays(tex)
    return breakable_tt(tex), breakable_tt(supp), n


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--recompute", action="store_true", help="recompute everything")
    args = ap.parse_args()
    t0 = time.perf_counter()
    data = compute(args.recompute)
    tex, supp, n = render(data)
    OUT.write_text(tex)
    SUPP.write_text(supp)
    print(f"wrote {OUT.relative_to(ROOT)} and {SUPP.relative_to(ROOT)}")
    print(f"displays put on one line: {n}")
    print(f"pytest: {data['pytest']['summary']}")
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
