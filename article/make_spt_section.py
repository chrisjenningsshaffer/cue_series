"""Write the article's Section 4 (cusp orders of mu~ and the dissections of spt)
and its Appendix C.

Run from the repository root:

    .venv/bin/python article/make_spt_section.py              # from the cache
    .venv/bin/python article/make_spt_section.py --recompute  # recompute everything

The prose is in article/spt_template.tex. Every number, formula and table in it
is a placeholder <<name>>, filled here. Nothing is copied from MOCK_CUSP_ORDERS.md,
SPT_DISSECTIONS.md or spt_dissections/*.md: the values are recomputed from the
objects of the tests and of scripts/spt_mock/ (the same functions that carry out
the proofs). Where a write-up states a value, the recomputed value is compared
with it, and a mismatch is printed and marked [CHECK] in the LaTeX. A reference
<<T:file:test_name>> prints the test's name and asserts that the test passed when
this script ran the cited test files under pytest (with --runslow).

The recomputation runs as separate processes, in parallel. The l = 13 proof
patches dmock's canonical point, so it must not share a process with l = 5, 7.

* cusp:      the corrected bound for mu~ against q-expansions (the tests' series);
* modular:   the modular classes for l = 5, 7, with the cusp data of the valence bound;
* mod13:     the modular classes for l = 13 (verify13.verify), with the cusp orders;
* garvan:    Garvan's class 24k = 1 (mod l) for l = 5, 7, 13 (tests/test_spt_garvan.py),
             with the cusp data and the numerical checks of the congruences;
* mock5:     the mock classes for l = 5: reduction, cancellation identities, valence;
* mock7_*:   the same for l = 7, one process per class equation, and the set-up checks;
* mock13_*:  the same for l = 13 on Gamma_H(507), one process per class equation,
             and the Euler dissection, determinant, class equations and normal forms.

Results are cached in article/spt_data.json, keyed by the contents of the test
files, of scripts/spt_mock/ and of the library modules the proofs use. Display
widths are measured in TeX with make_modular_equations.measure (cache
article/spt_widths.json).
"""

from __future__ import annotations

import argparse
import ast
import cmath
import hashlib
import itertools
import json
import math
import random
import re
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SPT = ROOT / "scripts" / "spt_mock"
for _p in (SPT, ROOT / "tests", ROOT / "src", ROOT / "article"):
    sys.path.insert(0, str(_p))

ARTICLE = ROOT / "article"
TEMPLATE = ARTICLE / "spt_template.tex"
OUT = ARTICLE / "sections" / "spt.tex"
SUPP = ARTICLE / "sections" / "spt_tables.tex"
CACHE = ARTICLE / "spt_data.json"

VERSION = 1  # bump to invalidate the cache after changing a computation
TEST_FILES = {
    "cusp": "tests/test_mock_cusp_orders.py",
    "diss": "tests/test_spt_dissections.py",
    "mock": "tests/test_spt_mock_classes.py",
    "garvan": "tests/test_spt_garvan.py",
}
SLOW = ["tests/test_spt_mock_classes.py::test_l7_mock_classes",
        "tests/test_spt_mock_classes.py::test_l13_mock_classes"]
HASHED = [*TEST_FILES.values(),
          *sorted(str(p.relative_to(ROOT)) for p in SPT.glob("*.py")),
          *sorted(str(p.relative_to(ROOT)) for p in SPT.glob("*.json")),
          "scripts/spt_mock/identities7.txt",
          *(f"src/cue_series/{m}.py" for m in
            ("mock", "gamma1", "gammaH", "generalized_eta", "eta", "series", "products",
             "partitions"))]

L7_TS = (1, 2, 4)
L13_TS = (1, 3, 4, 9, 10, 12)
TASKS = ["cusp", "modular", "mod13", "garvan", "mock5", "mock7_setup",
         *(f"mock7_{t}" for t in L7_TS), "mock13_setup", *(f"mock13_{t}" for t in L13_TS)]

# Values stated in the write-ups, used only for comparison: a mismatch with the
# recomputed value is reported and marked [CHECK].
WRITEUP = {
    "cusp.grid_bad": 20,
    "cusp.example": ["1/6", "1/4"],
    "cusp.strict": "3/4",
    "mod.bounds": {"5,1": "17/5", "5,2": "16/5", "7,1": "7", "7,3": "47/7", "7,4": "53/7"},
    "mock5.bounds": {"0": "2525", "3": "2520"},
    "mock5.through": {"0": 2527, "3": 2523},
    "mock5.gens": 14054, "mock5.cusps": 224, "mock5.terms": 28,
    "mock7.bounds": {"1": "12201", "2": "12194", "4": "12201"},
    "mock7.through": {"1": 12216, "2": 12210, "4": 12212},
    "mock7.gens": 54636, "mock7.cusps": 480, "mock7.terms": 45,
    "mock57.identities": 20,
    "mock57.idbounds": [1, 4],
    "mock5.poles": {"0": "1327", "3": "1323"},
    "mock7.poles": {"1": "7512", "2": "7506", "4": "7508"},
    "mod13.N": {"2": 1664, "3": 1664, "5": 21632, "7": 832, "9": 1664, "10": 1664},
    "mod13.K": {"2": 9, "3": 9, "5": 9, "7": 8, "9": 9, "10": 9},
    "mod13.terms": [133, 137],
    "mod13.maxc": 653,
    "mock13.bounds": {"1": "7476", "3": "7166", "4": "7466", "9": "7055", "10": "7485",
                      "12": "7383"},
    "mock13.terms": {"1": 772, "3": 767, "4": 770, "9": 634, "10": 770, "12": 778},
    "mock13.prec": {"1": 577, "3": 553, "4": 576, "9": 544, "10": 577, "12": 569},
    "mock13.gens": 16624, "mock13.cosets": 17472, "mock13.index": 8736, "mock13.cusps": 336,
    "mock13.identities": 72, "mock13.idbounds": [10, 14], "mock13.euler_bound": "14",
    "mock13.det": [2, -2],
    "mock13.s0": {"0": 0, "1": 1, "4": 2, "8": 1, "11": 1, "12": 1},
    "mock13.Pmax": 97,
    "mock13.distinct": [30, 33],
}
FLAGS: list[str] = []


def sha() -> str:
    h = hashlib.sha1(str(VERSION).encode())
    for f in HASHED:
        h.update(f.encode())
        h.update((ROOT / f).read_bytes())
    return h.hexdigest()


def fs(x) -> str:
    return str(F(x))


# =============================================================================
# Task: the cusp orders of mu~
# =============================================================================


def task_cusp() -> dict:
    import test_mock_cusp_orders as tm

    D = {}
    rng = random.Random(3)  # as in test_k_on_reduced_grid
    grid = [F(i, 12) for i in range(12)]
    rows, bad = 0, []
    for u in grid:
        for w in grid:
            L = tm.leading(u, w, 12, rng)
            assert L == tm.k_fixed(u, w), (u, w)
            rows += 1
            if L < tm.k_paper(u, w):
                bad.append([fs(u), fs(w), fs(L), fs(tm.k_paper(u, w))])
                assert abs(u - w) > F(1, 2)
    D["grid_n"], D["grid_bad"] = rows, bad
    D["grid_big"] = sum(1 for u in grid for w in grid if abs(u - w) > F(1, 2))
    D["grid_half"] = sum(1 for u in grid for w in grid if abs(u - w) == F(1, 2))
    u, w = F(1, 12), F(2, 3)
    D["example"] = [fs(tm.k_fixed(u, w)), fs(tm.k_paper(u, w))]
    # unreduced u, w, as in test_nu_tilde_unreduced
    saved, tm.T = tm.T, F(10)
    try:
        rng = random.Random(7)
        vals = [F(i, 8) for i in range(-12, 16)]
        sample = rng.sample([(u, w) for u in vals for w in vals], 60)
        out = []
        for u, w in sample:
            L = tm.leading(u, w, 8, rng)
            assert L == tm.nu_tilde(u, w), (u, w)
            out.append([fs(u), fs(w), fs(L), fs(tm.nu_tilde_printed(u, w))])
        D["unreduced"] = out
    finally:
        tm.T = saved
    D["unreduced_T"] = 10
    D["T"] = int(tm.T)
    # the closed form, on the grid of test_closed_form_matches_definition
    n = 0
    for u in [F(i, 8) for i in range(-12, 16)]:
        for w in [F(i, 8) for i in range(-12, 16)]:
            Dd, a = math.floor(u) - math.floor(w), tm.frac(u) - tm.frac(w)
            assert tm.nu_tilde(u, w) == F(Dd * Dd, 2) + Dd * a + tm.k_fixed(tm.frac(u), tm.frac(w))
            n += 1
    D["closed_n"] = n
    # strictness on u + w = 1, v + x = 1/2, and the same (u, w) with v + x = 0.4
    D["strict"] = [fs(tm.lead(tm.hol_part(F(5, 8), 0.3, F(3, 8), 0.2, 8))),
                   fs(tm.k_fixed(F(5, 8), F(3, 8)))]
    D["strict_generic"] = fs(tm.lead(tm.hol_part(F(5, 8), 0.3, F(3, 8), 0.1, 8)))
    # the shift law, as in test_shift_law_needs_R_term
    shift = []
    for u, w in [(F(9, 10), F(1, 10)), (F(7, 10), F(1, 10)), (F(5, 6), F(1, 6))]:
        v, x = 0.3141, 0.2718
        fac = -cmath.exp(2j * math.pi * (v - x))

        def mismatch(with_R, u=u, w=w, v=v, x=x, fac=fac):
            lhs = tm.hol_part(u, v, w, x, 10, with_R)
            rhs = {e + (u - 1 - w) + F(1, 2): fac * c
                   for e, c in tm.hol_part(u - 1, v, w, x, 10, with_R).items()}
            keys = [e for e in set(lhs) | set(rhs) if e < tm.T - 1]
            return max(abs(lhs.get(e, 0) - rhs.get(e, 0)) for e in keys)

        a, b = mismatch(True), mismatch(False)
        assert a < 1e-9 and b > 0.5
        shift.append([fs(u), fs(w), a, b])
    D["shift"] = shift
    return D


# =============================================================================
# Task: the modular classes for l = 5, 7
# =============================================================================


def task_modular() -> dict:
    import test_spt_dissections as td
    from cue_series import QSeries, gamma1_cusp_width, gamma1_cusps

    D = {}
    for (ell, k), terms in td.CASES.items():
        R = {}
        shift = F(24 * k - 1, 24 * ell)
        quotients = []
        for c, s, factors in terms:
            G, offset = td.to_geq(ell, c, s, factors)
            assert offset + shift == 0
            quotients.append(G)
        gens = td._generators(ell)
        for g in gens:
            chi = td.class_multiplier(ell, k, g)
            assert chi is not None
            assert all(td.geq_multiplier(G, g) == chi for G in quotients)
        R["gens"] = len(gens)
        E = quotients[0]
        bound, cusps = F(0), []
        for cusp in gamma1_cusps(ell):
            if cusp == math.inf:
                continue
            g_bound = F(-ell, 24) if F(cusp).denominator % ell else F(-1, 24 * ell)
            tmin = min(G.order_at_cusp(cusp) for G in quotients)
            low = min(g_bound, tmin) - E.order_at_cusp(cusp)
            wd = gamma1_cusp_width(cusp, ell)
            bound -= wd * low
            cusps.append([fs(cusp), wd, fs(g_bound), fs(tmin), fs(E.order_at_cusp(cusp)),
                          fs(-wd * low)])
        R["cusps"] = cusps
        R["bound"] = fs(bound)
        R["ordE"] = fs(E.order_at_cusp(math.inf))
        R["shift"] = fs(shift)
        n_max = math.floor(bound + E.order_at_cusp(math.inf) - shift) + 1
        n = n_max + 30
        a = td.a_list(ell * n + k + 1)
        lhs = QSeries([a[ell * m + k] for m in range(n)], 0, n)
        rhs = QSeries([], 0, n)
        for c, s, factors in terms:
            rhs = rhs + td.product_series(ell, s, factors, n) * c
        assert (lhs - rhs).is_zero()
        R["n_max"], R["checked"] = n_max, n
        R["terms"] = [[c, s, factors] for c, s, factors in terms]
        D[f"{ell},{k}"] = R
    D["gens5"] = len(td._generators(5))
    D["gens7"] = len(td._generators(7))
    D["cusps5"] = len(gamma1_cusps(5))
    D["cusps7"] = len(gamma1_cusps(7))
    return D


# =============================================================================
# Task: the modular classes for l = 13
# =============================================================================


def task_mod13() -> dict:
    import verify13
    from l13_search import g_lower

    from cue_series import GeneralizedEtaQuotient, gamma1_cusp_width, gamma1_cusps

    Ws = json.loads((SPT / "l13_W.json").read_text())
    Ij = json.loads((SPT / "l13_integral.json").read_text())
    D = {"classes": {}}
    cusps = gamma1_cusps(13)
    D["cusps"] = [fs(c) if c != math.inf else "inf" for c in cusps]
    D["widths"] = [gamma1_cusp_width(c, 13) for c in cusps]
    D["index"] = sum(D["widths"])
    from dmock import E_series, Mono
    e0 = []
    for r in range(1, 7):
        e = E_series(Mono(1, r), Mono(1, 13), 60) * 26
        assert all(F(e[n]).denominator == 1 for n in range(60))
        e0.append(int(e[0]))
    D["e_const"] = e0
    for k, (K, ex) in Ws.items():
        r = verify13.verify(int(k), K, ex, Ij[k])
        assert r["proved"], r
        exd = {key: e for key, e in ex.items() if e}
        W = GeneralizedEtaQuotient({tuple(map(int, key.split(","))): e for key, e in exd.items()})
        orders = [fs(W.order_at_cusp(cu) + g_lower(int(k), cu)) for cu in cusps]
        terms = Ij[k]["terms"]
        coeffs = [int(c) for c in terms.values()]
        assert {len(ast.literal_eval(m)) for m in terms} == {K}
        D["classes"][k] = dict(r, W=exd, orders=orders, N=int(Ij[k]["N"]), nterms=len(terms),
                               maxc=max(abs(c) for c in coeffs),
                               s0=int(F(24 * int(k) - 1, 312) + W.order_at_cusp(math.inf)))
    return D


# =============================================================================
# Task: Garvan's class 24k = 1 (mod l)
# =============================================================================


def task_garvan() -> dict:
    import test_spt_garvan as tg

    D = {"N": tg.N_CONGRUENCE, "m_cancel": tg.M_CANCEL, "n_square": tg.N_SQUARE, "l": {}}
    spt = tg.spt_list(tg.N_CONGRUENCE)
    for ell in sorted(tg.GARVAN):
        k, chi, coeffs = tg.GARVAN[ell]
        R = tg.prove(ell)
        assert tg.andrews_derivation(ell) and tg.square_derivation(ell, tg.N_SQUARE)
        s = (ell * ell - 1) // 24
        andrews = range(k, tg.N_CONGRUENCE, ell)
        assert all(spt[n] % ell == 0 for n in andrews)
        square = range(1, (tg.N_CONGRUENCE + s) // ell**2)
        assert all((spt[ell * ell * n - s] - chi * ell * spt[n]) % ell**2 == 0 for n in square)
        D["l"][str(ell)] = dict(
            k=k, chi=chi, coeffs=coeffs, e=tg.y_exponent(ell), s=s,
            index=R["index"], zeros=fs(R["zeros"]), bound=fs(R["bound"]),
            needed=R["needed"], compared=R["compared"], gens=R["gens"], kept=R["kept"],
            cusps=[[fs(r["cusp"]), r["width"], fs(r["proj"]), fs(r["dil"]), fs(r["eta"]),
                    fs(r["lhs"]), fs(r["rhs"]), fs(r["contribution"])] for r in R["cusps"]],
            andrews_n=len(andrews), square_n=len(square), square_last=square[-1])
    return D


# =============================================================================
# Shared: the cusp data of a weight-2 remainder on Gamma_1(6 l^2)
# =============================================================================


def remainder_details(ell, t, rem, N):
    from dmock import Mono, scale_theta
    from valence import valence_bound

    from cue_series import GeneralizedEtaQuotient, gamma1_cusp_width, gamma1_cusps

    Hs, kinds = [], []
    for tt, key in rem:
        c, off, H = (scale_theta(tt, ell) * Mono(1, t)).to_geq()
        assert off == 0
        Hs.append(H)
        kinds.append(key)
    T0 = next(H for H, key in zip(Hs, kinds) if key is None and H.weight == 2)
    one = GeneralizedEtaQuotient({})
    bound, _ = valence_bound(Hs + [one], T0, N)
    cusps = gamma1_cusps(N)
    index = sum(gamma1_cusp_width(cu, N) for cu in cusps)
    sturm = F(2 * index, 12)
    poles = F(0)
    for cu in cusps:
        if cu != math.inf:
            poles -= min(H.order_at_cusp(cu, N) for H in Hs + [one])
    ordT0 = T0.order_at_cusp(math.inf)
    # sum_s ord_s T0 = 2 index/12, so bound + ord_oo T0 = Sturm bound + poles
    assert bound + ordT0 == sturm + poles
    return dict(index=index, sturm=fs(sturm), poles=fs(poles), distinct=len(set(Hs)),
                eterms=sum(1 for k in kinds if k is not None),
                tterms=sum(1 for k in kinds if k is None),
                ekeys=sorted({str(k[1]) + "," + str(k[2]) for k in kinds if k is not None}))


NF_PREC = 200


def normal_form_check(ell, apps, P):
    """The normal form of the Appell part sum coeff * A_{b,c} equals its definition, to O(q^P)."""
    from appell import appell
    from dmock import appell_A, expand_normal, normalize

    from cue_series import QSeries

    direct = QSeries([], 0, P)
    red = []
    for cf, b, c in apps:
        direct = direct + (cf.series(P + 20) * appell(b, c, ell, P + 20)).truncate(P)
        red += [(cf * th_, kind, args) for th_, kind, args in appell_A(b, c, ell)]
    return (expand_normal(normalize(red), P) - direct).is_zero()


def mock_records(mock):
    """The cancellation identities: key -> [terms, holds, level, bound]."""
    out = {}
    for key, (n, r) in mock.items():
        if r is None:
            out[str(key)] = [0, True, None, None]
        else:
            out[str(key)] = [n, bool(r.holds), r.detail["level"], fs(r.detail["bound"])]
    return out


# =============================================================================
# Task: the mock classes for l = 5
# =============================================================================


def task_mock5() -> dict:
    import mp_reduce5 as r5
    from appell import appell
    from mp_prove import prove_remainder, reduce_identity
    from spt_common import a_list, sigma_series
    from valence import generators

    from cue_series import QSeries, gamma1_cusps
    from cue_series.products import etaq

    D = {}
    gens = generators(150)
    D["gens"], D["cusps"] = len(gens), len(gamma1_cusps(150))
    for k in (0, 3):
        app, thetas, t = r5.build(k)
        mock, rem = reduce_identity(5, thetas, app)
        res = prove_remainder(5, t, rem, -36, gens)
        assert res["proved"], res
        R = {key: (fs(v) if isinstance(v, F) else v) for key, v in res.items()}
        R.update(remainder_details(5, t, rem, 150))
        R["t"], R["mock"], R["appell"] = t, mock_records(mock), len(app)
        R["nf_ok"] = normal_form_check(5, app, NF_PREC)
        D[str(k)] = R
    # the formulas against a(n), the Euler dissection and the class equations
    P = 400
    a = a_list(5 * P + 10)
    sig = sigma_series(5 * P + 10)
    D["formula_ok"] = {}
    for k in (0, 3):
        lhs = QSeries([a[5 * n + k] for n in range(P)], 0, P)
        rhs = QSeries([], 0, P)
        for tt in r5.G[k]:
            rhs = rhs + tt.series(P)
        for b, c, lam in r5.APP[k]:
            rhs = rhs + (r5.E5.inverse() * r5.q * lam).series(P) * appell(b, c, 5, P + 10)
        D["formula_ok"][str(k)] = (lhs - rhs).truncate(P).is_zero()
    D["formula_checked"] = P
    e1 = etaq(1, prec=5 * P)
    a5 = r5.scale_theta(r5.R.inverse(), 5)
    E25 = r5.scale_theta(r5.E5, 5)
    s = (E25 * a5).series(5 * P) - (E25 * r5.q).series(5 * P) - (E25 * r5.q ** 2 / a5).series(5 * P)
    D["euler_ok"], D["euler_checked"] = (s - e1).is_zero(), 5 * P
    Gs = {k: QSeries([a[5 * n + k] for n in range(P)], 0, P) for k in range(5)}
    for t in (2, 3):
        lhs = r5.E5.series(P) * (r5.R.inverse().series(P) * Gs[t] - Gs[t - 1]
                                 - r5.R.series(P) * Gs[t - 2])
        rhs = QSeries([], 0, P)
        for cf, b, c in r5.D_t(t):
            rhs = rhs + cf.series(P) * appell(b, c, 5, P + 10) * 12
        rhs = rhs + QSeries([36 * sig[5 * n + t] for n in range(P)], 0, P)
        D[f"classeq_{t}"] = (lhs - rhs).truncate(P).is_zero()
    D["APP"] = {str(k): [list(x) for x in v] for k, v in r5.APP.items()}
    # the product part, as c q^s Pi3 R^j (Pi3 = J5^10/J1^7, R = <1>/<2>)
    D["G"] = {}
    for k in (0, 3):
        out = []
        for tt in r5.G[k]:
            j = tt.E[1] + 7
            assert tt.M == 5 and list(tt.E) == [3, -7 + j, -7 - j, -7 - j, -7 + j]
            out.append([int(tt.c), int(tt.e), j])
        D["G"][str(k)] = out
    return D


# =============================================================================
# Tasks: the mock classes for l = 7
# =============================================================================


def task_mock7(t) -> dict:
    import mp_setup7 as s7
    from mp_prove import prove_remainder, reduce_identity
    from valence import generators

    gens = generators(294)
    thetas, apps = [], []
    for cf, k in s7.equation(t):
        ths, aps = s7.ID[k]
        thetas += [cf * th for th in ths]
        apps += [(cf * a_, b, c) for a_, b, c in aps]
    apps += [(cf * (-12), b, c) for cf, b, c in s7.D_t(t)]
    mock, rem = reduce_identity(7, thetas, apps)
    res = prove_remainder(7, t, rem, -36, gens)
    assert res["proved"], res
    R = {key: (fs(v) if isinstance(v, F) else v) for key, v in res.items()}
    R.update(remainder_details(7, t, rem, 294))
    R["mock"], R["appell"] = mock_records(mock), len(apps)
    R["nf_ok"] = normal_form_check(7, apps, NF_PREC)
    R["classes"] = [k for _, k in s7.equation(t)]
    R["gens"] = len(gens)
    return R


def task_mock7_setup() -> dict:
    import mp_setup7 as s7
    from appell import appell
    from spt_common import a_list, sigma_series

    import test_spt_dissections as td
    from cue_series import QSeries, gamma1_cusps
    from cue_series.products import etaq

    D = {}
    P = 400
    a = a_list(7 * P + 10)
    sig = sigma_series(7 * P + 10)
    e1 = etaq(1, prec=7 * P)
    s = QSeries([], 0, 7 * P)
    for sh, e in s7.ES.items():
        s = s + (s7.scale_theta(e, 7) * s7.Mono(1, sh)).series(7 * P)
    D["euler_ok"], D["euler_checked"] = (s - e1).is_zero(), 7 * P
    Gs = {k: QSeries([a[7 * n + k] for n in range(P)], 0, P) for k in range(7)}
    D["formula_ok"] = {}
    for k in (0, 2, 6):
        ths, apps = s7.ID[k]
        rhs = QSeries([], 0, P)
        for th in ths:
            rhs = rhs + th.series(P)
        for cf, b, c in apps:
            rhs = rhs + cf.series(P + 5) * appell(b, c, 7, P + 10)
        D["formula_ok"][str(k)] = (Gs[k] - rhs).truncate(P).is_zero()
    D["formula_checked"] = P
    # identities7.txt has the tests' formulas for the modular classes
    D["matches_tests"] = {}
    for k in (1, 3, 4):
        ths, apps = s7.ID[k]
        assert not apps
        x = QSeries([], 0, P)
        for th in ths:
            x = x + th.series(P)
        y = QSeries([], 0, P)
        for c, sh, factors in td.L7[k]:
            y = y + td.product_series(7, sh, factors, P) * c
        D["matches_tests"][str(k)] = (x - y).is_zero() and len(ths) == len(td.L7[k])
    for t in L7_TS:
        lhs = QSeries([], 0, P)
        for cf, k in s7.equation(t):
            lhs = lhs + cf.series(P) * Gs[k]
        rhs = QSeries([36 * sig[7 * n + t] for n in range(P)], 0, P)
        for cf, b, c in s7.D_t(t):
            rhs = rhs + cf.series(P) * appell(b, c, 7, P + 10) * 12
        D[f"classeq_{t}"] = (lhs - rhs).truncate(P).is_zero()
    # the 3x3 system in the mock classes 0, 2, 6 and its determinant
    M, Mtex = [], []
    for t in L7_TS:
        row = {(t - s) % 7: (cf, s) for (cf, _), s in zip(s7.equation(t), s7.ES)}
        for (cf, k), s in zip(s7.equation(t), s7.ES):
            assert k == (t - s) % 7
        M.append([row[k][0] if k in row else None for k in (0, 2, 6)])
        Mtex.append([[row[k][1], int(row[k][1] + k >= 7)] if k in row else None
                     for k in (0, 2, 6)])
    D["matrix"] = Mtex
    prec = 80
    det = QSeries([], 0, prec)
    for perm in itertools.permutations(range(3)):
        sgn = (-1) ** sum(1 for i in range(3) for j in range(i + 1, 3) if perm[i] > perm[j])
        cs = [M[i][perm[i]] for i in range(3)]
        if any(c is None for c in cs):
            continue
        det = det + (cs[0] * cs[1] * cs[2]).series(prec) * sgn
    D["det_ok"] = (det - (s7.E7 ** 3 * s7.Mono(1, 1) * (-2)).series(prec)).is_zero()
    D["det_checked"] = prec
    D["gamma1_294_cusps"] = len(gamma1_cusps(294))
    D["ES"] = {str(sh): [int(e.c), int(e.e), e.M, list(e.E)] for sh, e in s7.ES.items()}
    D["text"] = (SPT / "identities7.txt").read_text()
    return D


# =============================================================================
# Tasks: the mock classes for l = 13
# =============================================================================


def task_mock13(t) -> dict:
    import l13m_prove as p

    gens, ncos = p.gammaH_generators()
    CT = p.class_terms()
    r = p.prove_equation(t, CT, gens)
    assert r["proved"], r
    mock = {}
    for key, (n, holds, reason) in r["mock_coefficients"].items():
        m = re.search(r"Gamma_1\((\d+)\), bound (\S+)", reason)
        mock[key] = [n, holds, int(m.group(1)) if m else None, m.group(2) if m else None]
    r["mock_coefficients"] = mock
    r["gens"], r["cosets"] = len(gens), ncos
    r["classes"] = [k for _, k in p.equation(t)]
    return r


def task_mock13_setup() -> dict:
    import l13m_prove as p
    from appell import appell
    from dmock import E_series, Mono, appell_A, expand_normal, normalize
    from l13m_keys import MOCK
    from spt_common import sigma_series

    from cue_series import GeneralizedEtaQuotient, QSeries
    from cue_series.gammaH import gammaH_cusps, gammaH_index
    from test_spt_dissections import a_list

    D = {}
    D["euler"] = {}
    for s, (holds, reason) in p.prove_euler_dissection().items():
        m = re.search(r"Gamma_1\((\d+)\), bound (\S+)", reason)
        D["euler"][str(s)] = [bool(holds), int(m.group(1)) if m else None,
                              m.group(2) if m else reason]
    det = p.determinant_check()
    D["det"] = [int(det.valuation), int(det[det.valuation])]
    gens, ncos = p.gammaH_generators()
    D["gens"], D["cosets"] = len(gens), ncos
    D["index"] = gammaH_index(p.LEVEL, p.HGEN)
    D["cusps"] = len(gammaH_cusps(p.LEVEL, p.HGEN))
    D["ES"] = {str(sh): [int(e.c), int(e.e), e.M, list(e.E)] for sh, e in p.ES.items()}
    D["matrix"] = []
    for t in p.TS:
        row = {(t - s) % 13: [s, int(s + (t - s) % 13 >= 13)] for s in p.S_SET}
        D["matrix"].append([row.get(k) for k in p.MOCK_K])
    # which classes each equation involves
    D["involves"] = {str(t): sorted((t - s) % 13 for s in p.S_SET) for t in range(13)}
    # class equations and the normal forms (as in l13m_checks.py)
    P = 150
    P2 = 600
    a = a_list(13 * P2 + 13)
    sig = sigma_series(13 * P + 20)
    G = {k: QSeries([a[13 * n + k] for n in range(P)], 0, P) for k in range(13)}
    CT = p.class_terms()
    D["classeq"] = {}
    for t in p.TS:
        lhs = QSeries([], 0, P)
        for cf, k in p.equation(t):
            lhs = lhs + cf.series(P) * G[k]
        rhs = QSeries([36 * sig[13 * n + t] for n in range(P)], 0, P)
        for th, (b, c) in p.D_t(t):
            rhs = rhs + th.series(P) * appell(b, c, 13, P + 10) * 12
        eq_ok = (lhs - rhs).truncate(P).is_zero()
        apps = []
        for coeff, k in p.equation(t):
            apps += [(coeff * th, d) for th, kind, d in CT[k][1] if kind == "A"]
        apps += [(th * (-12), bc) for th, bc in p.D_t(t)]
        direct = QSeries([], 0, P)
        red = []
        for cf, (b, c) in apps:
            direct = direct + (cf.series(P + 20) * appell(b, c, 13, P + 20)).truncate(P)
            red += [(cf * th_, kind, args) for th_, kind, args in appell_A(b, c, 13)]
        nf_ok = (expand_normal(normalize(red), P) - direct).is_zero()
        D["classeq"][str(t)] = [eq_ok, nf_ok]
    D["classeq_P"] = P
    # the six formulas as stated (integral P_k / N) against a(13n + k), and the
    # integral P_k against the rational form that the proof uses
    Cj = json.loads((SPT / "l13m_candidates.json").read_text())
    Ij = json.loads((SPT / "l13m_integral.json").read_text())
    e = [E_series(Mono(1, r), Mono(1, 13), P2 + 5) * 26 for r in range(1, 7)]
    cache = {(): QSeries([1], 0, P2 + 5)}

    def mono(m):
        if m not in cache:
            cache[m] = (mono(m[:-1]) * e[m[-1] - 1]).truncate(P2 + 5)
        return cache[m]

    D["classes"] = {}
    for k in p.MOCK_K:
        d, I = Cj[str(k)], Ij[str(k)]
        ex = {tuple(map(int, key.split(","))): v for key, v in d["W"].items() if v}
        W = GeneralizedEtaQuotient(ex)
        s0 = F(24 * k - 1, 24 * 13) + W.order_at_cusp(math.inf)
        assert s0.denominator == 1
        s0 = int(s0)
        N, K = int(I["N"]), d["K"]
        Pr = 7 * K + 21
        rat = QSeries([], 0, Pr)
        for m, c in d["coeffs"].items():
            rat = rat + mono(tuple(sorted(ast.literal_eval(m)))).truncate(Pr) * F(c)
        integ = QSeries([], 0, P2)
        for m, c in I["terms"].items():
            integ = integ + mono(tuple(sorted(ast.literal_eval(m)))).truncate(P2) * int(c)
        same = (integ.truncate(Pr) - rat * N).is_zero()
        Wt = p.wprod_theta(ex)
        modp = (integ * Wt.inverse().series(P2)).truncate(P2) * F(1, N)
        modp = QSeries(modp.coefficients(0, P2), -s0, P2 - s0)
        rhs = modp
        for lam, s, (b, c) in zip(d["lams"], d["shifts"], d["apps"]):
            rhs = rhs + (p.E13.inverse() * Mono(1, s)).series(P2) * appell(b, c, 13, P2 + 20) * F(lam)
        Pc = P2 - 20
        lhs = QSeries([a[13 * n + k] for n in range(Pc)], 0, Pc)
        ok = (lhs - rhs).truncate(Pc).is_zero()
        for j in range(min(0, int(rhs.valuation)), 0):
            ok = ok and rhs[j] == 0
        D["classes"][str(k)] = dict(
            K=K, W={key: v for key, v in d["W"].items() if v}, s0=s0, N=N,
            apps=d["apps"], shifts=d["shifts"], lams=[str(x) for x in d["lams"]],
            c0=MOCK[k], nterms=len(I["terms"]),
            maxc=max(abs(int(c)) for c in I["terms"].values()),
            ratterms=len(d["coeffs"]), same=same, same_through=Pr - 1, formula_ok=ok,
            formula_checked=Pc)
    D["mock_c0"] = {str(k): c for k, c in MOCK.items()}
    return D


# =============================================================================
# Running the tasks and the tests
# =============================================================================


def run_task(name: str) -> dict:
    simple = {"cusp": task_cusp, "modular": task_modular, "mod13": task_mod13,
              "garvan": task_garvan,
              "mock5": task_mock5, "mock7_setup": task_mock7_setup,
              "mock13_setup": task_mock13_setup}
    if name in simple:
        return simple[name]()
    base, t = name.rsplit("_", 1)
    return {"mock7": task_mock7, "mock13": task_mock13}[base](int(t))


def start_task(name):
    out = tempfile.NamedTemporaryFile(suffix=".json", delete=False).name
    cmd = [sys.executable, str(Path(__file__).resolve()), "--task", name, "--json", out]
    log = open(out + ".log", "w")
    proc = subprocess.Popen(cmd, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, text=True)
    return proc, out, log


def start_pytest(args, tag):
    xml = tempfile.NamedTemporaryFile(suffix=f"-{tag}.xml", delete=False).name
    cmd = [sys.executable, "-m", "pytest", "-q", "--runslow", "-p", "no:cacheprovider",
           f"--junitxml={xml}", *args]
    log = open(xml + ".log", "w")
    proc = subprocess.Popen(cmd, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, text=True)
    return proc, xml, log


def finish_pytest(runs) -> dict:
    results = {key: {} for key in TEST_FILES}
    total, codes, wall, times = 0.0, [], {}, {}
    for tag, (proc, xml, log, t0) in runs.items():
        proc.wait()
        log.close()
        wall[tag] = round(time.perf_counter() - t0, 1)
        codes.append(proc.returncode)
        for case in ET.parse(xml).getroot().iter("testcase"):
            module = case.get("classname").split(".")[-1]
            key = next(k for k, f in TEST_FILES.items() if Path(f).stem == module)
            bad = [c.tag for c in case if c.tag in ("failure", "error", "skipped")]
            results[key][case.get("name")] = bad[0] if bad else "passed"
            times[case.get("name")] = round(float(case.get("time")), 1)
            total += float(case.get("time"))
        Path(xml).unlink()
        Path(xml + ".log").unlink()
    n = sum(len(v) for v in results.values())
    passed = sum(1 for v in results.values() for s in v.values() if s == "passed")
    return {"results": results, "count": n, "passed": passed, "time": round(total, 1),
            "times": times, "wall": wall, "returncodes": codes}


def compute(recompute: bool, jobs: int) -> dict:
    key = sha()
    if CACHE.exists() and not recompute:
        data = json.loads(CACHE.read_text())
        if data.get("key") == key:
            return data
    t0 = time.perf_counter()
    runs = {}
    for i, node in enumerate(SLOW):
        runs[f"slow{i}"] = (*start_pytest([node], f"slow{i}"), time.perf_counter())
    rest = [*TEST_FILES.values(), *(f"--deselect={n}" for n in SLOW)]
    runs["rest"] = (*start_pytest(rest, "rest"), time.perf_counter())
    data = {"key": key, "times": {}}
    # the longest tasks first
    order = sorted(TASKS, key=lambda n: (n.startswith("mock7_s") or not n.startswith("mock7"),
                                         not n.startswith("mock13_"), n))
    pending, running = list(order), {}
    slots = max(1, jobs - len(runs))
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
        time.sleep(0.5)
    data["pytest"] = finish_pytest(runs)
    print(f"  pytest: {data['pytest']['passed']}/{data['pytest']['count']} passed, "
          f"wall {data['pytest']['wall']}", flush=True)
    data["times"]["total"] = round(time.perf_counter() - t0, 1)
    CACHE.write_text(json.dumps(data, indent=1, default=str) + "\n")
    return data


# =============================================================================
# LaTeX helpers
# =============================================================================

import make_congruences as mc  # noqa: E402
import make_modular_equations as mme  # noqa: E402

mme.WIDTHS = ARTICLE / "spt_widths.json"  # keep the other sections' caches apart
FILL = mc.Filler()
m = mc.m
join_terms = mc.join_terms


def frac_tex(x, display=False) -> str:
    x = F(x)
    if x.denominator == 1:
        return str(x.numerator)
    sign = "-" if x < 0 else ""
    a, b = abs(x.numerator), x.denominator
    return f"{sign}\\frac{{{a}}}{{{b}}}" if display else f"{sign}{a}/{b}"


def chk(key, computed, sub=None):
    """'' if the write-up's value agrees with the computed one, else a [CHECK]."""
    want = WRITEUP.get(key)
    if sub is not None and want is not None:
        want = want.get(sub)
    if want is None or want == computed:
        return ""
    FLAGS.append(f"{key}{'' if sub is None else '[' + str(sub) + ']'}: write-up {want!r}, "
                 f"computed {computed!r}")
    return " \\textbf{[CHECK]}"


def checked(ok, what):
    """'' if a recomputed check passed, else a [CHECK]."""
    if ok:
        return ""
    FLAGS.append(f"check failed: {what}")
    return " \\textbf{[CHECK]}"


def qpow(e) -> str:
    e = int(e)
    return "" if e == 0 else ("q" if e == 1 else f"q^{{{e}}}")


def pw(base, e) -> str:
    return base if e == 1 else f"{base}^{{{e}}}"


def frac_of(num, den) -> str:
    n = "".join(num) or "1"
    return f"\\frac{{{n}}}{{{''.join(den)}}}" if den else ("" if n == "1" else n)


def product_term(c, s, J, br):
    """(sign, body) of c q^s prod J_d^J[d] prod <r>^br[r]."""
    num, den = [], []
    for d in sorted(J, reverse=True):
        if J[d] > 0:
            num.append(pw(f"J_{{{d}}}" if d > 9 else f"J_{d}", J[d]))
        elif J[d] < 0:
            den.append(pw(f"J_{{{d}}}" if d > 9 else f"J_{d}", -J[d]))
    for r in sorted(br):
        if br[r] > 0:
            num.append(pw(f"\\langle{r}\\rangle", br[r]))
        elif br[r] < 0:
            den.append(pw(f"\\langle{r}\\rangle", -br[r]))
    body = frac_of(num, den)
    lead = str(abs(c)) if abs(c) != 1 or not (body or s) else ""
    return ("-" if c < 0 else "+", lead + qpow(s) + body)


def theta_tex(c, e, M, E):
    """c q^e J_M^E[0] prod_r <r>_M^E[r] (E symmetric) as a signed formula."""
    assert all(E[r] == E[M - r] for r in range(1, M))
    J = {M: E[0]}
    br = {r: E[r] for r in range(1, (M + 1) // 2) if E[r]}
    sign, body = product_term(c, e, J, br)
    return ("-" if sign == "-" else "") + body


def factors_term(c, s, factors):
    """A term of the tests' CASES: names eta1, eta7, g1, ..."""
    J, br = {}, {}
    for name, e in factors.items():
        if name.startswith("eta"):
            J[int(name[3:])] = J.get(int(name[3:]), 0) + e
        else:
            br[int(name[1:])] = br.get(int(name[1:]), 0) + e
    return product_term(c, s, J, br)


def r_series(coeffs, br="\\bigl", var="R"):
    """sum c q^s R^j inside a bracket; coeffs = [(c, s, j)]."""
    terms = []
    for c, s, j in coeffs:
        r = "" if j == 0 else (var if j == 1 else f"{var}^{{{j}}}")
        mono = qpow(s) + r
        terms.append(("-" if c < 0 else "+", (str(abs(c)) if abs(c) != 1 or not mono else "") + mono))
    return join_terms(terms)


def appell_sum(items, ell):
    """[(lam, s, b, c)] -> 'lam q^s A_{b,c} + ...'."""
    terms = []
    for lam, s, b, c in items:
        lam = F(lam)
        terms.append(("-" if lam < 0 else "+",
                      (str(abs(lam)) if abs(lam) != 1 else "") + qpow(s) + f"A_{{{b},{c}}}"))
    return join_terms(terms)


def parse_identities7(text):
    """{k: (appell [(lam, s, b, c)], products [(c, s, J, br)])} from identities7.txt."""
    out, k = {}, None
    for line in text.splitlines():
        mt = re.match(r"sum_n a\(7n\+(\d)\) q\^n =", line)
        if mt:
            k = int(mt.group(1))
            out[k] = ([], [])
            continue
        line = line.strip()
        mt = re.match(r"\+ (-?\d+) \* (.*)$", line)
        if not mt:
            continue
        c, rest = int(mt.group(1)), mt.group(2)
        ma = re.match(r"q\^(-?\d+) A_\{7,(-?\d+)\}\(q\)/\(q\^7;q\^7\)", rest)
        if ma:
            out[k][0].append((c, int(ma.group(1)), 7, int(ma.group(2))))
            continue
        if "A(q^7)" in rest:
            out[k][0].append(("garvan", c, rest))
            continue
        mq = re.match(r"(q\^(-?\d+) )?(.*)$", rest)
        s = int(mq.group(2)) if mq.group(2) else 0
        J, br = {}, {}
        for name, e in re.findall(r"\(([^)]*)\)\^(-?\d+)", mq.group(3)):
            if name == "q^7;q^7":
                J[7] = J.get(7, 0) + int(e)
            elif name == "q;q":
                J[1] = J.get(1, 0) + int(e)
            else:
                r = int(re.match(r"q\^(\d)", name).group(1))
                br[r] = br.get(r, 0) + int(e)
        out[k][1].append((c, s, J, br))
    return out


def eta_geq_tex(ex, slash=False):
    """W = eta(tau)^A eta(13 tau)^B prod eta_{13,g}^{r_g}, keys 'd,g'."""
    num, den = [], []
    for key in sorted(ex, key=lambda s: tuple(map(int, s.split(",")))):
        d, g = map(int, key.split(","))
        e = ex[key]
        base = (("\\eta(\\tau)" if d == 1 else f"\\eta({d}\\tau)") if g == 0
                else f"\\eta_{{{d},{g}}}")
        (num if e > 0 else den).append(pw(base, abs(e)))
    if slash and den:
        d = "".join(den)
        return ("".join(num) or "1") + "/" + (f"({d})" if len(den) > 1 else d)
    return frac_of(num, den)


def plain_W_tex(ex):
    """W / q^ord: J_1^A J_13^B prod <g>_13^{r_g}."""
    J, br = {}, {}
    for key, e in ex.items():
        d, g = map(int, key.split(","))
        if g == 0:
            J[d] = J.get(d, 0) + e
        else:
            br[g] = br.get(g, 0) + e
    return product_term(1, 0, J, br)[1]


def cusp_cell(c):
    return "$\\infty$" if c in ("inf", "oo") else m(c)


def ranges(xs):
    lo, hi = min(xs), max(xs)
    return (str(lo), str(hi)) if lo != hi else (str(lo), str(lo))


def table(*a, keep=False, **k):
    """make_congruences.table; with keep, a small table is not broken across pages."""
    tex = mc.table(*a, **k)
    if not keep:
        return tex
    lines = tex.split("\n")
    i, j = lines.index("\\endlastfoot"), lines.index("\\bottomrule")
    for n in range(i + 1, j - 1):
        if lines[n].endswith(" \\\\"):
            lines[n] += "*"
    return "\n".join(lines)


def as_side_blocks(blocks):
    """(header, rows) blocks with a header label 'title: label' -> side_by_side blocks."""
    out = []
    for hdr, rs in blocks:
        title, lab = hdr[0].rsplit(": ", 1)
        out.append((title, lab, hdr[1:], [(r[0].replace("\\quad ", ""), r[1:]) for r in rs]))
    return out


def side_by_side(label, caption, short, blocks, per_band, notes=()):
    """Blocks with the same row labels, set side by side in bands of per_band
    blocks: one column of row labels, and each block's title over its columns.

    A block is (title, first_row_label, first_row_cells, rows), rows being
    (label, cells) pairs with the same labels in every block."""
    mc.CAPTIONS[0] += 1
    cap = caption if mc.CAPTIONS[0] <= mc.FULL_CAPTIONS else short
    k = max(len(b[2]) for b in blocks)
    labels = [b[1] for b in blocks[:1]] + [lab for lab, _ in blocks[0][3]]
    for b in blocks:
        assert [b[1]] + [lab for lab, _ in b[3]] == labels, "row labels differ"
    spec = "@{}l" + ("@{\\qquad}" + "r" * k) * per_band + "@{}"
    ncol = 1 + k * per_band
    out = ["{\\footnotesize\\setlength{\\tabcolsep}{2.5pt}",
           f"\\begin{{longtable}}{{{spec}}}",
           f"\\caption{{{cap}}}",
           f"\\label{{tab:{label}}}\\\\",
           "\\toprule", "\\endfirsthead",
           f"\\multicolumn{{{ncol}}}{{@{{}}l}}{{\\emph{{Table~\\ref{{tab:{label}}}, continued}}}} \\\\",
           "\\toprule", "\\endhead",
           f"\\multicolumn{{{ncol}}}{{r@{{}}}}{{\\emph{{continued on the next page}}}} \\\\",
           "\\endfoot", "\\endlastfoot"]

    def pad(cells):
        return list(cells) + [""] * (k - len(cells))

    for bi in range(0, len(blocks), per_band):
        band = blocks[bi:bi + per_band]
        if bi:
            out.append("\\midrule")
        titles = [""] + [f"\\multicolumn{{{k}}}{{c}}{{{b[0]}}}" for b in band]
        titles += [f"\\multicolumn{{{k}}}{{c}}{{}}"] * (per_band - len(band))
        out.append(" & ".join(titles) + " \\\\*")
        rules = " ".join(f"\\cmidrule(lr){{{2 + j * k}-{1 + (j + 1) * k}}}" for j in range(len(band)))
        out.append(rules)
        first = [labels[0]] + [c for b in band for c in pad(b[2])]
        first += [""] * (k * (per_band - len(band)))
        out.append(" & ".join(first) + " \\\\*")
        out.append(" ".join(f"\\cmidrule(lr){{{2 + j * k}-{1 + (j + 1) * k}}}" for j in range(len(band))))
        for ri, lab in enumerate(labels[1:]):
            row = [lab] + [c for b in band for c in pad(b[3][ri][1])]
            row += [""] * (k * (per_band - len(band)))
            out.append(" & ".join(row) + " \\\\")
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


def check_test_refs(tex, results):
    """Replace <<T:file:name>> by the test's name; check that it passed."""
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


def residues(ell):
    sq = {x * x % ell for x in range(1, ell)}
    out = {"modular": [], "mock": [], "special": []}
    for k in range(ell):
        r = (1 - 24 * k) % ell
        out["special" if r == 0 else ("mock" if r in sq else "modular")].append(k)
    return out


# =============================================================================
# The values
# =============================================================================


def values_cusp(data, V):
    d = data["cusp"]
    # the numerical evidence is no longer printed, but it is still checked
    assert not chk("cusp.grid_bad", len(d["grid_bad"]))
    bad = {(u, w) for u, w, _, _ in d["grid_bad"]}
    grid = [F(i, 12) for i in range(12)]
    agree = [(u, w) for u in grid for w in grid if abs(u - w) > F(1, 2) and (fs(u), fs(w)) not in bad]
    assert all(u == 0 or w == 0 for u, w in agree) and len(agree) == d["grid_big"] - len(bad)
    assert not chk("cusp.strict", d["strict"][0])
    V["cusp.ex_true"] = m(frac_tex(d["example"][0], True))
    V["cusp.ex_printed"] = m(frac_tex(d["example"][1], True)) + chk("cusp.example", d["example"])


def values_which(V):
    parts = {"modular": [], "mock": [], "special": []}
    for ell in (5, 7, 13):
        cl = residues(ell)
        for key in parts:
            ks = ", ".join(map(str, cl[key]))
            parts[key].append(f"$k\\in\\{{{ks}\\}}$ for $\\ell={ell}$" if len(cl[key]) > 1
                              else f"$k={ks}$ for $\\ell={ell}$")
    for key in parts:
        V[f"which.{key}"] = mc.listing(parts[key])
    return residues


def values_mod(data, V):
    d = data["modular"]
    # l = 5
    l5 = []
    for k in (1, 2):
        terms = d[f"5,{k}"]["terms"]
        coeffs = []
        for c, s, factors in terms:
            j = factors["g1"]
            assert factors == {"eta5": 10, "eta1": -7, "g1": j, "g2": -j}
            coeffs.append((c, s, j))
        body = "\\frac{J_5^{10}}{J_1^7}\\bigl(" + r_series(coeffs) + "\\bigr)"
        l5.append(FILL.add(f"\\sum_{{n\\ge0}}a(5n+{k})q^n", [("+", body)], end=","))
    V["mod.l5"] = "\n".join(l5)
    l7 = []
    for i, k in enumerate((1, 3, 4)):
        terms = [factors_term(c, s, f) for c, s, f in d[f"7,{k}"]["terms"]]
        l7.append(FILL.add(f"\\sum_{{n\\ge0}}a(7n+{k})q^n", terms,
                           end="." if i == 2 else ","))
    V["mod.l7"] = "\n".join(l7)
    V["mod.gens5"] = m(d["gens5"])
    V["mod.gens7"] = m(d["gens7"])
    b5 = [frac_tex(d[f"5,{k}"]["bound"], True) + chk("mod.bounds", d[f"5,{k}"]["bound"], f"5,{k}")
          for k in (1, 2)]
    b7 = [frac_tex(d[f"7,{k}"]["bound"], True) + chk("mod.bounds", d[f"7,{k}"]["bound"], f"7,{k}")
          for k in (1, 3, 4)]
    V["mod.bounds"] = (",\\ ".join(b5) + "\\quad(\\ell=5,\\ k=1,2),\\qquad "
                       + ",\\ ".join(b7) + "\\quad(\\ell=7,\\ k=1,3,4).")
    chks = sorted({d[key]["checked"] for key in ("5,1", "5,2", "7,1", "7,3", "7,4")})
    V["mod.checked"] = mc.listing([m(x) for x in chks], "or")


def values_mod13(data, V):
    d = data["mod13"]
    cls = d["classes"]
    ks = sorted(cls, key=int)
    assert [int(k) for k in ks] == residues(13)["modular"]
    V["e.const"] = mc.math_list(d["e_const"])
    assert d["e_const"] == [2 * r - 13 for r in range(1, 7)]
    rows = [["k"] + ks,
            ["W_k"] + [eta_geq_tex(cls[k]["W"], slash=True) for k in ks],
            ["K_k"] + [str(cls[k]["K"]) + chk("mod13.K", cls[k]["K"], k) for k in ks],
            ["N_k"] + [str(cls[k]["N"]) + chk("mod13.N", cls[k]["N"], k) for k in ks],
            ["\\textup{terms}"] + [str(cls[k]["nterms"]) for k in ks],
            ["\\max|c_m|"] + [str(cls[k]["maxc"]) for k in ks]]
    nts = [cls[k]["nterms"] for k in ks]
    mx = max(cls[k]["maxc"] for k in ks)
    chk("mod13.terms", [min(nts), max(nts)])
    chk("mod13.maxc", mx)
    rows = [list(col) for col in zip(*rows)]  # one class per row
    V["m13.table"] = ("\\renewcommand{\\arraystretch}{1.2}\\begin{array}{@{}rlrrrr@{}}\n"
                      + "\\\\\n".join("  " + " & ".join(r) for r in rows) + "\n\\end{array}")
    V["m13.index"] = str(d["index"])
    throughs = sorted({cls[k]["checked_through"] for k in ks})
    sturms = sorted({cls[k]["sturm"] for k in ks})
    for k in ks:
        assert cls[k]["checked_through"] > cls[k]["sturm"] == 7 * cls[k]["K"]
        assert cls[k]["multiplier_trivial"] and cls[k]["holomorphic"] and cls[k]["matches"]
    assert d["index"] == 84
    by_K = {}
    for k in ks:
        by_K.setdefault(cls[k]["K"], set()).add(cls[k]["checked_through"])
    assert all(len(v) == 1 for v in by_K.values()) and len(throughs) == len(by_K)
    main_K = max(by_K, key=lambda K: sum(1 for k in ks if cls[k]["K"] == K))
    others = [K for K in sorted(by_K) if K != main_K]
    V["m13.through"] = f"$q^{{{by_K[main_K].pop()}}}$" + "".join(
        f" ($q^{{{by_K[K].pop()}}}$ when $K_k={K}$)" for K in others)
    assert sturms


GARVAN_L = ("5", "7", "13")


def ell_power(c, ell):
    """c = u l^v with l not dividing u, as 'u\\cdot l^{v}' (signless) and its sign."""
    u, v = abs(c), 0
    while u % ell == 0:
        u //= ell
        v += 1
    p = "" if v == 0 else (str(ell) if v == 1 else f"{ell}^{{{v}}}")
    body = (f"{u}\\cdot{p}" if u != 1 and p else (p or str(u)))
    return ("-" if c < 0 else "+"), body


def values_garvan(data, V):
    d = data["garvan"]
    L = d["l"]
    special = {str(ell): residues(ell)["special"] for ell in (5, 7, 13)}
    for ell in GARVAN_L:
        assert special[ell] == [L[ell]["k"]]
        assert L[ell]["chi"] == {"5": -1, "7": -1, "13": 1}[ell]
        assert L[ell]["e"] * (int(ell) - 1) == 24 and L[ell]["s"] == int(ell) - L[ell]["k"]
        assert L[ell]["needed"] < L[ell]["compared"] and L[ell]["kept"] > 0
        assert F(L[ell]["bound"]) == F(L[ell]["zeros"]) + sum(F(c[7]) for c in L[ell]["cusps"])
    ks = [str(L[ell]["k"]) for ell in GARVAN_L]
    V["garvan.k"] = (f"$k={ks[0]}$, " + mc.math_list(ks[1:]) + " for "
                     + f"$\\ell={GARVAN_L[0]}$, " + mc.math_list(GARVAN_L[1:]))

    def phi(ell):
        terms = []
        for i, c in enumerate(L[ell]["coeffs"]):
            sign, body = ell_power(c, int(ell))
            terms.append((sign, body + ("" if i == 0 else ("X" if i == 1 else f"X^{{{i}}}"))))
        return terms

    def line(ell):
        return f"\\Phi_{{{ell}}}(X)=" + join_terms(phi(ell))

    V["garvan.phi57"] = FILL.add_list([line("5"), line("7")], end=",")
    V["garvan.phi13"] = FILL.add("\\Phi_{13}(X)", phi("13"), end=".")
    V["garvan.e"] = mc.listing([f"$e={L[x]['e']}$" for x in GARVAN_L])
    # Andrews' congruences and Garvan's congruences mod l^2
    andrews = [f"\\operatorname{{spt}}({x}n+{L[x]['k']})\\equiv0\\pmod{{{x}}}" for x in GARVAN_L]
    V["garvan.andrews"] = FILL.add_list(andrews, end=",")

    def sq(ell):
        r = L[ell]
        sign = "-" if r["chi"] == 1 else "+"
        return (f"\\operatorname{{spt}}({int(ell) ** 2}n-{r['s']}){sign}{ell}\\operatorname{{spt}}(n)"
                f"\\equiv0\\pmod{{{int(ell) ** 2}}}")
    V["garvan.square"] = FILL.add_list([sq(x) for x in GARVAN_L], end=".")
    V["garvan.gens"] = mc.listing([m(L[x]["gens"]) for x in GARVAN_L])
    V["garvan.index"] = mc.listing([m(L[x]["index"]) for x in GARVAN_L])
    V["garvan.zeros"] = mc.listing([m(L[x]["zeros"]) for x in GARVAN_L])
    V["garvan.bounds"] = mc.listing([m(L[x]["bound"]) for x in GARVAN_L])
    V["garvan.compared"] = mc.listing([m(L[x]["compared"]) for x in GARVAN_L])
    V["garvan.mcancel"] = str(d["m_cancel"])
    V["garvan.nsquare"] = str(d["n_square"] - 1)
    V["garvan.N"] = m(mc.big(d["N"]))
    for ell in GARVAN_L:
        lows = {(c[5], c[6]) for c in L[ell]["cusps"]}
        assert all(a == b for a, b in lows)  # the two lower bounds agree at every cusp


def values_mock57(data, V):
    d5, s7 = data["mock5"], data["mock7_setup"]
    d7 = {t: data[f"mock7_{t}"] for t in L7_TS}
    # l = 5 formulas
    out = []
    for i, k in enumerate((0, 3)):
        br = "\\frac{J_5^{10}}{J_1^7}\\bigl(" + r_series(d5["G"][str(k)]) + "\\bigr)"
        app = [(lam, 1, b, c) for b, c, lam in d5["APP"][str(k)]]
        terms = [("+", br), ("+", f"\\frac{{{appell_sum(app, 5)}}}{{J_5}}")]
        out.append(FILL.add(f"\\sum_{{n\\ge0}}a(5n{'+' + str(k) if k else ''})q^n", terms,
                            end="," if k == 0 else "."))
    V["mock.l5"] = "\n".join(out)
    ids = parse_identities7(s7["text"])
    out = []
    for i, k in enumerate((0, 2, 6)):
        apps, prods = ids[k]
        terms = [("+", f"\\frac{{{appell_sum(apps, 7)}}}{{J_7}}")]
        terms += [product_term(c, s, J, br) for c, s, J, br in prods]
        out.append(FILL.add(f"\\sum_{{n\\ge0}}a(7n{'+' + str(k) if k else ''})q^n", terms,
                            end="." if i == 2 else ","))
    V["mock.l7"] = "\n".join(out)
    # Euler 7-dissection
    es = []
    for sh in sorted(s7["ES"], key=int):
        c, e, M, E = s7["ES"][sh]
        es.append(f"$e_{{{sh}}}={theta_tex(c, e, M, E)}$")
    V["mock.e7"] = mc.listing(es) + checked(s7["euler_ok"] and d5["euler_ok"], "Euler 5, 7")
    V["mock.euler_P"] = str(min(d5["euler_checked"], s7["euler_checked"]) - 1)
    ok = all(d5[f"classeq_{t}"] for t in (2, 3)) and all(s7[f"classeq_{t}"] for t in L7_TS)
    V["mock.classeq_P"] = str(min(d5["formula_checked"], s7["formula_checked"]) - 1) + checked(ok, "class equations 5, 7")
    # the matrix
    rows = []
    for row in s7["matrix"]:
        cells = []
        for cell in row:
            if cell is None:
                cells.append("0")
            else:
                s, qf = cell
                cells.append(("q" if qf else "") + f"e_{s}")
        rows.append(" & ".join(cells))
    V["mock.matrix7"] = "\\begin{pmatrix}" + "\\\\".join(rows) + "\\end{pmatrix}" + checked(s7["det_ok"], "det 7")
    V["mock.det_checked"] = str(s7["det_checked"] - 1)
    nf = all(d5[k]["nf_ok"] for k in ("0", "3")) and all(d7[t]["nf_ok"] for t in L7_TS)
    V["mock.nf_prec"] = str(NF_PREC) + checked(nf, "normal forms 5, 7")
    ids_all = []
    for rec in [d5["0"], d5["3"], *d7.values()]:
        for key, (n, holds, level, bound) in rec["mock"].items():
            if n:
                assert holds and level == (15 if rec in (d5["0"], d5["3"]) else 21)
                ids_all.append(int(F(bound)))
    V["mock.nid"] = m(len(ids_all)) + chk("mock57.identities", len(ids_all))
    lo, hi = min(ids_all), max(ids_all)
    chk("mock57.idbounds", [lo, hi])
    V["mock.idbound_lo"], V["mock.idbound_hi"] = m(lo), m(hi)
    V["mock.gens5"] = m(d5["gens"]) + chk("mock5.gens", d5["gens"])
    V["mock.gens7"] = m(d7[1]["gens"]) + chk("mock7.gens", d7[1]["gens"])
    b5 = [m(d5[k]["bound"]) + chk("mock5.bounds", d5[k]["bound"], k) for k in ("0", "3")]
    b7 = [m(d7[t]["bound"]) + chk("mock7.bounds", d7[t]["bound"], str(t)) for t in L7_TS]
    V["mock.bounds"] = (f"{b5[0]} and {b5[1]} for $\\ell=5$ ($k=0,3$) and "
                        f"{mc.listing(b7)} for $\\ell=7$ ($t=1,2,4$)")
    for k in ("0", "3"):
        r = d5[k]
        chk("mock5.through", r["need"] - 1, k)
        chk("mock5.poles", r["poles"], k)
        chk("mock5.terms", r["terms"])
        assert r["proved"] and r["weights_ok"] and r["mult_ok"] and r["vanishes"]
        assert F(r["bound"]) + F(r["ordT0"]) == F(r["sturm"]) + F(r["poles"])
    chk("mock5.cusps", d5["cusps"])
    chk("mock7.cusps", s7["gamma1_294_cusps"])
    for t in L7_TS:
        r = d7[t]
        chk("mock7.through", r["need"] - 1, str(t))
        chk("mock7.poles", r["poles"], str(t))
        chk("mock7.terms", r["terms"])
        assert r["proved"]
        assert F(r["bound"]) + F(r["ordT0"]) == F(r["sturm"]) + F(r["poles"])
    for k in ("0", "3"):
        checked(d5["formula_ok"][k], f"formula 5n+{k}")
    for k in ("0", "2", "6"):
        checked(s7["formula_ok"][k], f"formula 7n+{k}")
    for k in ("1", "3", "4"):
        checked(s7["matches_tests"][k], f"identities7 7n+{k} = tests")


def values_mock13(data, V):
    s = data["mock13_setup"]
    recs = {t: data[f"mock13_{t}"] for t in L13_TS}
    cls = s["classes"]
    ks = sorted(cls, key=int)
    assert [int(k) for k in ks] == residues(13)["mock"]
    V["m13m.N"] = str(cls[ks[0]]["N"])
    assert {cls[k]["N"] for k in ks} == {cls[ks[0]]["N"]}
    rows = [["k", "c_0", "\\mathcal A_k", "s_k", "W_k"]]
    for k in ks:
        c = cls[k]
        c0 = c["c0"]
        for b, cc in c["apps"]:
            assert cc % 13 in ((2 * c0) % 13, (-2 * c0) % 13)
        items = [(lam, sh, b, cc) for lam, sh, (b, cc) in zip(c["lams"], c["shifts"], c["apps"])]
        if len({sh for _, sh, _, _ in items}) == 1 and items[0][1] != 0:
            sh = items[0][1]
            A = qpow(sh) + "\\bigl(" + appell_sum([(lam, 0, b, cc) for lam, _, b, cc in items], 13) + "\\bigr)"
        else:
            A = appell_sum(items, 13)
        rows.append([k, str(c0), A, str(c["s0"]) + chk("mock13.s0", c["s0"], k),
                     eta_geq_tex(c["W"], slash=True)])
    V["m13m.table"] = ("\\renewcommand{\\arraystretch}{1.3}\\begin{array}{@{}rrlrl@{}}\n"
                       + "\\\\\n".join("  " + " & ".join(r) for r in rows) + "\n\\end{array}")
    V["m13m.Wex"] = f"$\\widetilde W_{{{ks[0]}}}={plain_W_tex(cls[ks[0]]['W'])}$"
    Ks = {cls[k]["K"] for k in ks}
    assert len(Ks) == 1
    V["m13m.K"] = m(Ks.pop())
    nts = [cls[k]["nterms"] for k in ks]
    V["m13m.nterms"] = m(min(nts)) + " to " + m(max(nts))
    mx = max(cls[k]["maxc"] for k in ks)
    V["m13m.maxc"] = m(mx) + chk("mock13.Pmax", mx)
    rt = {cls[k]["ratterms"] for k in ks}
    assert len(rt) == 1
    V["m13m.ratterms"] = m(rt.pop())
    K = cls[ks[0]]["K"]
    V["m13m.sturm8"] = str(F(K * data["mod13"]["index"], 12))
    same = all(cls[k]["same"] for k in ks)
    V["m13m.same"] = str(min(cls[k]["same_through"] for k in ks)) + checked(same, "integral = rational")
    V["m13m.checked"] = str(min(cls[k]["formula_checked"] for k in ks)) + checked(
        all(cls[k]["formula_ok"] for k in ks), "l13 mock formulas vs a(n)")
    V["m13m.36"] = str(36 % 13)
    assert 36 % 5 == 1 and 36 % 7 == 1
    S = sorted(s["ES"], key=int)
    V["m13m.S"] = ",".join(S)
    items = []
    for sh in S:
        c, e, M, E = s["ES"][sh]
        items.append(f"\\epsilon_{{{sh}}}={theta_tex(c, e, M, E)}")
    V["m13m.euler"] = FILL.add_list(items, end=".")
    nontriv = [v for v in s["euler"].values() if v[1] is not None]
    assert all(v[0] for v in s["euler"].values())
    eb = sorted({v[2] for v in nontriv})
    V["m13m.neuler"] = mc.word(len(s["euler"]))
    trivial = [x for x, v in s["euler"].items() if v[1] is None]
    assert len(trivial) == 1 and s["euler"][trivial[0]][2] == "trivially zero"
    V["m13m.trivial"] = trivial[0]
    V["m13m.euler_bound"] = m(",".join(eb)) + chk("mock13.euler_bound", eb[0] if len(eb) == 1 else eb)
    # which equations avoid class 6
    avoid = [t for t in range(1, 13) if 6 not in s["involves"][str(t)]]
    assert tuple(avoid) == L13_TS
    V["m13m.ts"] = ",".join(map(str, avoid))
    V["m13m.classeq_P"] = str(s["classeq_P"] - 1) + checked(
        all(all(v) for v in s["classeq"].values()), "l13 class equations / normal forms")
    V["m13m.det_v"] = str(s["det"][0]) + chk("mock13.det", s["det"])
    V["m13m.det_v1"] = str(s["det"][0] + 1)
    assert s["det"][1] == -2
    ids = []
    for t, r in recs.items():
        nonempty = 0
        for key, (n, holds, level, bound) in r["mock_coefficients"].items():
            if n:
                assert holds and level == 39
                ids.append(int(F(bound)))
                nonempty += 1
        assert nonempty == 12
    V["m13m.nid"] = m(len(ids)) + chk("mock13.identities", len(ids))
    V["m13m.idbound_lo"], V["m13m.idbound_hi"] = m(min(ids)), m(max(ids))
    chk("mock13.idbounds", [min(ids), max(ids)])
    rt = [recs[t]["remainder_terms"] for t in L13_TS]
    for t in L13_TS:
        chk("mock13.terms", recs[t]["remainder_terms"], str(t))
        chk("mock13.prec", recs[t]["class_prec"], str(t))
        assert recs[t]["proved"] and recs[t]["multipliers_ok"] and recs[t]["weights_ok"]
    V["m13m.rem_lo"], V["m13m.rem_hi"] = m(min(rt)), m(max(rt))
    dist = [recs[t]["distinct_eta_quotients"] for t in L13_TS]
    V["m13m.dist_lo"], V["m13m.dist_hi"] = m(min(dist)), m(max(dist))
    chk("mock13.distinct", [min(dist), max(dist)])
    V["m13m.index"] = str(s["index"]) + chk("mock13.index", s["index"])
    V["m13m.cusps"] = m(s["cusps"]) + chk("mock13.cusps", s["cusps"])
    V["m13m.gens"] = m(s["gens"]) + chk("mock13.gens", s["gens"])
    V["m13m.cosets"] = m(s["cosets"]) + chk("mock13.cosets", s["cosets"])
    V["m13m.sturm"] = str(F(2 * s["index"], 12))
    assert all(recs[t]["index"] == s["index"] and recs[t]["cusps"] == s["cusps"] for t in L13_TS)
    bs = [m(recs[t]["bound"]) + chk("mock13.bounds", recs[t]["bound"], str(t)) for t in L13_TS]
    V["m13m.bounds"] = mc.listing(bs) + " for $t=" + ",".join(map(str, L13_TS)) + "$"


# =============================================================================
# Appendix C
# =============================================================================


def appendix(data):
    out = []
    w = out.append
    py = data["pytest"]
    w("% Generated by article/make_spt_section.py; do not edit by hand.")
    w("")
    w("Everything in this appendix was recomputed by the script \\texttt{make\\_spt\\_section.py} "
      "in the \\texttt{article} directory, from the objects of the tests and the scripts named "
      f"in Section~\\ref{{sec:spt}}, which it also reruns (${py['count']}$ tests, all passed). "
      "Fractions are written $a/b$.")
    w("")
    # ---- modular classes l = 5, 7
    md = data["modular"]
    w("\\subsection{The modular classes}\\label{app:spt-mod}")
    w("The data for Theorems~\\ref{thm:spt-mod57} and~\\ref{thm:spt-mod13}. In "
      "Table~\\ref{tab:spt-mod-cusps}, at each cusp $s\\ne\\infty$ of $\\Gamma_1(\\ell)$, the "
      "invariant orders are given: the bound of Lemma~\\ref{lem:spt-cusp}, the least order "
      "of the terms, and the order of the first term $Y_1$. The contribution to the valence "
      "bound is the width times (order of $Y_1$ minus the lesser of the first two).")
    w("")
    blocks = []
    for key in ("5,1", "5,2", "7,1", "7,3", "7,4"):
        R = md[key]
        ell, k = key.split(",")
        hdr = [f"${ell}n+{k}$: cusp"] + [m(c[0]) for c in R["cusps"]]
        rs = [["\\quad width"] + [m(c[1]) for c in R["cusps"]],
              ["\\quad bound for $\\widehat G_k$"] + [m(c[2]) for c in R["cusps"]],
              ["\\quad least order of the $Y_i$"] + [m(c[3]) for c in R["cusps"]],
              ["\\quad order of $Y_1$"] + [m(c[4]) for c in R["cusps"]],
              ["\\quad contribution"] + [m(c[5]) for c in R["cusps"]],
              ["\\quad valence bound"] + [m(R["bound"])] + [""] * (len(R["cusps"]) - 1),
              ["\\quad coefficients needed"] + [m(R["n_max"])] + [""] * (len(R["cusps"]) - 1),
              ["\\quad coefficients compared"] + [m(R["checked"])] + [""] * (len(R["cusps"]) - 1)]
        blocks.append((hdr, rs))
    w(table("spt-mod-cusps",
            "Proof data for Theorem~\\ref{thm:spt-mod57}. For each class $\\ell n+k$ and each cusp "
            "$s\\ne\\infty$ of $\\Gamma_1(\\ell)$: the width, the bound of "
            "Lemma~\\ref{lem:spt-cusp} for the order of $\\widehat G_k$, the least order of the "
            "terms $Y_i$, the order of $Y_1$, and the contribution to the valence bound; then the "
            "valence bound and the numbers of coefficients needed and compared.",
            "Theorem~\\ref{thm:spt-mod57}: the valence bounds.", None, None,
            blocks=blocks,
            notes=[f"$\\Gamma_1(5)$ has ${md['gens5']}$ generators and $\\Gamma_1(7)$ has "
                   f"${md['gens7']}$, on which all multipliers were checked."]))
    w("")
    d13 = data["mod13"]
    ks = sorted(d13["classes"], key=int)
    head = ["cusp"] + [cusp_cell(c) for c in d13["cusps"]]
    rows = [["width"] + [m(x) for x in d13["widths"]]]
    for k in ks:
        rows.append([f"$k={k}$"] + [m(x) for x in d13["classes"][k]["orders"]])
    w(table("spt-13-cusps",
            "Proof data for Theorem~\\ref{thm:spt-mod13}. At each cusp of $\\Gamma_1(13)$, the "
            "width and, for each class $k$, the order of $W_k$ plus the bound for the order of "
            "$\\widehat G_k$.",
            "Theorem~\\ref{thm:spt-mod13}: $\\operatorname{ord}W_k$ plus the bound for $\\widehat G_k$.",
            head, rows,
            notes=["Invariant orders; at $\\infty$ the exact order $(24k-1)/312$ of $\\widehat G_k$ is used."], keep=True))
    w("")
    # ---- mock classes l = 5, 7
    d5 = data["mock5"]
    d7 = {t: data[f"mock7_{t}"] for t in L7_TS}
    w("\\subsection{The mock classes for \\texorpdfstring{$\\ell=5$ and $7$}{l = 5 and 7}}"
      "\\label{app:spt-mock57}")
    w("The data for Theorem~\\ref{thm:spt-mock57}: the cancellation identities of Step~3 and "
      "the valence bounds of Step~4.")
    w("")
    eqs = [("$\\ell=5$, $k=0$ ($t=2$)", d5["0"], 15), ("$\\ell=5$, $k=3$ ($t=3$)", d5["3"], 15)] + [
        (f"$\\ell=7$, $t={t}$", d7[t], 21) for t in L7_TS]
    blocks = []
    for lab, rec, N in eqs:
        keys = []
        for key, (n, holds, level, bound) in rec["mock"].items():
            if n:
                kind, a = re.match(r"\('(\w+)', q\^(\d+),", key).groups()
                keys.append((int(a), kind, n, bound))
        keys.sort(key=lambda x: (x[0], x[1] != "m"))
        hdr = [lab + ": $a$"] + [m(a) for a, _, _, _ in keys]
        rs = [["\\quad sum"] + [m("m" if kd == "m" else "Dm") for _, kd, _, _ in keys],
              ["\\quad terms"] + [m(n) for _, _, n, _ in keys],
              ["\\quad bound"] + [m(b) for _, _, _, b in keys]]
        blocks.append((hdr, rs))
    w(side_by_side("spt-cancel57",
            "The cancellation identities of Step~3 in the proof of Theorem~\\ref{thm:spt-mock57}. "
            "For each class equation and each $a$ with a nonempty coefficient: whether the "
            "coefficient is that of $m(q^a,q^{3\\ell},-1)$ or of $Dm$, its number of terms, and "
            "the valence bound of the theta identity that shows it is $0$.",
            "Theorem~\\ref{thm:spt-mock57}: the coefficients of $m(q^a,q^{3\\ell},-1)$ and $Dm$.",
            as_side_blocks(blocks), 3,
            notes=["Valence formula on $\\Gamma_1(15)$ ($\\ell=5$) and $\\Gamma_1(21)$ ($\\ell=7$); "
                   "the other canonical sums have empty coefficients."]))
    w("")
    recs = [r for _, r, _ in eqs]
    head = [""] + ["$5n$", "$5n+3$"] + [f"$t={t}$" for t in L7_TS]
    rows = [["equation $t$"] + [m(r.get("t", t)) for r, t in zip(recs, [2, 3, *L7_TS])],
            ["Appell sums in $Z_t$"] + [m(r["appell"]) for r in recs],
            ["remainder terms"] + [m(r["terms"]) for r in recs],
            ["\\quad of them with $E$"] + [m(r["eterms"]) for r in recs],
            ["distinct eta quotients"] + [m(r["distinct"]) for r in recs],
            ["group $\\Gamma_1(N)$, $N$"] + [m(r["N"]) for r in recs],
            ["Sturm bound"] + [m(r["sturm"]) for r in recs],
            ["poles at the cusps"] + [m(r["poles"]) for r in recs],
            ["$\\operatorname{ord}_\\infty T_0$"] + [m(r["ordT0"]) for r in recs],
            ["valence bound"] + [m(r["bound"]) for r in recs],
            ["vanishes through $q^n$, $n$"] + [m(r["need"] - 1) for r in recs],
            ["class-variable coefficients"] + [m(r["class_prec"]) for r in recs]]
    w(table("spt-rem57", "", "Theorem~\\ref{thm:spt-mock57}: the weight-$2$ remainders.",
            head, rows,
            notes=[f"$\\Gamma_1(150)$: ${d5['gens']}$ generators, ${d5['cusps']}$ cusps; "
                   f"$\\Gamma_1(294)$: ${d7[1]['gens']}$ generators, "
                   f"${data['mock7_setup']['gamma1_294_cusps']}$ cusps."], keep=True))
    w("")
    # ---- l = 13
    s = data["mock13_setup"]
    rec13 = {t: data[f"mock13_{t}"] for t in L13_TS}
    w("\\subsection{The mock classes for \\texorpdfstring{$\\ell=13$}{l = 13}}\\label{app:spt-mock13}")
    w("The data for Theorem~\\ref{thm:spt-mock13}. The $6\\times6$ system of Step~1, with "
      "rows $t=" + ",".join(map(str, L13_TS)) + "$ and columns $G_k$, $k="
      + ",".join(sorted(s["classes"], key=int)) + "$, is")
    rows = []
    for row in s["matrix"]:
        rows.append(" & ".join("0" if c is None else ("q" if c[1] else "") + f"\\epsilon_{{{c[0]}}}"
                               for c in row))
    w("\\[\n  \\begin{pmatrix}" + "\\\\".join(rows) + "\\end{pmatrix}.\n\\]")
    w("")
    S = sorted(s["euler"], key=int)
    head = ["$s$"] + [m(x) for x in S]
    rows = [["level"] + [m(s["euler"][x][1]) if s["euler"][x][1] else "--" for x in S],
            ["bound"] + [m(s["euler"][x][2]) if s["euler"][x][1] else "trivial" for x in S]]
    w(table("spt-euler13", "", "Theorem~\\ref{thm:spt-mock13}: the Euler $13$-dissection.",
            head, rows, notes=["Valence formula on $\\Gamma_1(39)$; the case $s=7$ is "
                               "$\\epsilon_7=J_{13}$, with nothing to prove."], keep=True))
    w("")
    blocks = []
    for t in L13_TS:
        r = rec13[t]
        by = {}
        for key, (n, holds, level, bound) in r["mock_coefficients"].items():
            if n:
                kind, a = re.match(r"\('(\w+)', q\^(\d+),", key).groups()
                by.setdefault(int(a), {})[kind] = bound
        As = sorted(by)
        hdr = [f"$t={t}$: $a$"] + [m(a) for a in As]
        rs = [["\\quad bound, $m$"] + [m(by[a]["m"]) for a in As],
              ["\\quad bound, $Dm$"] + [m(by[a]["Dm"]) for a in As]]
        blocks.append((hdr, rs))
    w(side_by_side("spt-cancel13", "",
            "Theorem~\\ref{thm:spt-mock13}: the coefficients of $m(q^a,q^{39},q^{13})$ and $Dm$.",
            as_side_blocks(blocks), 3,
            notes=["Each a three-term theta identity on $\\Gamma_1(39)$."]))
    w("")
    head = ["$t$"] + [m(t) for t in L13_TS]
    rows = [["mock classes"] + [m(",".join(str(k) for k in sorted(set(rec13[t]["classes"])
                                                                 & set(residues(13)["mock"]))))
                                for t in L13_TS],
            ["Appell sums"] + [m(rec13[t]["appell_sums"]) for t in L13_TS],
            ["remainder terms"] + [m(rec13[t]["remainder_terms"]) for t in L13_TS],
            ["distinct eta quotients"] + [m(rec13[t]["distinct_eta_quotients"]) for t in L13_TS],
            ["valence bound"] + [m(rec13[t]["bound"]) for t in L13_TS],
            ["class-variable coefficients"] + [m(rec13[t]["class_prec"]) for t in L13_TS]]
    w(table("spt-rem13", "", "Theorem~\\ref{thm:spt-mock13}: the weight-$2$ remainders on $\\Gamma_H(507)$.",
            head, rows,
            notes=[f"Index ${s['index']}$, ${s['cusps']}$ cusps, ${s['gens']}$ generators; "
                   "the expansions start at the lowest exponent of any term."], keep=True))
    w("")
    cls = s["classes"]
    ks = sorted(cls, key=int)
    head = ["$k$"] + [m(k) for k in ks]
    rows = [["terms of $P_k$"] + [m(cls[k]["nterms"]) for k in ks],
            ["largest $|c|$"] + [m(cls[k]["maxc"]) for k in ks],
            ["integral $=$ rational through $q^n$, $n$"] + [m(cls[k]["same_through"]) for k in ks],
            ["formula $=G_k$ for $n<$"] + [m(cls[k]["formula_checked"]) for k in ks]]
    w(table("spt-13-mock", "", "Theorem~\\ref{thm:spt-mock13}: the polynomials $P_k$.",
            head, rows, notes=[f"Degree ${cls[ks[0]]['K']}$; the Sturm bound of $M_{{{cls[ks[0]]['K']}}}(\\Gamma_1(13))$ "
                   f"is ${F(cls[ks[0]]['K'] * data['mod13']['index'], 12)}$."], keep=True))
    w("")
    # ---- Garvan's class
    dg = data["garvan"]["l"]
    w("\\subsection{Garvan's class}\\label{app:spt-garvan}")
    w("The data for Theorem~\\ref{thm:spt-garvan}. At each cusp $s=a/c\\ne\\infty$ of "
      "$\\Gamma_1(\\ell)$, Table~\\ref{tab:spt-garvan} gives the bounds of "
      "Lemma~\\ref{lem:spt-garvan-alpha} for the holomorphic parts of the projection of "
      "$A$ and of the dilate $A(\\ell\\tau)$, the order of $\\eta(\\ell\\tau)$, and the resulting lower "
      "bounds for the orders of $\\alpha_\\ell\\,\\eta(\\ell\\tau)$ and of "
      "$\\mathcal E_\\ell\\Phi_\\ell(X_\\ell)$; they agree at every cusp. The form "
      "$\\Delta$ is that of the proof of Theorem~\\ref{thm:spt-garvan}.")
    w("")
    blocks = []
    for ell in GARVAN_L:
        R = dg[ell]
        cs = R["cusps"]
        pad = [""] * (len(cs) - 1)
        hdr = [f"$\\ell={ell}$: cusp"] + [m(c[0]) for c in cs]
        rs = [["\\quad width"] + [m(c[1]) for c in cs],
              ["\\quad bound, proj.\\ of $A$"] + [m(c[2]) for c in cs],
              ["\\quad bound, $A(\\ell\\tau)$"] + [m(c[3]) for c in cs],
              ["\\quad order, $\\eta(\\ell\\tau)$"] + [m(c[4]) for c in cs],
              ["\\quad bound, $\\alpha_\\ell\\eta(\\ell\\tau)$"] + [m(c[5]) for c in cs],
              ["\\quad bound, $\\mathcal E_\\ell\\Phi_\\ell(X_\\ell)$"] + [m(c[6]) for c in cs],
              ["\\quad contribution"] + [m(c[7]) for c in cs],
              ["\\quad zeros $\\mu/6$"] + [m(R["zeros"])] + pad,
              ["\\quad valence bound"] + [m(R["bound"])] + pad,
              ["\\quad compared"] + [m(R["compared"])] + pad]
        blocks.append((hdr, rs))
    w(table("spt-garvan", "",
            "Theorem~\\ref{thm:spt-garvan}: the valence bounds on $\\Gamma_1(\\ell)$.",
            None, None, blocks=blocks,
            notes=["Invariant orders; the contribution is minus the width times the lesser of "
                   "the last two bounds.",
                   "Multipliers checked on " + mc.listing([f"${dg[x]['gens']}$" for x in GARVAN_L])
                   + " generators of $\\Gamma_1(\\ell)$, $\\ell=" + ",".join(GARVAN_L) + "$."]))
    w("")
    # ---- coefficient checks of every class
    w("\\subsection{Coefficient checks}\\label{app:spt-coeff}")
    w("Table~\\ref{tab:spt-coeff} lists, for every class, the theorem that gives its formula and "
      "the number of coefficients of $G_k$ compared with $a(\\ell n+k)$ in the proofs and in "
      "this script. The valence bounds above, not these comparisons, are what prove the formulas.")
    w("")
    blocks = []
    md13 = data["mod13"]["classes"]
    for ell in (5, 7, 13):
        cl = residues(ell)
        cells_t, cells_n = [], []
        for k in range(ell):
            if k in cl["special"]:
                cells_t.append("\\ref{thm:spt-garvan}")
                cells_n.append(m(data["garvan"]["l"][str(ell)]["compared"]))
            elif k in cl["modular"]:
                if ell < 13:
                    cells_t.append("\\ref{thm:spt-mod57}")
                    cells_n.append(m(md[f"{ell},{k}"]["checked"]))
                else:
                    cells_t.append("\\ref{thm:spt-mod13}")
                    cells_n.append(m(md13[str(k)]["checked_through"] + 1))
            else:
                if ell == 5:
                    cells_t.append("\\ref{thm:spt-mock57}")
                    cells_n.append(m(d5["formula_checked"]))
                elif ell == 7:
                    cells_t.append("\\ref{thm:spt-mock57}")
                    cells_n.append(m(data["mock7_setup"]["formula_checked"]))
                else:
                    cells_t.append("\\ref{thm:spt-mock13}")
                    cells_n.append(m(cls[str(k)]["formula_checked"]))
        hdr = [f"$\\ell={ell}$: $k$"] + [m(k) for k in range(ell)]
        blocks.append((hdr, [["\\quad theorem"] + cells_t, ["\\quad coefficients"] + cells_n]))
    w(table("spt-coeff", "", "Coefficient checks of every class.", None, None, blocks=blocks,
            notes=["For $\\ell=13$, modular classes: coefficients of $N_k\\widehat G_kW_k$; "
                   "Garvan's class ($\\ell=5,7,13$): coefficients of $\\Delta$."]))
    return "\n".join(out) + "\n"


# =============================================================================


def render(data):
    V = {}
    py = data["pytest"]
    V["pytest_count"] = str(py["count"])
    if py["passed"] != py["count"] or any(py["returncodes"]):
        FLAGS.append(f"pytest: {py['passed']}/{py['count']} passed, codes {py['returncodes']}")
    values_cusp(data, V)
    values_which(V)
    values_mod(data, V)
    values_mod13(data, V)
    values_garvan(data, V)
    values_mock57(data, V)
    values_mock13(data, V)
    tex = TEMPLATE.read_text()
    tex = "\n".join(ln for ln in tex.split("\n") if not ln.startswith("%%"))
    tex = "% Generated by article/make_spt_section.py from spt_template.tex;" \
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
    return mc.breakable_tt(tex), mc.breakable_tt(supp), n



def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--recompute", action="store_true", help="recompute everything")
    ap.add_argument("--jobs", type=int, default=9, help="parallel processes")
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
    print(f"pytest: {py['passed']}/{py['count']} passed (test time {py['time']} s)")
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
