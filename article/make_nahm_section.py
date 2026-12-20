"""Write the article's Section 5 (Nahm sums) and its Appendix D.

Run from the repository root:

    .venv/bin/python article/make_nahm_section.py              # from the cache
    .venv/bin/python article/make_nahm_section.py --recompute  # recompute everything

The prose is in article/nahm_template.tex. Every number, formula and table in it
is a placeholder <<name>>, filled here. Nothing is copied from NAHM_FAMILY.md or
nahm_family/*.md: the values are recomputed from the objects of the scripts in
scripts/nahm_family/ (the same functions that carry out the proofs), or by this
script. Where a write-up states a value, the recomputed value is compared with
it, and a mismatch is printed and marked [CHECK] in the LaTeX. A reference
<<T:nahm:test_name>> prints the test's name and asserts that the test passed when
this script ran tests/test_nahm_family.py under pytest (with --runslow).

The statements of the theorems are written once, in the small formula language
below (FORMULAS): the same data are typeset in the LaTeX and evaluated as theta
products. Each statement is checked against the Nahm sums, computed from their
definition by scripts/nahm_family/qser.py, through q^T_SERIES. Each theta
identity proved by the valence formula is typeset from FORMULAS too, and its terms
are checked to be exactly (as canonical theta products) the terms that the
script proves.

The recomputation runs as separate processes, in parallel:

* theta_*:   the valence-formula proofs of the final theta identities: the group,
             the cusps, widths and orders, the bound, and the coefficients checked;
* series_*:  the q-series identities against the Nahm sums, through q^T_SERIES;
* nonmod:    the interval certificates of D_2 != 0 for all 872 rationals (every one
             recomputed with scripts/nahm_family/family/nonmod.py), the calibration
             at gamma = 1/N, the c_eff symmetry and the observed duality;
* scripts:   the checking scripts of n3/, n567/ and family/ that the tests do not
             run, on copies of the folder, with their printed results;
* n7:        the N = 7 chain and finite identities (chain_check.py, finite_check.py)
             to larger orders than the tests, and the inner sums that do not factor;
* certs:     the q-Zeilberger certificates of the N = 7 proof (certs.py), whose
             certificates are typeset in Appendix D.

Results are cached in article/nahm_data.json, keyed by the contents of the test
file, of scripts/nahm_family/ and scripts/knot_tails/laplace_generic.py, of the
library modules used, and of this script's formula data. Display widths are
measured in TeX with make_modular_equations.measure (cache
article/nahm_widths.json).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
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
NAHM = ROOT / "scripts" / "nahm_family"
for _p in (ROOT / "src", ROOT / "article", NAHM, NAHM / "family"):
    sys.path.insert(0, str(_p))

ARTICLE = ROOT / "article"
TEMPLATE = ARTICLE / "nahm_template.tex"
OUT = ARTICLE / "sections" / "nahm.tex"
SUPP = ARTICLE / "sections" / "nahm_tables.tex"
CACHE = ARTICLE / "nahm_data.json"

VERSION = 1  # bump to invalidate the cache after changing a computation
TEST_FILES = {"nahm": "tests/test_nahm_family.py"}
T_SERIES = 500       # the theorems are checked against the Nahm sums through q^T_SERIES
T_CHAIN = 600        # chain_check.py: series in Q = q^(1/2) through Q^T_CHAIN
N_FINITE = 60        # finite_check.py: exact for n <= N_FINITE
HASHED = [*TEST_FILES.values(),
          *sorted(str(p.relative_to(ROOT)) for p in NAHM.rglob("*.py")),
          "scripts/knot_tails/laplace_generic.py",
          *(f"src/cue_series/{m}.py" for m in
            ("mock", "gamma1", "generalized_eta", "series", "products"))]

# Values stated in the write-ups, used only for comparison: a mismatch with the
# recomputed value is reported and marked [CHECK].
WRITEUP = {
    "theta.level": {"n3a": 252, "n3b": 252, "n6": 180, "n7": 224, "n4": 20},
    "theta.bound": {"n3a": "1008", "n3b": "1008", "n6": "624", "n7": "1152", "n4": "4"},
    "theta.cusps": {"n3a": 480, "n3b": 480, "n6": 320},
    "nonmod.count": 879,
    "nonmod.certified": 872,
    "nonmod.min": ["6/23", "4.4e-9"],
    "nonmod.c": {"1": "-1/48", "2": "-7/240", "3": "-1/28", "4": "-1/24", "5": "-1/21",
                 "6": "-13/240", "7": "-1/16"},
    "nonmod.ceff": {"1": "1/2", "2": "7/10", "3": "6/7", "4": "1", "5": "8/7", "6": "13/10",
                    "7": "3/2"},
    "nonmod.D2_8": {"2/3": "+3.74057592139895e-6", "3/4": "+6.06669004816235e-6",
                    "3/2": "-1.98136207804795e-4", "2": "-8.59100758087104e-4",
                    "2/5": "-2.34273413674778e-7", "3/5": "+1.83811945448652e-6",
                    "2/7": "+2.94942914768979e-8", "3/7": "-2.95779894100198e-7"},
    "n7.certs_time": 596.2,
}
FLAGS: list[str] = []


# =============================================================================
# A small formula language
# =============================================================================
#
# A factor is a tuple:
#   ("J", d, e)                 J_d^e = (q^d;q^d)_oo^e
#   ("A", a, N, e)              <a>_N^e = (q^a,q^{N-a};q^N)_oo^e
#   ("P", [(s, a), ...], (sb, m), e)
#                               (s q^a, ...; sb q^m)_oo^e, s, sb = +-1
#   ("phi", s, r, e)            phi(s q^r)^e, phi(x) = sum_n x^{n^2}
#   ("psi", r, e)               psi(q^r)^e, psi(x) = sum_{n>=0} x^{n(n+1)/2}
#   ("X", name, s, r, e)        name(s q^r)^e for a product name(x) in XFUN
# A term is (coefficient, q-exponent, [factors]); a formula is
# (prefix coefficient, prefix factors, [terms]), meaning prefix * sum of terms.

F1 = F(1)

# products in a variable x: (c x^a; cm x^m)_oo^e as (c, a, cm, m, e)
XFUN = {
    # Slater (81), (82), (118), (119) in the forms of the N = 3 proof
    "Y": [(1, 2, 1, 2, 1), (1, 14, 1, 14, 3), (1, 1, 1, 1, -1),
          (1, 2, 1, 14, -1), (1, 12, 1, 14, -1), (1, 14, 1, 14, -1),
          (1, 3, 1, 14, -1), (1, 11, 1, 14, -1), (1, 14, 1, 14, -1),
          (1, 4, 1, 14, -1), (1, 10, 1, 14, -1), (1, 14, 1, 14, -1)],
    "C": [(1, 2, 1, 2, 1), (1, 14, 1, 14, 3), (1, 1, 1, 1, -1),
          (1, 2, 1, 14, -1), (1, 12, 1, 14, -1), (1, 14, 1, 14, -1),
          (1, 5, 1, 14, -1), (1, 9, 1, 14, -1), (1, 14, 1, 14, -1),
          (1, 6, 1, 14, -1), (1, 8, 1, 14, -1), (1, 14, 1, 14, -1)],
    "P": [(1, 2, 1, 2, 1), (1, 4, 1, 28, 1), (1, 24, 1, 28, 1), (1, 28, 1, 28, 1),
          (1, 5, 1, 14, 1), (1, 9, 1, 14, 1), (1, 14, 1, 14, 1),
          (1, 1, 1, 1, -1), (1, 4, 1, 4, -1), (1, 28, 1, 28, -1)],
    "R": [(1, 2, 1, 2, 1), (1, 1, 1, 14, 1), (1, 13, 1, 14, 1), (1, 14, 1, 14, 1),
          (1, 12, 1, 28, 1), (1, 16, 1, 28, 1), (1, 28, 1, 28, 1),
          (1, 1, 1, 1, -1), (1, 4, 1, 4, -1), (1, 28, 1, 28, -1)],
    # Slater (31): (x, x^6, x^7; x^7)/(x^2; x^2)
    "S": [(1, 1, 1, 7, 1), (1, 6, 1, 7, 1), (1, 7, 1, 7, 1), (1, 2, 1, 2, -1)],
    # the Rogers-Ramanujan product G(x) = 1/((x;x^5)(x^4;x^5))
    "G": [(1, 1, 1, 5, -1), (1, 4, 1, 5, -1)],
}
XTEX = {"Y": "Y", "C": "C", "P": "P", "R": "R", "S": "S", "G": "G"}


def _poch_theta(s, a, sb, m, e, G):
    """(s q^a; sb q^m)_oo^e as a theta product in t = q^(1/G)."""
    from cue_series.mock import Theta, theta_const

    a, m = F(a), F(m)
    if e == 0:
        return theta_const(1)
    if sb == -1:   # split the factors k even and k odd
        return _poch_theta(s, a, 1, 2 * m, e, G) * _poch_theta(-s, a + m, 1, 2 * m, e, G)
    if s == -1:    # 1 + y = (1 - y^2)/(1 - y)
        return _poch_theta(1, 2 * a, 1, 2 * m, e, G) * _poch_theta(1, a, 1, m, -e, G)
    n0, step = a * G, m * G
    assert n0.denominator == 1 and step.denominator == 1, (a, m, G)
    n0, step = int(n0), int(step)
    assert 0 < n0 <= step, (a, m)
    E = [0] * step
    E[n0 % step] += e
    return Theta.make(1, 0, step, E)


def factor_theta(f, G):
    """A factor as a theta product in t = q^(1/G)."""
    from cue_series.mock import Theta

    kind = f[0]
    if kind == "J":
        _, d, e = f
        return _poch_theta(1, d, 1, d, e, G)
    if kind == "A":
        _, a, N, e = f
        return _poch_theta(1, a, 1, N, e, G) * _poch_theta(1, N - a, 1, N, e, G)
    if kind == "P":
        _, items, (sb, m), e = f
        out = None
        for s, a in items:
            th = _poch_theta(s, a, sb, m, e, G)
            out = th if out is None else out * th
        return out
    if kind == "phi":      # phi(x) = (-x;x^2)^2 (x^2;x^2)
        _, s, r, e = f
        r = F(r)
        return _poch_theta(-s, r, 1, 2 * r, 2 * e, G) * _poch_theta(1, 2 * r, 1, 2 * r, e, G)
    if kind == "psi":      # psi(x) = (x^2;x^2)/(x;x^2)
        _, r, e = f
        r = F(r)
        return _poch_theta(1, 2 * r, 1, 2 * r, e, G) * _poch_theta(1, r, 1, 2 * r, -e, G)
    if kind == "X":
        _, name, s, r, e = f
        r = F(r)
        out = Theta.make(1)
        for c, a, cm, mm, ee in XFUN[name]:
            out = out * _poch_theta(c * s ** a, r * a, cm * s ** mm, r * mm, ee * e, G)
        return out
    raise ValueError(f)


def term_theta(term, G, prefix=(F1, ())):
    """c q^e prod factors (times the prefix) as a theta product in t = q^(1/G)."""
    from cue_series.mock import Theta

    c, e, facs = term
    pc, pf = prefix
    E = (F(e)) * G
    assert E.denominator == 1, (e, G)
    out = Theta.make(F(c) * F(pc), int(E))
    for f in (*pf, *facs):
        out = out * factor_theta(f, G)
    return out


def formula_thetas(formula, G):
    pc, pf, terms = formula
    return [term_theta(t, G, (pc, pf)) for t in terms]


# ---- LaTeX ---------------------------------------------------------------------


def qexp_tex(e, var="q"):
    e = F(e)
    if e == 0:
        return ""
    if e == 1:
        return var
    s = str(e.numerator) if e.denominator == 1 else f"{e.numerator}/{e.denominator}"
    return f"{var}^{{{s}}}"


def arg_tex(s, e):
    """s q^e as an argument: 'q^{1/2}', '-q^{1/2}', 'q'."""
    return ("-" if s < 0 else "") + (qexp_tex(e) or "1")


def pw(base, e):
    return base if e == 1 else f"{base}^{{{e}}}"


def factor_tex(f):
    """(body, exponent) of a factor; exponent's sign says numerator or denominator."""
    kind = f[0]
    if kind == "J":
        _, d, e = f
        return (f"J_{{{d}}}" if d > 9 else f"J_{d}"), e
    if kind == "A":
        _, a, N, e = f
        return f"\\langle{a}\\rangle_{{{N}}}", e
    if kind == "P":
        _, items, (sb, m), e = f
        inner = ",".join(arg_tex(s, a) for s, a in items)
        return f"\\qp{{{inner}}}{{{arg_tex(sb, m)}}}", e
    if kind == "phi":
        _, s, r, e = f
        return f"\\varphi({arg_tex(s, r)})", e
    if kind == "psi":
        _, r, e = f
        return f"\\psi({arg_tex(1, r)})", e
    if kind == "X":
        _, name, s, r, e = f
        return f"{XTEX[name]}({arg_tex(s, r)})", e
    raise ValueError(f)


def monomial_tex(c, e, facs, frac=True):
    """(sign, body) of c q^e prod factors."""
    num, den = [], []
    for f in facs:
        body, ex = factor_tex(f)
        (num if ex > 0 else den).append(pw(body, abs(ex)))
    c = F(c)
    ac = abs(c)
    lead = qexp_tex(e)
    if den and frac:
        top = "".join(num) or "1"
        coef = "" if ac == 1 else (str(ac) if ac.denominator == 1 else
                                   f"\\tfrac{{{ac.numerator}}}{{{ac.denominator}}}")
        body = coef + lead + f"\\frac{{{top}}}{{{''.join(den)}}}"
    else:
        rest = "".join(num) + ("/" + "".join(den) if den else "")
        coef = ("" if ac == 1 and (lead or rest) else
                (str(ac) if ac.denominator == 1 else f"\\tfrac{{{ac.numerator}}}{{{ac.denominator}}}"))
        body = coef + lead + rest
    return ("-" if c < 0 else "+"), body


def join_terms(terms):
    out = ""
    for i, (s, b) in enumerate(terms):
        out += (("-" if s == "-" else "") if i == 0 else (" - " if s == "-" else " + ")) + b
    return out


def formula_tex(formula):
    """One line: prefix(t_1 + t_2 + ...)."""
    pc, pf, terms = formula
    tt = [monomial_tex(c, e, facs) for c, e, facs in terms]
    if not pf and pc == 1:
        return join_terms(tt)
    s, pre = monomial_tex(pc, 0, pf)
    return ("-" if s == "-" else "") + pre + "\\bigl(" + join_terms(tt) + "\\bigr)"


def formula_terms(formula):
    """The terms (sign, body) of a formula without prefix, for the Filler."""
    pc, pf, terms = formula
    assert pc == 1 and not pf
    return [monomial_tex(c, e, facs) for c, e, facs in terms]


# =============================================================================
# The formulas
# =============================================================================

h = F(1, 2)


def J(d, e=1):
    return ("J", F(d), e)


def A(a, N, e=1):
    return ("A", a, N, e)


def P(items, base, e=1):
    return ("P", [(s, F(a)) for s, a in items], (base[0], F(base[1])), e)


def phi(s, r, e=1):
    return ("phi", s, F(r), e)


def psi(r, e=1):
    return ("psi", F(r), e)


def X(name, s, r, e=1):
    return ("X", name, s, F(r), e)


def one(*terms):
    return (F1, (), list(terms))


# the right-hand sides of the theorems: F_{1/N} = ...
FORMULAS = {
    # N = 1 (Andrews-van Ekeren-Heluani): sum q^{2m^2}/(q)_{2m}, by Jackson-Slater
    "thm1": (F1, (), [(1, 0, [P([(-1, 3), (-1, 5)], (1, 8)), J(8), J(2, -1)])]),
    "thm2": (F1, (), [(1, 0, [P([(-1, h * 3), (-1, h * 5), (-1, h * 7)], (1, 5)),
                              P([(1, 2), (1, 3)], (1, 5), -1)])]),
    "thm2b": (F1, (), [(1, 0, [P([(-1, h)], (1, 1)), X("G", -1, h)])]),
    "thm3": (F1, (J(21), J(1, -1)), [(1, 0, [A(10, 21)]), (-1, 1, [A(4, 21)]),
                                     (2, F(4, 3), [A(3, 21)])]),
    "storzer": (F1, (J(21), J(1, -1)), [(2, 0, [A(9, 21)]), (1, F(2, 3), [A(5, 21)]),
                                        (1, F(5, 3), [A(2, 21)])]),
    "thm4": (F1, (), [(1, 0, [phi(1, F(5, 4)), J(1, -1)])]),
    # J_1 F_{1/5} = ...
    "thm5": (F1, (), [(1, 0, [phi(-1, F(1, 5)), A(6, 14), J(14), J(1, -1)]),
                      (1, F(1, 5), [psi(F(1, 10)), X("S", 1, h)]),
                      (1, F(1, 5), [P([(1, F(1, 10))], (1, F(1, 5))),
                                    P([(1, F(2, 5))], (1, F(2, 5))), X("S", -1, h)])]),
    "thm6": (F1, (P([(-1, h)], (1, 1)), J(15), J(1, -1)),
             [(1, 0, [A(7, 15)]), (-1, 1, [A(2, 15)]), (2, F(2, 3), [A(3, 15)])]),
    # J_1 F_{1/6}, first form
    "thm6a": (F1, (), [(1, 0, [phi(-1, F(1, 6)), P([(-1, h)], (1, 1), -1),
                                P([(1, 2), (1, 8)], (1, 10), -1)]),
                       (2, F(1, 6), [psi(F(1, 3)), P([(-1, h)], (1, 1), -1),
                                     P([(1, 1), (1, F(3, 2))], (1, F(5, 2)), -1)])]),
    "thm7": (F(1, 2), (J(1, -1),), [(1, 0, [P([(-1, h)], (1, 1)), phi(1, F(1, 14))]),
                                    (1, 0, [P([(1, h)], (1, 1)), phi(-1, F(1, 14))])]),
    # J_1 F_{1/7}, first form
    "thm7a": (F1, (), [(1, 0, [phi(-1, F(1, 7)), P([(-1, 3), (-1, 5)], (1, 8)), J(8),
                               J(2, -1)]),
                       (2, F(1, 7), [P([(1, F(8, 7))], (1, F(8, 7))),
                                     P([(-1, 1), (-1, F(1, 7))], (1, F(8, 7))),
                                     P([(1, 1)], (1, 2), -1)])]),
}
# which formula is J_1 F rather than F
TIMES_J1 = {"thm5", "thm6a", "thm7a"}
# the theorems and the formulas checked against the Nahm sums
SERIES = {
    1: ["thm1"], 2: ["thm2", "thm2b"], 3: ["thm3"], 4: ["thm4"], 5: ["thm5"],
    6: ["thm6", "thm6a"], 7: ["thm7", "thm7a"],
}

# The theta identities proved by the valence formula, LHS = RHS, as formulas in q,
# with the variable t = q^(1/G) of the script that proves them.
THETA = {
    "n3a": dict(G=6, script="n3/theta_identity1.py",
                lhs=one((1, 0, [phi(-1, F(1, 3)), X("Y", 1, 1)]),
                        (1, F(1, 3), [psi(F(1, 6)), X("P", -1, h)]),
                        (1, F(1, 3), [P([(1, F(1, 6))], (1, F(1, 3))), P([(1, F(2, 3))], (1, F(2, 3))),
                                      X("P", 1, h)])),
                rhs=(F1, (J(21),), [(1, 0, [A(10, 21)]), (-1, 1, [A(4, 21)]),
                                    (2, F(4, 3), [A(3, 21)])])),
    "n3b": dict(G=6, script="n3/theta_identity2.py",
                lhs=one((1, 0, [psi(F(1, 6)), X("R", -1, h)]),
                        (1, 0, [P([(1, F(1, 6))], (1, F(1, 3))), P([(1, F(2, 3))], (1, F(2, 3))),
                                X("R", 1, h)]),
                        (1, F(2, 3), [phi(-1, F(1, 3)), X("C", 1, 1)])),
                rhs=(F1, (J(21),), [(2, 0, [A(9, 21)]), (1, F(2, 3), [A(5, 21)]),
                                    (1, F(5, 3), [A(2, 21)])])),
    "n6": dict(G=6, script="n567/theta6.py",
               lhs=FORMULAS["thm6a"],
               rhs=(F1, (P([(-1, h)], (1, 1)), J(15)),
                    [(1, 0, [A(7, 15)]), (-1, 1, [A(2, 15)]), (2, F(2, 3), [A(3, 15)])])),
    "n7": dict(G=14, script="n567/theta7.py",
               lhs=FORMULAS["thm7a"],
               rhs=(F(1, 2), (), [(1, 0, [P([(-1, h)], (1, 1)), phi(1, F(1, 14))]),
                                  (1, 0, [P([(1, h)], (1, 1)), phi(-1, F(1, 14))])])),
    "n4": dict(G=1, script="family/prove_n4.py",
               lhs=one((1, 0, [A(1, 5, -1), A(4, 20, -1)]), (-1, 1, [A(2, 5, -1), A(8, 20, -1)])),
               rhs=one((1, 0, [J(10, 5), J(2, -1), J(5, -2), J(20, -2)]))),
}
THETA_ORDER = ["n4", "n3a", "n3b", "n6", "n7"]


def formulas_key() -> str:
    return repr((FORMULAS, THETA, XFUN, SERIES, T_SERIES, T_CHAIN, N_FINITE))


def sha() -> str:
    h_ = hashlib.sha1(str(VERSION).encode())
    for f in HASHED:
        h_.update(f.encode())
        h_.update((ROOT / f).read_bytes())
    h_.update(formulas_key().encode())
    return h_.hexdigest()


# =============================================================================
# Task: the theta identities proved by the valence formula
# =============================================================================


def _exec_until(path: Path, stop: str, extra_path: Path) -> dict:
    """Execute a script's source up to the first line starting with `stop`."""
    src = path.read_text().split("\n")
    i = next(k for k, ln in enumerate(src) if ln.startswith(stop))
    sys.path.insert(0, str(extra_path))
    ns: dict = {"__name__": "nahm_section", "__file__": str(path)}
    exec(compile("\n".join(src[:i]), str(path), "exec"), ns)
    return ns


def script_terms(key):
    """(lhs, rhs) theta products of the identity proved by the script."""
    if key == "n3a":
        sys.path.insert(0, str(NAHM / "n3"))
        import theta_identity1 as t1
        return t1.lhs_terms, t1.rhs_terms
    if key == "n3b":
        sys.path.insert(0, str(NAHM / "n3"))
        import theta_identity2 as t2
        return t2.lhs_terms, t2.rhs_terms
    if key == "n6":
        ns = _exec_until(NAHM / "n567" / "theta6.py", "tot=None", NAHM / "n567")
        return [ns["A1"], ns["A2"]], ns["R"]
    if key == "n7":
        ns = _exec_until(NAHM / "n567" / "theta7.py", "tot=None", NAHM / "n567")
        return [ns["A1"], ns["A2"]], [ns["B1"], ns["B2"]]
    raise KeyError(key)


def cusp_classes(level, cusp_orders, widths):
    """Summary of the cusps other than infinity by c = gcd(denominator, level)."""
    from cue_series import gamma1_cusps

    classes = {}
    for cu in gamma1_cusps(level):
        if cu == math.inf:
            continue
        c = math.gcd(F(cu).denominator, level)
        rec = classes.setdefault(c, {"n": 0, "widths": set(), "least": None, "sum": F(0)})
        o = cusp_orders[cu]
        rec["n"] += 1
        rec["widths"].add(widths[cu])
        rec["least"] = o if rec["least"] is None else min(rec["least"], o)
        rec["sum"] += o
    out = []
    for c in sorted(classes):
        r = classes[c]
        out.append({"c": c, "n": r["n"], "widths": sorted(r["widths"]), "least": str(r["least"]),
                    "sum": str(r["sum"])})
    return out


def task_theta(key) -> dict:
    from cue_series import gamma1_cusp_width, gamma1_cusps
    from cue_series.mock import _combine, _robins_modular, prove_theta_identity
    from cue_series.series import QSeries

    spec = THETA[key]
    G = spec["G"]
    D = {"G": G}
    dl, dr = formula_thetas(spec["lhs"], G), formula_thetas(spec["rhs"], G)
    D["nterms"] = [len(dl), len(dr)]
    if key == "n4":
        from cue_series.generalized_eta import prove_gamma1_identity
        ns = _exec_until(NAHM / "family" / "prove_n4.py", "res =", NAHM / "family")
        T1, T2, T3 = ns["T1"], ns["T2"], ns["T3"]
        conv = [t.to_geq() for t in dl + dr]
        offs = {str(o) for _, o, _ in conv}
        Gs = [g for _, _, g in conv]
        D["match"] = (len(offs) == 1 and Gs[1] / Gs[0] == T2 / T1 and Gs[2] / Gs[0] == T3 / T1
                      and [c for c, _, _ in conv] == [1, -1, 1])
        ratios = [(F(1), T1 / T1), (F(-1), T2 / T1), (F(-1), T3 / T1)]
        level = 20
        D["robins"] = all(_robins_modular(g, level) for _, g in ratios)
        D["is_modular"] = all(g.is_modular(level) for _, g in ratios)
        res = prove_gamma1_identity([(c, g) for c, g in ratios], level=level)
        D["library"] = [res.holds, res.level, str(res.bound)]
        e0 = 0
        D["weights"] = sorted({str(g.weight) for g in Gs})
        D["offset"] = offs.pop()
        D["same_offset"] = True
    else:
        sl, sr = script_terms(key)

        def canon(ts):
            return sorted((t.shape(), t.c) for t in _combine(ts))
        D["match_lhs"] = canon(dl) == canon(sl)
        D["match_rhs"] = canon(dr) == canon(sr)
        D["match"] = D["match_lhs"] and D["match_rhs"]
        terms = _combine(sl + [x * (-1) for x in sr])
        conv = [t.to_geq() for t in terms]
        c0, off0, G0 = conv[0]
        D["offset"] = str(off0)
        D["same_offset"] = all(off == off0 for _, off, _ in conv)
        D["weights"] = sorted({str(g.weight) for _, _, g in conv})
        ratios = [(F(c) / F(c0), g / G0) for c, _, g in conv]
        level = math.lcm(1, *(d for _, g in ratios for d, _ in g.exponents))
        D["robins"] = all(_robins_modular(g, level) for _, g in ratios)
        e0 = terms[0].e
        res = prove_theta_identity(sl + [x * (-1) for x in sr])
        D["library"] = [res.holds, res.detail["level"], str(res.detail["bound"])]
    D["level"] = level
    cusps = gamma1_cusps(level)
    orders = {cu: min(g.order_at_cusp(cu, level) for _, g in ratios) for cu in cusps}
    widths = {cu: (1 if cu == math.inf else gamma1_cusp_width(cu, level)) for cu in cusps}
    D["ncusps"] = len(cusps)
    D["index"] = sum(widths.values())
    bound = -sum(o for cu, o in orders.items() if cu != math.inf)
    D["bound"] = str(bound)
    D["ord_inf"] = str(orders[math.inf])
    D["classes"] = cusp_classes(level, orders, widths)
    D["negative_cusps"] = sum(1 for cu, o in orders.items() if cu != math.inf and o < 0)
    # the expansion must vanish through t^(bound + e0) in the variable of the products
    need = math.floor(bound) + e0
    checked = 2 * need + 2
    total = QSeries([], 0, checked + 1)
    if key == "n4":
        for c, g in ratios:
            total = total + c * g.series(checked + 1)
        D["first"] = int(min(g.order_at_cusp(math.inf) for _, g in ratios))
    else:
        for t in terms:
            total = total + t.series(checked + 1)
        D["first"] = int(min(t.e for t in terms))
    D["need"] = need
    D["checked"] = checked
    D["vanishes"] = total.is_zero()
    D["e0"] = e0
    return D


# =============================================================================
# Task: the identities as q-series, against the Nahm sums
# =============================================================================


def A_of(g):
    g = F(g)
    return [[8 * g, 4 * g - 1], [4 * g - 1, 2 * g]]


def nahm_series(terms, g, T, G):
    """sum coef q^c f_{A_g, b} as a QSeries in t = q^(1/G), through t^(T G)."""
    from qser import combo

    from cue_series.series import QSeries

    Ng, emin, co = combo(A_of(g), terms, T, G)
    assert Ng == G
    return QSeries(co, emin, T * G)


def formula_series(formula, G, prec, extra=()):
    from cue_series.series import QSeries

    pc, pf, terms = formula
    total = QSeries([], 0, prec)
    for t in terms:
        th = term_theta((t[0], t[1], [*t[2], *extra]), G, (pc, pf))
        total = total + th.series(prec)
    return total


def virasoro(p, pp, r, s, G, prec):
    """The Virasoro character chi_{r,s} of M(p, p'), normalized as q^h (1 + ...), in t = q^(1/G)."""
    from cue_series.mock import Theta
    from cue_series.series import QSeries

    num = {}
    K = int(math.isqrt(prec)) + 3
    for k in range(-K, K + 1):
        for sg, b in ((1, pp * r - p * s), (-1, pp * r + p * s)):
            e = F((2 * p * pp * k + b) ** 2 - (pp - p) ** 2, 4 * p * pp) * G
            assert e.denominator == 1
            if 0 <= e < prec:
                num[int(e)] = num.get(int(e), 0) + sg
    S = QSeries.from_dict(num, prec)
    E = [0] * G
    E[0] = -1
    return S * Theta.make(1, 0, G, E).series(prec)


# Lemma (unary thetas): (N, name) -> applies; N None means every N
UNARY = {(None, "T0-T4"): 1, (None, "T1+T3"): 1, (None, "T1-T3"): 1, (None, "T2"): 1,
         (7, "T3"): 1}


def unary_formula(name, N):
    """The product forms of the unary thetas, in q (exponent of q^(1/(16N)) included)."""
    n = F(N)
    if name == "T0-T4":
        return one((1, 0, [phi(-1, 1 / n)]))
    if name == "T1+T3":
        return one((1, 1 / (16 * n), [psi(1 / (2 * n))]))
    if name == "T1-T3":
        return one((1, 1 / (16 * n), [P([(1, 1 / (2 * n))], (1, 1 / n)), P([(1, 2 / n)], (1, 2 / n))]))
    if name == "T2":
        return one((1, 1 / (4 * n), [psi(2 / n)]))
    if name == "T3":   # N = 7 only: q^{1/16} T_3 = q^{1/7} (q^{8/7};q^{8/7})(-q,-q^{1/7};q^{8/7})
        assert N == 7
        return one((1, F(1, 7) - F(1, 16), [P([(1, F(8, 7))], (1, F(8, 7))),
                                             P([(-1, 1), (-1, F(1, 7))], (1, F(8, 7)))]))
    raise KeyError(name)


VIRASORO = {1: (3, 4, [(1, 1, 1)]), 2: (4, 5, [(1, 1, 1), (1, 3, 1)]),
            3: (6, 7, [(1, 1, 1), (1, 5, 1), (2, 3, 1)])}


def task_series(N) -> dict:
    t0 = time.perf_counter()
    g = F(1, N)
    G = 2 * N
    T = T_SERIES
    prec = T * G
    D = {"T": T, "G": G}
    Fs = nahm_series([(1, (0, 0), 0), (-1, (1, 0), 0), (1, (1, 1), 0)], g, T, G)
    D["nonzero"] = sum(1 for c in Fs.coefficients() if c)
    res = {}
    for key in SERIES[N]:
        extra = [J(1, -1)] if key in TIMES_J1 else []
        res[key] = (formula_series(FORMULAS[key], G, prec, extra) - Fs).is_zero()
    D["formulas"] = res
    # q^{-o} times each term is a generalized eta quotient: o is the same for every term,
    # and q^c F is modular with c = -o
    def offsets(formula, extra=()):
        pc, pf, terms = formula
        out = set()
        for t in terms:
            th = term_theta((t[0], t[1], [*t[2], *extra]), G, (pc, pf))
            _, off, geq = th.to_geq()
            out.add((str(F(off) / G), str(geq.weight)))
        return sorted(out)
    D["offsets"] = {key: offsets(FORMULAS[key], [J(1, -1)] if key in TIMES_J1 else [])
                    for key in SERIES[N]}
    if N == 3:
        D["offsets"]["storzer"] = offsets(FORMULAS["storzer"])
    # the two-term form F = f_(0,0) - q^g f_(4g,2g) (functional equation)
    T2 = 150
    lhs = nahm_series([(1, (0, 0), 0), (-1, (4 * g, 2 * g), g)], g, T2, G)
    D["two_term"] = (lhs - Fs.O(T2 * G)).is_zero()
    D["two_term_T"] = T2
    # the unary theta functions T_m = sum_{mu = m (8)} q^{mu^2/(16N)} in product form
    Tu = 120
    Gu = 16 * N
    pu = Tu * Gu

    def Tm(m):
        from cue_series.series import QSeries
        d = {}
        K = int(math.isqrt(pu)) + 9
        for mu in range(-K, K + 1):
            if (mu - m) % 8 == 0 and mu * mu < pu:
                d[mu * mu] = d.get(mu * mu, 0) + 1
        return QSeries.from_dict(d, pu)
    un = {}
    for key, lhs in UNARY.items():
        if key[0] == N or key[0] is None:
            sides = {"T0-T4": Tm(0) - Tm(4), "T1+T3": Tm(1) + Tm(3), "T1-T3": Tm(1) - Tm(3),
                     "T2": Tm(2), "T3": Tm(3)}
            un[key[1]] = (sides[key[1]] - formula_series(unary_formula(key[1], N), Gu, pu)).is_zero()
    D["unary"] = un
    D["unary_T"] = Tu
    if N in VIRASORO:
        p, pp, comb = VIRASORO[N]
        Tv = 200
        tot = None
        for c, r, s in comb:
            ch = virasoro(p, pp, r, s, G, Tv * G) * c
            tot = ch if tot is None else tot + ch
        D["virasoro"] = (tot - Fs.O(Tv * G)).is_zero()
        D["virasoro_T"] = Tv
    if N == 3:
        S = nahm_series([(1, (F(-1, 3), F(1, 3)), 0), (1, (F(1, 3), F(-1, 3)), 0),
                         (-1, (F(2, 3), F(1, 3)), 0)], g, T, G)
        D["storzer"] = (formula_series(FORMULAS["storzer"], G, prec) - S).is_zero()
        pc, pf, terms = FORMULAS["thm3"]
        bad = (pc, pf, [terms[0], terms[1], (1, terms[2][1], terms[2][2])])
        D["control_fails"] = not (formula_series(bad, G, prec) - Fs).is_zero()
    D["time"] = round(time.perf_counter() - t0, 1)
    return D


# =============================================================================
# Task: the non-modularity certificates
# =============================================================================

BMAX, GMAX = 24, F(5)
SAMPLE8 = [F(2, 3), F(3, 4), F(3, 2), F(2), F(2, 5), F(3, 5), F(2, 7), F(3, 7)]


def _iv(z):
    import mpmath as mp
    a, b = mp.mpf(z.a), mp.mpf(z.b)
    return a, b


def _s(x, n=20):
    import mpmath as mp
    return mp.nstr(mp.mpf(x), n, min_fixed=0, max_fixed=0)


def task_nonmod() -> dict:
    import mpmath as mp
    sys.path.insert(0, str(NAHM / "family"))
    from nonmod import analyse

    t0 = time.perf_counter()
    D = {"bmax": BMAX, "gmax": str(GMAX)}
    gs = sorted({F(a, b) for b in range(1, BMAX + 1) for a in range(1, int(GMAX * b) + 1)
                 if F(a, b) > F(1, 8)})
    D["count"] = len(gs)
    skipped = [g for g in gs if g.numerator == 1 and g.denominator <= 7]
    D["skipped"] = [str(g) for g in skipped]
    rows, failed = [], []
    for g in gs:
        if g in skipped:
            continue
        r = analyse(g, 3, dps=40, interval=True)
        a, b = _iv(r["D"][1])
        ok = a > 0 or b < 0
        if not ok:
            failed.append(str(g))
        mid, rad = (a + b) / 2, (b - a) / 2
        rows.append({"g": str(g), "mid": _s(mid, 25), "rad": _s(rad, 3), "ok": ok,
                     "lead": _s(mp.mpf(r["lead"].a), 10)})
    D["rows"] = rows
    D["certified"] = sum(1 for r in rows if r["ok"])
    D["failed"] = failed
    D["max_rad"] = _s(max(mp.mpf(r["rad"]) for r in rows), 3)
    D["min_ratio"] = _s(min(abs(mp.mpf(r["mid"])) / mp.mpf(r["rad"]) for r in rows), 3)
    k = min(range(len(rows)), key=lambda i: abs(mp.mpf(rows[i]["mid"])))
    D["min"] = [rows[k]["g"], _s(abs(mp.mpf(rows[k]["mid"])), 3)]
    k = max(range(len(rows)), key=lambda i: abs(mp.mpf(rows[i]["mid"])))
    D["max"] = [rows[k]["g"], _s(abs(mp.mpf(rows[k]["mid"])), 3)]
    D["min_lead"] = _s(min(mp.mpf(r["lead"]) for r in rows), 5)
    # agreement with the log of nonmod_list.py (6 significant digits)
    log = (NAHM / "family" / "nonmod_list_24_5.txt").read_text()
    logged = dict(re.findall(r"g=(\S+): D2 = (\S+) certified nonzero", log))
    same = sum(1 for r in rows if r["g"] in logged
               and mp.nstr(mp.mpf(r["mid"]), 6) == mp.nstr(mp.mpf(logged[r["g"]]), 6))
    D["log_rows"] = len(logged)
    D["log_agree"] = same
    D["log_summary"] = re.findall(r"SUMMARY: (.*)", log)
    # the sign of D_2 between consecutive breakpoints
    brk = [F(1, 8), F(1, 7), F(1, 6), F(1, 5), F(1, 4), F(1, 3), F(1, 2), F(1), GMAX]
    signs = []
    for lo, hi in zip(brk, brk[1:]):
        ss = {(1 if mp.mpf(r["mid"]) > 0 else -1) for r in rows if lo < F(r["g"]) <= hi}
        n = sum(1 for r in rows if lo < F(r["g"]) <= hi)
        signs.append([str(lo), str(hi), sorted(ss), n])
    D["signs"] = signs
    # calibration at gamma = 1/N
    cal = {}
    for N in range(1, 8):
        r = analyse(F(1, N), 4, dps=40, interval=True)
        a1, b1 = _iv(r["D"][0])
        ce_a, ce_b = _iv(r["ceff"])
        ce = F(mp.nstr((ce_a + ce_b) / 2, 30)).limit_denominator(1000)
        c = F(mp.nstr((a1 + b1) / 2, 30)).limit_denominator(10000)
        cal[str(N)] = {
            "D1": str(c), "D1_err": _s(max(abs(a1 - c), abs(b1 - c)), 3),
            "ceff": str(ce), "ceff_err": _s(max(abs(ce_a - ce), abs(ce_b - ce)), 3),
            "Dmax": _s(max(max(abs(x) for x in _iv(r["D"][m])) for m in (1, 2, 3)), 3),
            "Q": [_s(mp.mpf(q.mid), 8) for q in r["Q"]],
            "rel": str(-24 * c == ce),
        }
    D["cal"] = cal
    # the eight values of the family write-up, in full
    eight = {}
    for g in SAMPLE8:
        r = analyse(g, 3, dps=40, interval=True)
        a2, b2 = _iv(r["D"][1])
        a1, b1 = _iv(r["D"][0])
        eight[str(g)] = {"Q": [_s(mp.mpf(q.mid), 6) for q in r["Q"]],
                         "ceff": _s(mp.mpf(r["ceff"].mid), 6),
                         "D1": _s((a1 + b1) / 2, 12),
                         "D2": _s((a2 + b2) / 2, 15), "D2rad": _s((b2 - a2) / 2, 2),
                         "D3": _s(mp.mpf(r["D"][2].mid), 3)}
    D["eight"] = eight
    # the c_eff symmetry c_eff(g) + c_eff(g/(8g-1)) = 2 and the observed duality of D_m
    sym, dual = [], []
    for g in SAMPLE8 + [F(r["g"]) for r in rows[::25]]:
        gp = g / (8 * g - 1)
        r1, r2 = analyse(g, 3, dps=40, interval=True), analyse(gp, 3, dps=40, interval=True)
        s_a, s_b = _iv(r1["ceff"] + r2["ceff"])
        sym.append(max(abs(s_a - 2), abs(s_b - 2)))
        d1a, d1b = _iv(r1["D"][0] + r2["D"][0] + mp.mpf(1) / 12)
        d2 = max(abs(x) for x in _iv(r1["D"][1] - r2["D"][1]))
        d3s = max(abs(x) for x in _iv(r1["D"][2] + r2["D"][2]))
        d3d = min(abs(x) for x in _iv(r1["D"][2] - r2["D"][2]))
        dual.append((max(abs(d1a), abs(d1b)), d2, d3s, d3d))
    D["sym_n"] = len(sym)
    D["sym_err"] = _s(max(sym), 3)
    D["dual_D1"] = _s(max(x[0] for x in dual), 3)
    D["dual_D2"] = _s(max(x[1] for x in dual), 3)
    D["dual_D3sum"] = _s(max(x[2] for x in dual), 3)
    # D_3(g') = D_3(g), as the write-up states, would make this ~ 0
    D["dual_D3diff_min"] = _s(min(x[3] for x in dual), 3)
    D["time"] = round(time.perf_counter() - t0, 1)
    return D


# =============================================================================
# Task: the checking scripts that the tests do not run
# =============================================================================

SCRIPTS = ["n3/verify_step1.py", "n3/verify_finite.py", "n3/verify_bailey.py",
           "n3/verify_T_decomp.py", "n3/verify_T_decomp2.py", "n3/verify12.py",
           "n567/verify5.py", "n567/verify6.py", "n567/verify7.py", "n567/verify_finite567.py",
           "family/prove_n2.py", "family/prove_n4.py"]


def _copy_nahm(tmp: Path) -> Path:
    work = tmp / "nahm_family"
    shutil.copytree(NAHM, work, ignore=shutil.ignore_patterns("__pycache__"))
    # family/nonmod.py and others reach scripts/knot_tails by a relative path
    shutil.copytree(ROOT / "scripts" / "knot_tails", tmp / "knot_tails",
                    ignore=shutil.ignore_patterns("__pycache__"))
    return work


def _run(script: Path, *args, timeout=3600):
    t0 = time.perf_counter()
    out = subprocess.run([sys.executable, script.name, *map(str, args)], cwd=script.parent,
                         capture_output=True, text=True, timeout=timeout)
    assert out.returncode == 0, (script, out.stderr[-2000:])
    return out.stdout, round(time.perf_counter() - t0, 1)


def task_scripts() -> dict:
    D = {}
    with tempfile.TemporaryDirectory() as d:
        work = _copy_nahm(Path(d))
        for s in SCRIPTS:
            out, t = _run(work / s)
            lines = [ln.strip() for ln in out.splitlines()
                     if re.search(r"\b(True|False)\b", ln)]
            ok = not re.search(r"\bFalse\b|FAIL", out) and lines
            D[s] = {"lines": lines, "ok": bool(ok), "time": t}
    return D


# =============================================================================
# Task: N = 7, the chain and the finite identities; the inner sums
# =============================================================================


def task_n7() -> dict:
    D = {}
    with tempfile.TemporaryDirectory() as d:
        work = _copy_nahm(Path(d)) / "n7"
        out, t = _run(work / "chain_check.py", T_CHAIN)
        D["chain"] = {"lines": [ln for ln in out.splitlines() if ln.strip()], "time": t,
                      "ok": "ALL OK" in out and "FAIL" not in out}
        out, t = _run(work / "finite_check.py", N_FINITE)
        D["finite"] = {"lines": [ln for ln in out.splitlines() if ln.strip()], "time": t,
                       "ok": out.count(": True") == 2 and "False" not in out}
    # sum_s (-1)^s q^{a s^2 + b s} [2L; L+2s]: products of cyclotomic polynomials or not
    import sympy as sp
    q = sp.Symbol("q")

    def qbin(n, k):
        if k < 0 or k > n:
            return sp.Integer(0)
        return sp.cancel(sp.Mul(*[1 - q ** (n - i) for i in range(k)])
                         / sp.Mul(*[1 - q ** (i + 1) for i in range(k)]))

    scan = {}
    for a, b, N in ((3, 1, 3), (1, 1, 5), (-1, 1, 7), (5, -1, 1)):
        res = []
        for L in range(0, 7):
            P = sum((-1) ** (s % 2) * q ** (a * s * s + b * s + 2 * L * L) * qbin(2 * L, L + 2 * s)
                    for s in range(-L, L + 1))
            P = sp.Poly(sp.expand(P), q)
            facs = sp.factor_list(P.as_expr())[1]
            noncyc = [f for f, _ in facs if f != q and not sp.Poly(f, q).is_cyclotomic]
            res.append(len(noncyc) == 0)
        scan[f"{a},{b}"] = {"N": N, "cyclotomic": res}
    D["scan"] = scan
    return D


# =============================================================================
# Task: the q-Zeilberger certificates of the N = 7 proof
# =============================================================================


def task_certs() -> dict:
    D = {}
    with tempfile.TemporaryDirectory() as d:
        work = _copy_nahm(Path(d)) / "n7"
        out, t = _run(work / "certs.py")
    D["time"] = t
    D["lines"] = out.splitlines()
    D["ok"] = "ALL SYMBOLIC CHECKS PASSED" in out and "False" not in out
    certs = {}
    for name, rec in re.findall(r"^\((\w+'?)\)\s+recurrence (.*?)$", out, re.M):
        certs[name] = {"rec": rec}
    for name in ("LA", "LA'", "G2"):
        mt = re.search(r"^\(" + re.escape(name) + r"\).*certificate R = (.*)$", out, re.M)
        certs[name]["R"] = mt.group(1)
    mt = re.search(r"^\(BS\).*?certificate R = (.*?)$", out, re.M | re.S)
    certs["BS"]["R"] = mt.group(1)
    D["certs"] = certs
    D["checks"] = re.findall(r"symbolic check: (\w+)", out)
    D["alpha"] = re.findall(r"^\((B\d')\) Bailey inversion: (.*)$", out, re.M)
    mt = re.search(r"exact direct check of .* for n < (\d+) \(all r\): (\w+)", out)
    D["exact_n"], D["exact_ok"] = int(mt.group(1)), mt.group(2) == "True"
    return D


# =============================================================================
# Running the tasks and the tests
# =============================================================================

TASKS = ["certs", "nonmod", "scripts", "n7", *(f"series_{n}" for n in range(7, 0, -1)),
         *(f"theta_{k}" for k in THETA_ORDER)]


def run_task(name: str) -> dict:
    if name.startswith("theta_"):
        return task_theta(name[6:])
    if name.startswith("series_"):
        return task_series(int(name[7:]))
    return {"certs": task_certs, "nonmod": task_nonmod, "scripts": task_scripts,
            "n7": task_n7}[name]()


def start_task(name):
    out = tempfile.NamedTemporaryFile(suffix=".json", delete=False).name
    cmd = [sys.executable, str(Path(__file__).resolve()), "--task", name, "--json", out]
    log = open(out + ".log", "w")
    proc = subprocess.Popen(cmd, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, text=True)
    return proc, out, log


def start_pytest():
    xml = tempfile.NamedTemporaryFile(suffix="-nahm.xml", delete=False).name
    cmd = [sys.executable, "-m", "pytest", "-q", "--runslow", "-p", "no:cacheprovider",
           f"--junitxml={xml}", *TEST_FILES.values()]
    log = open(xml + ".log", "w")
    proc = subprocess.Popen(cmd, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, text=True)
    return proc, xml, log


def finish_pytest(proc, xml, log, t0) -> dict:
    proc.wait()
    log.close()
    results = {key: {} for key in TEST_FILES}
    times = {}
    for case in ET.parse(xml).getroot().iter("testcase"):
        bad = [c.tag for c in case if c.tag in ("failure", "error", "skipped")]
        results["nahm"][case.get("name")] = bad[0] if bad else "passed"
        times[case.get("name")] = round(float(case.get("time")), 1)
    Path(xml).unlink()
    Path(xml + ".log").unlink()
    n = len(results["nahm"])
    passed = sum(1 for v in results["nahm"].values() if v == "passed")
    return {"results": results, "count": n, "passed": passed, "times": times,
            "wall": round(time.perf_counter() - t0, 1), "returncode": proc.returncode}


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
        time.sleep(0.5)
    data["pytest"] = finish_pytest(*py)
    print(f"  pytest: {data['pytest']['passed']}/{data['pytest']['count']} passed, "
          f"wall {data['pytest']['wall']} s", flush=True)
    data["times"]["total"] = round(time.perf_counter() - t0, 1)
    CACHE.write_text(json.dumps(data, indent=1, default=str) + "\n")
    return data


# =============================================================================
# LaTeX helpers
# =============================================================================

import make_congruences as mc  # noqa: E402
import make_modular_equations as mme  # noqa: E402

mme.WIDTHS = ARTICLE / "nahm_widths.json"  # keep the other sections' caches apart
m = mc.m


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


def sci(x, digits=3, fixed=False):
    """'4.43e-9' -> 4.43\\cdot10^{-9}; with fixed, all digits are kept."""
    import mpmath as mp
    if fixed:
        s = f"{float(mp.mpf(x)):.{digits - 1}e}"
        a, e = s.split("e")
        return f"{a}\\cdot10^{{{int(e)}}}"
    s = mp.nstr(mp.mpf(x), digits, min_fixed=1, max_fixed=0)
    if "e" not in s:
        return s
    a, e = s.split("e")
    e = int(e)
    return ("" if a in ("1", "1.0") else a + "\\cdot") + f"10^{{{e}}}"


def frac_tex(x):
    x = F(x)
    if x.denominator == 1:
        return str(x.numerator)
    return ("-" if x < 0 else "") + f"\\frac{{{abs(x.numerator)}}}{{{x.denominator}}}"


def slash(x):
    x = F(x)
    return str(x) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


class Chain:
    """Displays made of tokens, filled line by line to the measured text width."""

    def __init__(self):
        self.items = []

    def add(self, tokens, end="."):
        tokens = list(tokens)
        tokens[-1] += end
        self.items.append(tokens)
        return f"%%CHAIN{len(self.items) - 1}%%"

    @staticmethod
    def line(tokens, a, b):
        return ("\\quad " if a else "") + " ".join(tokens[a:b])

    def resolve(self, tex):
        cands = {"x"}
        for toks in self.items:
            for a in range(len(toks)):
                for b in range(a + 1, min(len(toks), a + 30) + 1):
                    cands.add(self.line(toks, a, b))
        W = mme.measure(sorted(cands))
        tw = W["x"][1]
        out = {}
        for idx, toks in enumerate(self.items):
            n, a, rows = len(toks), 0, []
            eqs = [k for k in range(1, n) if toks[k].startswith("= ")]
            if W[self.line(toks, 0, n)][0] > tw and len(eqs) == 1:
                k = eqs[0]
                if W[self.line(toks, 0, k)][0] <= tw and W[self.line(toks, k, n)][0] <= tw:
                    a, rows = n, [(0, k), (k, n)]
            while a < n:
                b = a + 1
                while b < n and W[self.line(toks, a, b + 1)][0] <= tw:
                    b += 1
                if W[self.line(toks, a, b)][0] > tw:
                    FLAGS.append(f"display token too wide: {toks[a][:60]}")
                rows.append((a, b))
                a = b
            if len(rows) == 1:
                out[idx] = "\\[\n  " + " ".join(toks) + "\n\\]"
            else:
                out[idx] = ("\\begin{align*}\n" + "\\\\\n".join(
                    "  &" + self.line(toks, a, b) for a, b in rows) + "\n\\end{align*}")
        return re.sub(r"%%CHAIN(\d+)%%", lambda mt: out[int(mt.group(1))], tex)


CHAIN = Chain()


def mono_tex(c, e, facs):
    """(sign, body) of c q^e prod factors, with rational c put into the fraction."""
    num, den = [], []
    for f in facs:
        body, ex = factor_tex(f)
        (num if ex > 0 else den).append(pw(body, abs(ex)))
    c = F(c)
    ac = abs(c)
    lead = qexp_tex(e)
    if den or ac.denominator > 1:
        top = ("" if ac.numerator == 1 else str(ac.numerator)) + lead + "".join(num)
        bot = ("" if ac.denominator == 1 else str(ac.denominator)) + "".join(den)
        if ac.numerator != 1 and not (lead or num):
            top = str(ac.numerator)
        body = f"\\frac{{{top or '1'}}}{{{bot}}}"
    else:
        body = (str(ac) if ac != 1 or not (lead or num) else "") + lead + "".join(num)
    return ("-" if c < 0 else "+"), body


def formula_tokens(formula):
    pc, pf, terms = formula
    tt = [mono_tex(c, e, facs) for c, e, facs in terms]
    toks = []
    for i, (s, b) in enumerate(tt):
        toks.append((("-" if s == "-" else "") + b) if i == 0 else f"{s} {b}")
    if pf or pc != 1:
        s, pre = mono_tex(pc, 0, pf)
        toks[0] = ("-" if s == "-" else "") + pre + "\\bigl(" + toks[0]
        toks[-1] += "\\bigr)"
    return toks


def chain_tokens(lhs, *formulas):
    """lhs = formula_1 = formula_2 ...; a formula may also be a TeX string."""
    toks = []
    for i, f in enumerate(formulas):
        ft = [f] if isinstance(f, str) else formula_tokens(f)
        ft[0] = (f"{lhs} = " if i == 0 else "= ") + ft[0]
        toks.extend(ft)
    return toks


def xfun_factors(name):
    """XFUN[name] in the notation <a>_m, J_m (in the variable x)."""
    acc = {}
    for c, a, cm, mm, e in XFUN[name]:
        assert c == 1 and cm == 1
        acc[(a, mm)] = acc.get((a, mm), 0) + e
    facs, Js = [], {}
    for (a, mm), e in list(acc.items()):
        if e == 0 or (a, mm) not in acc:
            continue
        if a == mm:
            Js[mm] = Js.get(mm, 0) + e
            continue
        b = mm - a
        if a < b:
            assert acc.get((b, mm)) == e, (name, a, mm)
            facs.append(("A", a, mm, e))
    # (x^a; x^m) with a > m/2 paired above; (x^2; x^2) etc. are J's
    out = [("J", F(d), e) for d, e in sorted(Js.items()) if e > 0]
    out += sorted(facs, key=lambda f: (f[2], f[1]))
    out += [("J", F(d), e) for d, e in sorted(Js.items()) if e < 0]
    return out


def xfun_tex(name):
    return mono_tex(1, 0, xfun_factors(name))[1]


def xfun_inline(name):
    num, den = [], []
    for f in xfun_factors(name):
        body, ex = factor_tex(f)
        (num if ex > 0 else den).append(pw(body, abs(ex)))
    return ("".join(num) or "1") + ("/" + ("".join(den) if len(den) == 1 else "(" + "".join(den) + ")")
                                    if den else "")


def members_table(data):
    rows = []
    cal = data["nonmod"]["cal"]
    for N in range(1, 8):
        A = [[F(8, N), F(4 - N, N)], [F(4 - N, N), F(2, N)]]
        num = [[x * N for x in r] for r in A]
        mat = ("" if N == 1 else f"\\frac1{{{N}}}") + "\\bigl(\\begin{smallmatrix}" + \
              f"{num[0][0]}&{num[0][1]}\\\\{num[1][0]}&{num[1][1]}" + "\\end{smallmatrix}\\bigr)"
        det = A[0][0] * A[1][1] - A[0][1] ** 2
        key = SERIES[N][0]
        offs = data[f"series_{N}"]["offsets"][key]
        c = -F(offs[0][0])
        ok = len(offs) == 1 and offs[0][1] == "0"
        cc = chk("nonmod.c", str(c), str(N)) + checked(ok, f"offsets N={N}")
        cc += checked(cal[str(N)]["D1"] == str(c), f"D_1 at 1/{N} = c")
        ce = -24 * c
        cc2 = chk("nonmod.ceff", str(ce), str(N)) + checked(cal[str(N)]["ceff"] == str(ce),
                                                            f"c_eff at 1/{N}")
        # the inverse is A_{1/(8-N)} with the coordinates swapped
        B = [[F(8, 8 - N), F(N - 4, 8 - N)], [F(N - 4, 8 - N), F(2, 8 - N)]]
        inv = [[A[1][1] / det, -A[0][1] / det], [-A[1][0] / det, A[0][0] / det]]
        checked(inv == [[B[1][1], B[1][0]], [B[0][1], B[0][0]]], f"inverse of A_1/{N}")
        thm = f"\\ref{{thm:nahm-{N}}}"
        rows.append([m(N), m(mat), m(frac_tex(det)), m(frac_tex(c)) + cc, m(frac_tex(ce)) + cc2, thm])
    head = ["$N$", "$A_{1/N}$", "$\\det$", "$c$", "$c_{\\mathrm{eff}}$", "Theorem"]
    lines = ["\\begin{center}", "\\begin{tabular}{@{}cccccc@{}}", "\\toprule",
             " & ".join(head) + " \\\\", "\\midrule"]
    lines += [" & ".join(r) + " \\\\" for r in rows]
    lines += ["\\bottomrule", "\\end{tabular}", "\\end{center}"]
    return "\n".join(lines)


def lemma_table():
    import sympy as sp
    Ns = sp.Symbol("N")
    rows = []

    def row(b1, b2, N):
        cL = sp.Rational(1, 2) - b1 / 2 + b2
        cr = sp.Rational(1, 2) - b2 - (N - 2) * b1 / 4
        fac = -N * b1 ** 2 / 16
        sh = N * b1
        L = lambda x: sp.latex(sp.simplify(x))  # noqa: E731
        bb = f"({sp.latex(b1)},{sp.latex(b2)})"
        return [f"$b={bb}$", f"$c_L={L(cL)}$", f"$c_r={L(cr)}$",
                f"$q^{{{L(fac)}}}$" if fac != 0 else "$1$", f"$Nb_1={L(sh)}$"]
    for b1, b2 in ((0, 0), (1, 0), (1, 1)):
        rows.append(row(sp.Integer(b1), sp.Integer(b2), Ns) + ["all $N$"])
    for b1, b2 in ((sp.Rational(-1, 3), sp.Rational(1, 3)), (sp.Rational(1, 3), sp.Rational(-1, 3)),
                   (sp.Rational(2, 3), sp.Rational(1, 3))):
        rows.append(row(b1, b2, sp.Integer(3)) + ["$N=3$"])
    lines = ["\\begin{center}", "{\\small\\begin{tabular}{@{}llllll@{}}"]
    lines += [" & ".join(r) + " \\\\" for r in rows]
    lines += ["\\end{tabular}}", "\\end{center}"]
    return "\n".join(lines)


def sign_table(signs):
    cells_i, cells_s, cells_n = ["interval"], ["sign of $D_2$"], ["values"]
    for lo, hi, ss, n in signs:
        cells_i.append(f"$({slash(lo)},{slash(hi)}]$")
        cells_s.append("$" + ("+" if ss == [1] else "-" if ss == [-1] else "\\pm") + "$")
        cells_n.append(m(n))
    lines = ["\\begin{center}", "{\\small\\begin{tabular}{@{}l" + "c" * len(signs) + "@{}}",
             " & ".join(cells_i) + " \\\\", " & ".join(cells_s) + " \\\\",
             " & ".join(cells_n) + " \\\\", "\\end{tabular}}", "\\end{center}"]
    return "\n".join(lines)


# =============================================================================
# The values
# =============================================================================

SCRIPT_TEXT = {
    "n3/verify_step1.py": "Lemma~\\ref{lem:nahm-theta} for $N=3$ and the six $b$",
    "n3/verify_finite.py": "(B1)--(B6), exactly",
    "n3/verify_bailey.py": "the instances of Andrews' sums, the reversal and the inversions for (B1), (B2)",
    "n3/verify_T_decomp.py": "the decomposition in the proof of Theorem~\\ref{thm:nahm-3}, (S81), (S119) at $\\pm Q$",
    "n3/verify_T_decomp2.py": "the decomposition in the proof of Theorem~\\ref{thm:nahm-storzer}, (S82), (S118) at $\\pm Q$",
    "n3/verify12.py": "Theorems~\\ref{thm:nahm-3} and~\\ref{thm:nahm-storzer}",
    "n567/verify5.py": "the decomposition in the proof of Theorem~\\ref{thm:nahm-5}",
    "n567/verify6.py": "the decomposition for $N=6$, Rogers' mod~$20$ products, the two forms of Theorem~\\ref{thm:nahm-6}",
    "n567/verify7.py": "the reduction for $N=7$ and Theorem~\\ref{thm:nahm-D}",
    "n567/verify_finite567.py": "(B1$'$)--(B3$'$), (V), (W), exactly",
    "family/prove_n2.py": "each step of the proof of Theorem~\\ref{thm:nahm-2}",
    "family/prove_n4.py": "the identity of Theorem~\\ref{thm:nahm-4} on $\\Gamma_1(20)$, Rogers' identities, the functional equation",
}


def through(lines):
    """The order through which a script's printed checks hold."""
    for ln in lines:
        for pat, fmt in ((r"q\^\s?(\d+)", "$q^{{{}}}$"), (r"n ?<= ?(\d+)", "$n\\le{}$")):
            mt = re.search(pat, ln)
            if mt:
                return fmt.format(mt.group(1))
    return "--"


def values(data, V):
    py = data["pytest"]
    V["pytest_count"] = str(py["count"])
    if py["passed"] != py["count"] or py["returncode"]:
        FLAGS.append(f"pytest: {py['passed']}/{py['count']} passed, code {py['returncode']}")
    V["T"] = str(T_SERIES)
    ser = {N: data[f"series_{N}"] for N in range(1, 8)}
    for N, d in ser.items():
        for key, ok in d["formulas"].items():
            checked(ok and d["T"] == T_SERIES, f"{key} against the Nahm sums")
        checked(d["two_term"], f"two-term form N={N}")
        for name, ok in d["unary"].items():
            checked(ok, f"unary theta {name} N={N}")
    V["two_term_T"] = str(ser[1]["two_term_T"])
    V["unary_T"] = str(ser[1]["unary_T"])
    V["vir_T"] = str(ser[1]["virasoro_T"])
    V["vir_chk"] = checked(all(ser[N]["virasoro"] for N in VIRASORO), "Virasoro characters")
    for N, d in ser.items():
        for key, offs in d["offsets"].items():
            checked(len(offs) == 1 and offs[0][1] == "0", f"{key}: one offset, weight 0")
    V["storzer.c"] = slash(-F(ser[3]["offsets"]["storzer"][0][0]))
    st = checked(ser[3]["storzer"], "Storzer combination") + \
        checked(ser[3]["control_fails"], "negative control")
    # the theorems
    V["thm1"] = CHAIN.add(chain_tokens("F_1", "\\sum_{m\\ge0}\\frac{q^{2m^2}}{(q)_{2m}}",
                                       FORMULAS["thm1"]))
    V["thm2"] = CHAIN.add(chain_tokens("F_{1/2}", FORMULAS["thm2b"], FORMULAS["thm2"]))
    V["thm3"] = CHAIN.add(chain_tokens("F_{1/3}", FORMULAS["thm3"]))
    V["storzer"] = CHAIN.add(chain_tokens("f_{A,(-1/3,1/3)}+f_{A,(1/3,-1/3)}-f_{A,(2/3,1/3)}",
                                          FORMULAS["storzer"])) + st
    V["thm4"] = CHAIN.add(chain_tokens("F_{1/4}", "\\frac1{J_1}\\sum_{k\\in\\mathbb Z}q^{5k^2/4}",
                                       FORMULAS["thm4"]))
    V["thm5"] = CHAIN.add(chain_tokens("J_1F_{1/5}", FORMULAS["thm5"]))
    V["thm6"] = CHAIN.add(chain_tokens("F_{1/6}", FORMULAS["thm6"]))
    V["thm6a"] = CHAIN.add(chain_tokens("J_1F_{1/6}", FORMULAS["thm6a"]), end=",")
    V["thm7"] = CHAIN.add(chain_tokens("F_{1/7}", FORMULAS["thm7"]))
    V["thm7a"] = CHAIN.add(chain_tokens("J_1F_{1/7}", FORMULAS["thm7a"]), end=",")
    for name in XFUN:
        V[f"x.{name}"] = xfun_tex(name)
        V[f"xi.{name}"] = xfun_inline(name)
    V["members.table"] = members_table(data)
    V["lemma.table"] = lemma_table()
    # the theta identities
    for key in THETA_ORDER:
        d = data[f"theta_{key}"]
        spec = THETA[key]
        ok = (d["match"] and d["robins"] and d["vanishes"] and d["same_offset"]
              and d["library"][0] and d["library"][1] == d["level"]
              and d["library"][2] == d["bound"] and d["weights"] == (["0"] if key == "n4" else ["1/2"]))
        flag = checked(ok, f"theta identity {key}")
        lhs = formula_tokens(spec["lhs"])
        rhs = formula_tokens(spec["rhs"])
        rhs[0] = "= " + rhs[0]
        V[f"theta.{key}"] = CHAIN.add(lhs + rhs, end="," if key in ("n3b", "n6", "n7") else ".") + flag
        V[f"v.{key}.level"] = str(d["level"]) + chk("theta.level", d["level"], key)
        V[f"v.{key}.bound"] = str(d["bound"]) + chk("theta.bound", d["bound"], key)
        V[f"v.{key}.index"] = str(d["index"])
        V[f"v.{key}.ncusps"] = str(d["ncusps"]) + chk("theta.cusps", d["ncusps"], key)
        V[f"v.{key}.checked"] = str(d["checked"])
        V[f"v.{key}.offset"] = slash(d["offset"])
        V[f"v.{key}.neg"] = str(d["negative_cusps"])
        V[f"v.{key}.weight"] = "$" + slash(d["weights"][0]) + "$" if key != "n4" else "0"
    V["v.n3a.weight"] = "$1/2$"
    # scripts
    sc = data["scripts"]
    for s, rec in sc.items():
        checked(rec["ok"], f"script {s}")
    V["s.n2"] = "Table~\\ref{tab:nahm-scripts}" + checked(sc["family/prove_n2.py"]["ok"], "prove_n2")
    V["s.n4"] = "Table~\\ref{tab:nahm-scripts}" + checked(sc["family/prove_n4.py"]["ok"], "prove_n4")
    V["s.n3fin"] = "Table~\\ref{tab:nahm-scripts}" + checked(
        sc["n3/verify_finite.py"]["ok"] and sc["n3/verify_bailey.py"]["ok"], "n3 finite")
    V["n3.finite"] = re.search(r"n <= ?(\d+)", " ".join(sc["n3/verify_finite.py"]["lines"])).group(1)
    V["n56.finite"] = re.search(r"n<=(\d+)", " ".join(sc["n567/verify_finite567.py"]["lines"])).group(1)
    V["s.n56fin"] = "Table~\\ref{tab:nahm-scripts}" + checked(sc["n567/verify_finite567.py"]["ok"],
                                                              "verify_finite567")
    n7 = data["n7"]
    V["n7.finite"] = str(N_FINITE) + checked(n7["finite"]["ok"], "finite_check")
    mt = re.search(r"i\.e\. q\^(\d+)", " ".join(n7["chain"]["lines"]))
    V["n7.chainq"] = mt.group(1) + checked(n7["chain"]["ok"], "chain_check")
    checked(data["certs"]["ok"] and data["certs"]["exact_ok"], "certificates")
    # non-modularity
    nm = data["nonmod"]
    import mpmath as mp
    V["nm.count"] = str(nm["count"]) + chk("nonmod.count", nm["count"])
    V["nm.certified"] = str(nm["certified"]) + chk("nonmod.certified", nm["certified"]) + \
        checked(not nm["failed"], "D_2 certificates")
    V["nm.bmax"] = str(nm["bmax"])
    V["nm.gmax"] = nm["gmax"]
    V["nm.maxrad"] = sci(nm["max_rad"])
    V["nm.min"] = sci(nm["min"][1]) + chk("nonmod.min", [nm["min"][0], mp.nstr(mp.mpf(nm["min"][1]), 2)])
    V["nm.ming"] = slash(nm["min"][0])
    V["nm.logchk"] = checked(nm["log_agree"] == nm["certified"] == nm["log_rows"],
                             "agreement with nonmod_list_24_5.txt")
    cal = nm["cal"]
    import mpmath as mp
    err = max(max(mp.mpf(c["D1_err"]), mp.mpf(c["ceff_err"])) for c in cal.values())
    V["cal.err"] = "10^{" + str(int(mp.ceil(mp.log10(err)))) + "}"
    dmax = max(mp.mpf(c["Dmax"]) for c in cal.values())
    V["cal.dmax"] = "10^{" + str(int(mp.ceil(mp.log10(dmax)))) + "}"
    V["sym.n"] = str(nm["sym_n"])
    V["sym.err"] = "10^{" + str(int(mp.ceil(mp.log10(mp.mpf(nm["sym_err"]))))) + "}"
    derr = max(mp.mpf(nm[k]) for k in ("dual_D1", "dual_D2", "dual_D3sum"))
    V["dual.err"] = "10^{" + str(int(mp.ceil(mp.log10(derr)))) + "}"
    # D_3 changes sign under the duality (nahm_family/family.md, corrected): the
    # sum D_3(g) + D_3(g') is ~ 0 (in dual.err) and the difference is not
    assert mp.mpf(nm["dual_D3diff_min"]) > 0
    V["dual.writeup"] = ""
    V["signs"] = sign_table(nm["signs"])
    if any(len(s[2]) != 1 for s in nm["signs"]):
        FLAGS.append("D_2 changes sign inside an interval")


# =============================================================================
# Appendix D
# =============================================================================

THETA_TITLE = {
    "n4": "the identity in the proof of Theorem~\\ref{thm:nahm-4}",
    "n3a": "the identity in the proof of Theorem~\\ref{thm:nahm-3}",
    "n3b": "the identity in the proof of Theorem~\\ref{thm:nahm-storzer}",
    "n6": "the identity in the proof of Theorem~\\ref{thm:nahm-6}",
    "n7": "the identity reducing Theorem~\\ref{thm:nahm-7} to Theorem~\\ref{thm:nahm-D}",
}


def measured_block_size(labels, columns):
    """The largest balanced number of columns per block that fits the text width,
    as for Appendix A: cells measured in TeX at \\footnotesize (9/11), 2 x 2.5pt
    padding, a 12pt margin; column j holds the j-th entry of every block."""
    def key(c):
        return c[1:-1] if c.startswith("$") and c.endswith("$") else f"\\text{{{c}}}"
    W = mme.measure(sorted({key(c) for col in columns for c in col} | {key(c) for c in labels}))
    tw = next(iter(W.values()))[1]
    lab_w = max(W[key(c)][0] for c in labels) * 9 / 11 + 2.5
    col_w = [max(W[key(c)][0] for c in col) * 9 / 11 + 5 for col in columns]
    best = 1
    for cap in range(1, len(columns) + 1):
        nb = -(-len(columns) // cap)
        kk = -(-len(columns) // nb)
        if lab_w + sum(max(col_w[j::kk]) for j in range(kk)) <= tw - 12:
            best = max(best, kk)
    return best


def valence_table(key, d):
    cl = d["classes"]
    per = measured_block_size(
        ["$\\gcd(c,N)$", "cusps", "width", "least order", "sum of orders"],
        [[m(x["c"]), m(x["n"]), m(",".join(map(str, x["widths"]))), m(x["least"]), m(x["sum"])]
         for x in cl])
    blocks = []
    for i in range(0, len(cl), per):
        part = cl[i:i + per]
        hdr = ["$\\gcd(c,N)$"] + [m(x["c"]) for x in part]
        rows = [["cusps"] + [m(x["n"]) for x in part],
                ["width"] + [m(",".join(map(str, x["widths"]))) for x in part],
                ["least order"] + [m(x["least"]) for x in part],
                ["sum of orders"] + [m(x["sum"]) for x in part]]
        blocks.append((hdr, rows))
    var = "q" if key == "n4" else "t"
    total = sum(F(x["sum"]) for x in cl)
    notes = [f"$\\Gamma_1({d['level']})$: index ${d['index']}$, ${d['ncusps']}$ cusps; valence bound "
             f"${slash(-total)}$.",
             f"Required: the coefficients of ${var}^{{{d['first']}}},\\dots,{var}^{{{d['need']}}}$ vanish; "
             f"checked through ${var}^{{{d['checked']}}}$."]
    if key != "n4":
        notes[1] = notes[1][:-1] + f", with $t=q^{{1/{d['G']}}}$."
    checked(-total == F(d["bound"]), f"valence sum {key}")
    cap = (f"Proof data for {THETA_TITLE[key]}, on $\\Gamma_1({d['level']})$. The cusps $a/c\\ne\\infty$ "
           "are grouped by $\\gcd(c,N)$; for each group: the number of cusps, their width, and the least "
           "and the sum over the group of the least order of the terms at the cusp, in the local parameter.")
    short = f"{THETA_TITLE[key][0].upper()}{THETA_TITLE[key][1:]}, on $\\Gamma_1({d['level']})$."
    return mc.table(f"nahm-v-{key}", cap, short, None, None, blocks=blocks, notes=notes)


def certs_tex(cert):
    import sympy as sp
    w, x, y, z, q = sp.symbols("w x y z q")
    e = sp.sympify(cert, locals={"w": w, "x": x, "y": y, "z": z, "q": q})
    return sp.latex(e, symbol_names={w: "q^{1/2}"}) if False else sp.latex(e)


def appendix(data):
    out = []
    w = out.append
    py = data["pytest"]
    w("% Generated by article/make_nahm_section.py; do not edit by hand.")
    w("")
    w("Everything in this appendix was recomputed by the script \\texttt{make\\_nahm\\_section.py} "
      "in the \\texttt{article} directory, from the objects of the scripts named in "
      f"Section~\\ref{{sec:nahm}}, whose tests it also reruns (${py['count']}$ tests, all passed).")
    w("")
    # ---- D.1 valence proofs
    w("\\subsection{The valence-formula proofs}\\label{app:nahm-valence}")
    w("For each theta identity of Section~\\ref{sec:nahm}, the terms are divided by the first "
      "one, which makes them modular functions on $\\Gamma_1(N)$ (Robins' criterion). At each cusp "
      "$s\\ne\\infty$ the difference of the two sides has order at least the least order of the "
      "terms; the valence bound is minus the sum of these over all cusps other than $\\infty$, "
      "positive ones included, as in Appendix~\\ref{app:tables}. The tables group the cusps by "
      "the greatest common divisor of their denominator and the level; within a group the "
      "widths agree. The left side of each identity was also checked, term by term, to be the "
      "product that the script proves.")
    w("")
    for key in THETA_ORDER:
        w(valence_table(key, data[f"theta_{key}"]))
        w("")
    # ---- D.2 the certificates
    nm = data["nonmod"]
    w("\\subsection{The non-modularity certificates}\\label{app:nahm-nonmod}")
    w("Table~\\ref{tab:nahm-eight} gives the full data for eight of the values of "
      "Theorem~\\ref{thm:nahm-nonmod}, and Table~\\ref{tab:nahm-d2} gives $D_2$ for all "
      f"${nm['certified']}$. Every value was recomputed by \\nolinkurl{{family/nonmod.py}} in interval "
      "arithmetic; the midpoints are rounded, and every enclosure of $D_2$ has radius at most "
      f"${sci(nm['max_rad'])}$, at least ${sci(nm['min_ratio'])}$ times smaller than $|D_2|$.")
    w("")
    head = ["$\\gamma$", "$Q_1$", "$Q_2$", "$c_{\\mathrm{eff}}$", "$D_1$", "$D_2$", "radius", "$D_3$"]
    rows = []
    for g, r in nm["eight"].items():
        d2 = r["D2"]
        rows.append([m(slash(g)), m(f"{float(r['Q'][0]):.5f}"), m(f"{float(r['Q'][1]):.5f}"), m(f"{float(r['ceff']):.5f}"), m(sci(r["D1"], 7)),
                     m(sci(d2, 15)) + chk("nonmod.D2_8", ("+" if not d2.startswith("-") else "") +
                                          f"{float(d2):.14e}".replace("e-0", "e-"), g),
                     m(sci(r["D2rad"], 2)), m(sci(r["D3"], 3))])
    w(mc.table("nahm-eight",
               "Eight values of Theorem~\\ref{thm:nahm-nonmod}: the real solution $Q$ of Nahm's "
               "equations, $c_{\\mathrm{eff}}=6V/\\pi^2$, and $D_1$, $D_2$ (with the radius of its "
               "enclosure) and $D_3$, as midpoints of interval enclosures.",
               "Eight values of Theorem~\\ref{thm:nahm-nonmod}.", head, rows,
               notes=["The referee's independent saddle-point code reproduced every printed digit of $D_2$."]))
    w("")
    # all the values, read across
    items = [(slash(r["g"]), sci(r["mid"], 4, fixed=True)) for r in nm["rows"]]
    per = 5
    spec = "@{}" + "@{\\quad}".join(["r@{\\enspace}r"] * per) + "@{}"
    nc = 2 * per
    mc.CAPTIONS[0] += 1
    cap = ("$D_2$ for all the values of Theorem~\\ref{thm:nahm-nonmod}, in increasing order of "
           "$\\gamma$, read across." if mc.CAPTIONS[0] <= mc.FULL_CAPTIONS else
           "$D_2$ for every $\\gamma$ of Theorem~\\ref{thm:nahm-nonmod}, read across.")
    lines = ["{\\footnotesize\\setlength{\\tabcolsep}{2.5pt}", f"\\begin{{longtable}}{{{spec}}}",
             f"\\caption{{{cap}}}", "\\label{tab:nahm-d2}\\\\", "\\toprule",
             " & ".join(["$\\gamma$ & $D_2$"] * per) + " \\\\", "\\midrule", "\\endfirsthead",
             f"\\multicolumn{{{nc}}}{{@{{}}l}}{{\\emph{{Table~\\ref{{tab:nahm-d2}}, continued}}}} \\\\",
             "\\toprule", " & ".join(["$\\gamma$ & $D_2$"] * per) + " \\\\", "\\midrule", "\\endhead",
             f"\\multicolumn{{{nc}}}{{r@{{}}}}{{\\emph{{continued on the next page}}}} \\\\",
             "\\endfoot", "\\endlastfoot"]
    for i in range(0, len(items), per):
        cells = []
        for g, v in items[i:i + per]:
            cells += [m(g), m(v)]
        cells += [""] * (nc - len(cells))
        lines.append(" & ".join(cells) + " \\\\")
    lines += ["\\bottomrule", "\\end{longtable}", "\\vspace{-\\LTpost}\\begin{center}",
              "\\begin{tabular}{@{}l@{}}",
              f"Every enclosure excludes $0$; the original run (\\nolinkurl{{family/nonmod_list_24_5.txt}}) "
              f"agrees to six digits in all ${nm['log_agree']}$ cases.",
              "\\end{tabular}", "\\end{center}", "}"]
    w("\n".join(lines))
    w("")
    # ---- D.3 N = 7
    ce = data["certs"]
    n7 = data["n7"]
    w("\\subsection{Bailey pairs and finite identities for \\texorpdfstring{$N=7$}{N = 7}}"
      "\\label{app:nahm-7}")
    w("The proof of Theorem~\\ref{thm:nahm-D} uses two pairs relative to $a=1$ and two relative "
      "to $a=q$:")
    w("\\begin{align*}\n"
      "  \\alpha^{(7)}_{2s}&=(-1)^sq^{-s^2+s}, &\\beta^{(7)}_L&=\\frac{B_L}{(q)_{2L}} &&(a=1),\\\\\n"
      "  \\alpha^{(5)}_{2s}&=(-1)^sq^{s^2+s}, &\\beta^{(5)}_n&=\\frac{q^{\\binom n2}(-q;q)_n}{(q)_{2n}} &&(a=1),\\\\\n"
      "  \\alpha^{(7)}_\\rho&=(-1)^\\rho q^{(\\rho-\\rho^2)/4}, &\\beta^{(7)}_l&="
      "\\sum_{\\rho=-l-1}^l\\frac{(-1)^\\rho q^{(\\rho-\\rho^2)/4}}{(q)_{l-\\rho}(q)_{l+\\rho+1}} &&(a=q),\\\\\n"
      "  \\alpha^{(5)}_\\rho&=(-1)^\\rho Q^{\\rho(\\rho+3)/2}, &\\beta^{(5)}_n&="
      "\\frac{(-1)^{n+1}Q^{n^2-1}(Q;Q^2)_{n+1}}{(q)_{2n+1}} &&(a=q),\n"
      "\\end{align*}")
    w("with odd $\\alpha_{2s+1}=0$ for $a=1$, the kernels $1/((q)_{n-r}(q)_{n+r})$ and "
      "$1/((q)_{n-r}(q)_{n+r+1})$, and the half step of Lemma~\\ref{lem:nahm-LA} mapping the pairs "
      "$(7)$ to the pairs $(5)$, by (F1) and (F2). Table~\\ref{tab:nahm-certs} lists the "
      "$q$-Zeilberger certificates: for an identity $\\sum_jT(n,j)=h(n)$ with recurrence "
      "$\\sum_ia_i(n)h(n+i)=0$, the rational function $R$ satisfies "
      "$\\sum_ia_i(n)T(n+i,j)=G(n,j+1)-G(n,j)$ with $G=RT$, in the variables $w=q^{1/2}$, "
      "$x=q^n$, $y=q^j$, $z=q^r$. In (G2) and (BS), $S(n)$ and $V(n)$ are the inner sums of "
      "the two Bailey inversions, Andrews' sums of the proofs of (B1$'$) and (B2$'$); there $G$ "
      "is supported on $1\\le j\\le n+2$, since the poles of $R$ at $j=n+1,n+2$ cancel zeros of "
      "$T$, so the telescoping has no boundary terms. The (G2) certificate proves its recurrence "
      "only for $n\\ge1$, so $S(0)$, $S(1)$ and $S(2)$ are checked directly.")
    w("")
    rows = []
    recs = {"LA": "$(1-xz^{-1}q)(1-xzq)S(n+1)=(1+xq^{1/2})S(n)$",
            "LA'": "$(1-xz^{-1}q)(1-xzq^2)S(n+1)=(1+xq)S(n)$",
            "G2": "$S(n+2)+q^{-1}x^{-1}S(n)=0$, $n\\ge1$",
            "BS": "$(1+xq^{5/2})V(n+2)=q^{-1/2}x^{-1}(1+xq^{1/2})V(n)$"}
    for name in ("LA", "LA'", "G2", "BS"):
        c = ce["certs"][name]
        rows.append([f"({name.replace(chr(39), '$' + chr(39) + '$')})", recs[name],
                     "$" + certs_tex(c["R"]) + "$"])
    lines = ["{\\footnotesize", "\\begin{longtable}{@{}lll@{}}",
             "\\caption{The $q$-Zeilberger certificates of the proof of Theorem~\\ref{thm:nahm-D}"
             " (\\nolinkurl{n7/certs.py}).}",
             "\\label{tab:nahm-certs}\\\\", "\\toprule", "identity & recurrence & certificate $R$ \\\\",
             "\\midrule", "\\endfirsthead", "\\toprule", "\\endhead", "\\bottomrule", "\\endlastfoot"]
    lines += [" & ".join(r) + " \\\\[4pt]" for r in rows]
    lines += ["\\end{longtable}}"]
    mc.CAPTIONS[0] += 1
    w("\n".join(lines))
    syms = sum(1 for c in ce["checks"] if c == "True")
    w(f"All ${syms}$ certificates were verified as identities of rational functions with "
      "\\texttt{sympy}, the closed forms of $V(n)$ satisfy its recurrence, the two Bailey "
      "inversions give the stated $\\alpha$, and the four identities were checked by direct "
      f"summation for $n<{ce['exact_n']}$ and all $r$, boundary terms included"
      + checked(ce["ok"] and ce["exact_ok"], "certs") + f" (${ce['time']}$ seconds). "
      f"(B1$'$), (B2$'$), (F1), (F2) and the inverse of (F1) hold exactly for $n\\le{N_FINITE}$"
      + checked(n7["finite"]["ok"], "finite") + ".")
    w("")
    scan = n7["scan"]
    head = ["$(a,b)$"] + [f"$L={L}$" for L in range(7)]
    rows = []
    for key, rec in scan.items():
        a, b = key.split(",")
        rows.append([f"$({a},{b})$, $N={rec['N']}$"] +
                    ["yes" if ok else "no" for ok in rec["cyclotomic"]])
    w(mc.table("nahm-scan", "",
               "The sums $\\sum_s(-1)^sq^{as^2+bs}\\genfrac{[}{]}{0pt}{}{2L}{L+2s}$: products of "
               "cyclotomic polynomials and powers of $q$?",
               head, rows,
               notes=["$(3,1)$ and $(1,1)$ give (B1) and (B1$'$); $(-1,1)$ is $B_L$ of $D_1$, and "
                      "$(5,-1)$ its dual for $N=1$."]))
    w("")
    # ---- D.4 the scripts
    sc = data["scripts"]
    w("\\subsection{The checking scripts}\\label{app:nahm-scripts}")
    w("Table~\\ref{tab:nahm-scripts} lists the scripts of \\nolinkurl{scripts/nahm_family/} that "
      "check the steps of the proofs and that the tests do not run, or run with smaller "
      "parameters; \\texttt{make\\_nahm\\_section.py} ran each of them on a copy of the folder, and "
      "every check they print holds.")
    w("")
    rows = []
    for s in SCRIPTS:
        rec = sc[s]
        rows.append(["\\texttt{" + s.replace("_", "\\_") + "}", SCRIPT_TEXT[s], through(rec["lines"]),
                     m(rec["time"]) + checked(rec["ok"], s)])
    rows.append(["\\texttt{n7/chain\\_check.py}", "every intermediate series of the proof of "
                 "Theorem~\\ref{thm:nahm-D}", f"$q^{{{T_CHAIN // 2}}}$", m(n7["chain"]["time"])])
    rows.append(["\\texttt{n7/finite\\_check.py}", "(B1$'$), (B2$'$), (F1), (F2), exactly",
                 f"$n\\le{N_FINITE}$", m(n7["finite"]["time"])])
    lines = ["{\\footnotesize\\setlength{\\tabcolsep}{2.5pt}",
             "\\begin{longtable}{@{}lp{0.55\\textwidth}ll@{}}"]
    mc.CAPTIONS[0] += 1
    lines += ["\\caption{The checking scripts and what they verify; time in seconds.}",
              "\\label{tab:nahm-scripts}\\\\", "\\toprule",
              "script & checks & through & time \\\\", "\\midrule", "\\endfirsthead",
              "\\toprule", "\\endhead", "\\bottomrule", "\\endlastfoot"]
    lines += [" & ".join(r) + " \\\\" for r in rows]
    lines += ["\\end{longtable}}"]
    w("\n".join(lines))
    return "\n".join(out) + "\n"


# =============================================================================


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


def render(data):
    V = {}
    values(data, V)
    tex = TEMPLATE.read_text()
    tex = "\n".join(ln for ln in tex.split("\n") if not ln.startswith("%%"))
    tex = "% Generated by article/make_nahm_section.py from nahm_template.tex;" \
          " do not edit by hand.\n" + tex.lstrip("\n")
    py = data["pytest"]
    tex = check_test_refs(tex, py["results"])
    used = set()

    def sub(mt):
        used.add(mt.group(1))
        return V[mt.group(1)]

    tex = re.sub(r"<<([\w.]+)>>", sub, tex)
    assert "<<" not in tex, re.findall(r"<<.*?>>", tex)
    unused = {k for k in set(V) - used if not k.startswith(("v.", "x.", "xi."))}
    assert not unused, unused
    supp = check_test_refs(appendix(data), py["results"])
    both = CHAIN.resolve(tex + "\n%%SPLIT%%\n" + supp)
    tex, supp = both.split("\n%%SPLIT%%\n")
    tex, n = mme.compress_displays(tex)
    return mc.breakable_tt(tex), mc.breakable_tt(supp), n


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
