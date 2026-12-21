"""Write article/sections/modular_equations.tex from the identities of IDENTITIES.md.

Run from the repository root:

    .venv/bin/python article/make_modular_equations.py              # from the cache
    .venv/bin/python article/make_modular_equations.py --recompute  # rerun every proof

The identities are not copied: they are imported from the tests that prove them
(tests/test_generalized_eta.py, test_gammaH.py, test_genus2.py, test_genus3to7.py,
test_genus8.py and test_genus8_nonprimitive.py), in the order of
scripts/make_identities.py. Each proof is rerun with prove_gamma1_identity, the
prover the tests use, on the same group Gamma_1(L). For every identity the script
collects the proof data (cusps, widths, orders of the basic functions, the lower
bound for the order of the combination at each cusp, the valence bound, the range
of coefficients the proof needs, and how far the q-expansion of the combination
was checked to vanish), checks it, and writes one theorem and one table.

Checks made for every identity, recorded in the cache and marked [CHECK] in the
LaTeX if they fail:

* the prover says the identity holds;
* the widths of the cusps of Gamma_1(L) sum to its index in PSL_2(Z);
* each basic function has a divisor of degree 0 (its orders sum to 0);
* the lower bound at each cusp, computed here as the least order among the
  monomials from order_at_cusp, equals the prover's cusp_orders;
* the valence bound equals the prover's bound, which by the prover's convention
  is minus the sum of the lower bounds at all cusps other than infinity
  (positive ones included);
* the q-expansion of the combination vanishes through the checked exponent,
  computed here independently from the series of the basic functions.

Proof data is cached in article/modular_equations_data.json. Without
--recompute, cached identities whose definition (functions, polynomial, level)
is unchanged are reused, and the others are recomputed; the facts about the
group headings and the least-degree tables are reused as they are, so use
--recompute after changing the GROUPS or WITNESSES of the tests. The work is
spread over --jobs processes (default: the number of CPUs less 2).
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import multiprocessing
import re
import sys
import time
from fractions import Fraction
from pathlib import Path

import sympy

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tests"))
sys.path.insert(0, str(ROOT / "src"))

import test_gammaH as gh  # noqa: E402
import test_generalized_eta as ge  # noqa: E402
import test_genus2 as g2  # noqa: E402
import test_genus3to7 as g37  # noqa: E402
import test_genus8 as g8  # noqa: E402
import test_genus8_nonprimitive as g8np  # noqa: E402
from cue_series import (  # noqa: E402
    EtaQuotient,
    GeneralizedEtaQuotient,
    QSeries,
    gamma1_cusp_width,
    gamma1_cusps,
    gamma1_index,
    gammaH_cusps,
    gammaH_genus,
    gammaH_group,
    gammaH_index,
    gammaH_subgroups,
    prove_gamma1_identity,
)

ARTICLE = ROOT / "article"
OUT = ARTICLE / "sections" / "modular_equations.tex"
SUPP = ARTICLE / "sections" / "modular_equations_tables.tex"
#: groups of level above this go to the separate supplement document
LARGE_LEVEL = 50
LARGE_OUT = ARTICLE / "sections" / "modular_equations_large.tex"
LARGE_SUPP = ARTICLE / "sections" / "modular_equations_large_tables.tex"
LARGE_BIB = ARTICLE / "sections" / "modular_equations_large_bib.tex"
CACHE = ARTICLE / "modular_equations_data.json"

#: The number of coefficients checked is at least this, and at least twice the
#: number the proof requires.
MIN_CHECKED = 61

#: The valence bound is written as a sum of its terms when it has at most this
#: many; otherwise as (sum of the negative bounds) - (sum of the positive ones).
EXPLICIT_TERMS = 6

SYM = {name: sympy.Symbol(name) for name in "uvxyztab"}
u, v = SYM["u"], SYM["v"]

WORDS = "zero one two three four five six seven eight nine ten eleven twelve".split()


# =============================================================================
# The identities, taken from the tests
# =============================================================================


class Identity:
    """One identity: a polynomial in basic functions that vanishes.

    ``variables`` is a list of (symbol, latex name, quotient); ``poly`` is a
    sympy expression in the symbols. ``level`` is the level of Gamma_1 the
    test proves it on (None: the prover's default).
    """

    def __init__(self, ident, kind, variables, poly, level, source, **info):
        self.id = ident
        self.kind = kind
        self.variables = variables
        self.poly = sympy.expand(poly)
        self.level = level
        self.source = source
        self.info = info

    def fingerprint(self) -> str:
        funcs = [
            [str(sym), name, sorted([d, g, r] for (d, g), r in f.exponents.items())]
            for sym, name, f in self.variables
        ]
        return json.dumps([funcs, str(self.poly), self.level])


class Group:
    """A group heading: the functions defined there and the identities under it."""

    def __init__(self, key, title, plain, N, H, functions, identities, **info):
        self.key = key
        self.title = title  # LaTeX, or None for no heading
        self.plain = plain
        self.N = N
        self.H = H  # list of residues; [] is Gamma_1(N)
        self.functions = functions  # list of (latex name, quotient)
        self.identities = identities
        self.info = info


def sanitize(key: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "-", key).strip("-")


def units(N):
    return [a for a in range(1, N) if math.gcd(a, N) == 1]


def monomial_poly(s, X, Y):
    """The polynomial of a test string in u, v, with u -> X and v -> Y."""
    return sympy.sympify(s).subs({u: X, v: Y}, simultaneous=True)


def modular_equation(ident, t, p, level, source, equation, name="t", **info):
    """P(t(tau), t(p tau)) = 0, with the test's string for P in u and v."""
    T = ge.dilate(t, p)
    variables = [(u, "u", t), (v, "v", T)]
    poly = sympy.sympify(equation)
    return Identity(
        ident, "modeq", variables, poly, level, source, fname=name, p=p, **info
    )


def subsections():
    """The document: a list of subsections, each a dict with its groups."""
    subs = []

    # -- 1. Levels 7, 9, 11, 13 ----------------------------------------------
    descriptions = {
        7: r"This is a Hauptmodul for $\Gamma_1(7)$; it is the function $h$ of"
        r" Duke~\cite{Duke}.",
        9: r"This is a Hauptmodul for $\Gamma_1(9)$; in the notation of"
        r" Cooper~\cite[Ch.~9, Ex.~2]{Cooper} it is $\alpha^2\beta$.",
        11: None,
        13: r"This is a Hauptmodul for $\Gamma_H(13)$ with $H=\{\pm1,\pm5\}$, that is,"
        r" of the quotient $X_1(13)/\langle 5\rangle$.",
    }
    literature = {
        7: "LIT_CHECKED",
        9: "LIT_CHECKED",
        11: r"The literature for this level has not been checked.",
        13: r"This equation is not in Cooper~\cite{Cooper}; Cooper and"
        r" Ye~\cite{CooperYe2014,CooperYe2015} and Bruin, Derickx and"
        r" Stoll~\cite{BDS} treat other quotients of $X_1(13)$.",
    }
    for N in (7, 9, 11, 13):
        t = ge.FUNCTIONS[N][0]
        H = [] if N != 13 else sorted(gammaH_group(13, [5]))
        idents = []
        for (level, p), s in sorted(ge.MODULAR_EQUATIONS.items()):
            if level != N:
                continue
            idt = modular_equation(
                f"level{N}deg{p}",
                t,
                p,
                N * p,
                "tests/test_generalized_eta.py::test_modular_equations",
                s,
            )
            idents.append(idt)
        extra = []
        if N == 9:
            extra.append(
                r"The equation of degree $2$ is also proved, in the variable"
                r" $t-1=\eta_{9,4}^2/(\eta_{9,1}\eta_{9,2})$, as the worked example of"
                r" the library's README; it is"
                r" Theorem~\ref{thm:level9deg2} after the substitution."
            )
        subs.append(
            dict(
                key=f"level{N}",
                title=f"Level ${N}$",
                plain=f"Level {N}",
                intro=None,
                groups=[
                    Group(
                        f"level{N}",
                        None,
                        None,
                        N,
                        H,
                        [("t", t)],
                        idents,
                        description=descriptions[N],
                        hauptmodul=N != 11,
                        section1=True,
                    )
                ],
                literature=literature[N],
                extra=extra,
            )
        )

    # -- 2. Triple covers ----------------------------------------------------
    idents, funcs = [], []
    for N in sorted(ge.TRIPLE_COVERS):
        t, r = ge.TRIPLE_COVERS[N]
        a = 2 * r - 2
        xN = GeneralizedEtaQuotient({N: r, 1: -r})
        # The terms of tests/test_generalized_eta.py::test_triple_covers_of_x0.
        terms = [(1, (3, 1)), (-(a + 2), (2, 1)), (a - 1, (1, 1)), (1, (0, 1))]
        terms += [(-1, (2, 0)), (1, (1, 0))]
        ts, xs = SYM["t"], SYM["x"]
        poly = sum(c * ts**i * xs**j for c, (i, j) in terms)
        name = f"x_{{{N}}}" if N > 9 else f"x_{N}"
        idents.append(
            Identity(
                f"cover{N}",
                "cover",
                [(ts, "t", t), (xs, name, xN)],
                poly,
                N,
                "tests/test_generalized_eta.py::test_triple_covers_of_x0",
                N=N,
                r=r,
                a=a,
            )
        )
        funcs.append((name, xN))
    subs.append(
        dict(
            key="covers",
            title=r"Triple covers of $X_0(7)$, $X_0(9)$ and $X_0(13)$",
            plain="The cyclic triple covers of X0(7), X0(9) and X0(13)",
            intro=None,
            groups=[
                Group("covers", None, None, None, None, funcs, idents, covers=True)
            ],
            literature="LIT_COVERS",
            extra=["COVERS_REMARK"],
        )
    )

    # -- 3. Intermediate groups ----------------------------------------------
    remarks3 = {
        (13, 6): r"Here $t=1/R$ with Cooper and Ye's level $13$ function"
        r" $R(q)$~\cite{CooperYe2015}.",
        (13, 4): r"Here $t$ is the function of Section~\ref{sub:level13}.",
        (19, 6): r"$X_H(19)$ is the cyclic triple cover of $X_0(19)$.",
    }
    status3 = {
        (13, 6): r"These equations follow from Lemmas~3.4 and~3.5 of Cooper and"
        r" Ye~\cite{CooperYe2014}, the modular equations of degrees $2$ and $3$ for"
        r" the Hauptmodul $F=1/R-3-R=t-3-1/t$ of $\Gamma_0(13)$: substituting for"
        r" $F$ factors each, and the equations above are the factors that"
        r" vanish. Lee and"
        r" Park~\cite{LeePark2016} are likely to list them in $t$ itself.",
    }
    groups = []
    for key in sorted(gh.FUNCTIONS):
        N, size = key
        H = sorted(gammaH_group(N, gh.GENERATORS[key]))
        t = gh.FUNCTIONS[key]
        functions = [("t", t)]
        idents = []
        slug = f"gh{N}-{size}"
        for N2, size2, t_exp, f_exp, rel in gh.RELATIONS:
            if (N2, size2) != key:
                continue
            x, y = GeneralizedEtaQuotient(t_exp), GeneralizedEtaQuotient(f_exp)
            assert x == t, "the relation's first function is the group's t"
            functions.append(("y", y))
            idents.append(
                Identity(
                    f"{slug}-model",
                    "model",
                    [(SYM["t"], "t", t), (SYM["y"], "y", y)],
                    monomial_poly(rel, SYM["t"], SYM["y"]),
                    N,
                    "tests/test_gammaH.py::test_relations_on_genus_one_curves",
                )
            )
        for (N2, size2, p), s in sorted(gh.MODULAR_EQUATIONS.items()):
            if (N2, size2) != key:
                continue
            idt = modular_equation(
                f"{slug}-deg{p}",
                t,
                p,
                N * p,
                "tests/test_gammaH.py::test_modular_equations_on_intermediate_groups",
                s,
            )
            idents.append(idt)
        hs = pm_set(N, H)
        groups.append(
            Group(
                slug,
                rf"$\Gamma_H({N})$, $H={hs}$",
                f"Gamma_H({N}), H = {plain_pm(N, H)}",
                N,
                H,
                functions,
                idents,
                remark=remarks3.get(key),
                literature=status3.get(
                    key,
                    r"These identities are not in the sources named in"
                    r" Section~\ref{sub:level7}; they were not searched for"
                    r" specifically.",
                ),
                index_in_gamma0=True,
            )
        )
    subs.append(
        dict(
            key="intermediate",
            title=r"Groups strictly between $\Gamma_1(N)$ and $\Gamma_0(N)$",
            plain="Groups strictly between Gamma1(N) and Gamma0(N)",
            intro="INTERMEDIATE_INTRO",
            groups=groups,
            literature=None,
            extra=[],
        )
    )

    # -- 4. Genus 2 -----------------------------------------------------------
    groups = []
    for N in sorted(set(g2.MODELS) | set(g2.MODULAR_EQUATIONS)):
        H = sorted(g2.group(N))
        functions, idents = [], []
        prefix = "Gamma_1" if not H else "Gamma_0"
        slug = f"g2-{N}"
        xname = None
        if N in g2.MODELS:
            x, y, rel = g2.MODELS[N]
            functions += [("x", x), ("y", y)]
            idents.append(
                Identity(
                    f"{slug}-model",
                    "model",
                    [(SYM["x"], "x", x), (SYM["y"], "y", y)],
                    monomial_poly(rel, SYM["x"], SYM["y"]),
                    N,
                    "tests/test_genus2.py::test_models_of_genus_2_curves",
                )
            )
            xname = ("x", x)
        if N in g2.MODULAR_EQUATIONS:
            x, s = g2.MODULAR_EQUATIONS[N]
            name = "x" if xname is None or xname[1] == x else "z"
            if xname is None or xname[1] != x:
                functions.append((name, x))
            idt = modular_equation(
                f"{slug}-deg2",
                x,
                2,
                2 * N,
                "tests/test_genus2.py::test_degree_2_modular_equations_on_genus_2_groups",
                s,
                name=name,
            )
            idents.append(idt)
        groups.append(
            Group(
                slug,
                rf"$\{prefix}({N})$",
                f"{prefix.replace('_', '')}({N})",
                N,
                H,
                functions,
                idents,
            )
        )
    subs.append(
        dict(
            key="genus2",
            title="Groups of genus $2$",
            plain="Groups of genus 2",
            intro="GENUS2_INTRO",
            groups=groups,
            literature=r"Theorems~\ref{thm:g2-26-model} and~\ref{thm:g2-50-model} are"
            r" Ramanujan's $P$--$Q$ identities, Entries~57 and~58 of Chapter~25 of his"
            r" second notebook~\cite{BerndtIV}. In Entry~57, with"
            r" $P=J_1/(q^{1/2}J_{13})$ and $Q=J_2/(qJ_{26})$, we have"
            r" $x=(Q/P)^2$ and $y=Q^2$; in Entry~58 after $q\mapsto q^5$, with"
            r" $P=J_1/(qJ_{25})$ and $Q=J_2/(q^2J_{50})$, we have $x=Q/P$"
            r" and $y=Q$. For the other models the literature has not been checked:"
            r" hyperelliptic models of"
            r" $X_0(N)$ built from eta quotients are classical (for example"
            r" Gonz\'alez~\cite{Gonzalez}), and $X_1(13)$, $X_1(16)$, $X_1(18)$ have"
            r" standard models (Sutherland~\cite{Sutherland}), but the forms above"
            r" may still differ from published ones.",
            extra=["GENUS2_REMARK"],
        )
    )

    # -- 5. Genus 3 to 7 -----------------------------------------------------
    def order_key(key):
        N, H, genus, kind, low = g37.GROUPS[key]
        rank = 0 if kind == "Gamma_H" and not low else 1 if kind == "Gamma_H" else 2
        rank = rank if kind != "Gamma0" else 3
        return (rank, N, key)

    groups = []
    for key in sorted(g37.GROUPS, key=order_key):
        N, H, genus = g37.group_H(key)
        kind, low = g37.GROUPS[key][3], g37.GROUPS[key][4]
        groups.append(
            groups_from_tables(
                "g37",
                key,
                N,
                sorted(H),
                genus,
                kind,
                low,
                g37,
                "tests/test_genus3to7.py",
            )
        )
    subs.append(
        dict(
            key="genus3to7",
            title="Groups of genus $3$ to $7$",
            plain="Groups of genus 3 to 7",
            intro="GENUS37_INTRO",
            groups=groups,
            literature=r"The literature has not been checked: models of $X_0(N)$ and"
            r" $X_1(N)$ from eta quotients are classical in form, the correspondence"
            r" curves $\Gamma_{H'}(M)\cap\Gamma_0(N)$ carry modular equations of"
            r" lower-level functions, and the primitive groups at levels $24$, $25$,"
            r" $28$ and $29$ are the least likely to have been treated.",
            extra=[],
        )
    )

    # -- 6 and 7. Least degrees ----------------------------------------------
    for mod, tag, title, plain, lit in (
        (
            g8,
            "g8",
            "Least degrees of eta quotients on primitive groups",
            "Least degrees of eta quotients on primitive groups",
            r"The literature has not been checked: gonalities of $X_0(N)$, $X_1(N)$"
            r" and some intermediate curves are known (Abramovich~\cite{Abramovich},"
            r" Najman and Orli\'c~\cite{NajmanOrlic}, Derickx and van"
            r" Hoeij~\cite{DerickxvanHoeij}), but the least degree of an eta quotient"
            r" only bounds the gonality from above.",
        ),
        (
            g8np,
            "g8np",
            "Least degrees of eta quotients on non-primitive groups",
            "Least degrees of eta quotients on non-primitive groups",
            r"The literature has not been checked; these curves cover the curves of"
            r" the lower levels $M$, so their eta quotients include those pulled back"
            r" from level $M$.",
        ),
    ):

        def order(k, mod=mod):
            return (mod.GROUPS[k][0], len(mod.GROUPS[k][1]), k)

        groups = []
        for key in sorted(mod.GROUPS, key=order):
            if key not in mod.MODELS and key not in mod.MODULAR_EQUATIONS:
                continue
            N, H, genus = mod.GROUPS[key][:3]
            low = mod.GROUPS[key][5] if len(mod.GROUPS[key]) > 5 else None
            groups.append(
                groups_from_tables(
                    tag,
                    key,
                    N,
                    sorted(H),
                    genus,
                    "Gamma_H",
                    low,
                    mod,
                    f"tests/{mod.__name__}.py",
                    generated=True,
                )
            )
        subs.append(
            dict(
                key=tag,
                title=title,
                plain=plain,
                intro=f"LEAST_{tag}",
                groups=groups,
                literature=lit,
                extra=[],
                least=mod,
            )
        )

    # -- 8. Known identities -------------------------------------------------
    subs.append(
        dict(
            key="known",
            title="Known identities reproduced",
            plain="Known identities reproduced",
            intro="KNOWN_INTRO",
            groups=[
                Group(
                    "known", None, None, None, None, [], known_identities(), known=True
                )
            ],
            literature=None,
            extra=["KNOWN_LIST"],
        )
    )
    return subs


def groups_from_tables(tag, key, N, H, genus, kind, low, mod, source, generated=False):
    """The group of a GROUPS entry of test_genus3to7 / test_genus8*."""
    slug = f"{tag}-{sanitize(key)}"
    functions, idents = [], []
    xf = None
    if key in mod.MODELS:
        dx, xf, dy, yf, rel = mod.MODELS[key]
        functions += [("x", xf), ("y", yf)]
        idents.append(
            Identity(
                f"{slug}-model",
                "model",
                [(SYM["x"], "x", xf), (SYM["y"], "y", yf)],
                monomial_poly(rel, SYM["x"], SYM["y"]),
                N,
                f"{source}::test_models[{key}]",
                degrees=(dx, dy),
            )
        )
    if key in mod.MODULAR_EQUATIONS:
        dx, x, eq = mod.MODULAR_EQUATIONS[key]
        name = "x" if xf is None or xf == x else "z"
        if xf is None or xf != x:
            functions.append((name, x))
        idt = modular_equation(
            f"{slug}-deg2",
            x,
            2,
            2 * N,
            f"{source}::test_degree_2_modular_equations[{key}]",
            eq,
            name=name,
        )
        idents.append(idt)
    if kind == "Gamma0":
        title, plain = (
            rf"$\Gamma_0({N})$, genus ${genus}$",
            f"Gamma0({N}), genus {genus}",
        )
    elif kind == "Gamma1":
        title, plain = (
            rf"$\Gamma_1({N})$, genus ${genus}$",
            f"Gamma1({N}), genus {genus}",
        )
    else:
        if generated:
            gs = generators(N, H)
            hs = r"\pm\langle " + ", ".join(map(str, gs)) + r"\rangle"
            title = rf"$\Gamma_H({N})$, $H={hs}$, $|H|={len(H)}$, genus ${genus}$"
            plain = f"Gamma_H({N}), H = +-<{', '.join(map(str, gs))}>, genus {genus}"
        else:
            title = rf"$\Gamma_H({N})$, $H={pm_set(N, H)}$, genus ${genus}$"
            plain = f"Gamma_H({N}), H = {plain_pm(N, H)}, genus {genus}"
        if low:
            M, Hm = low
            title += (
                rf", $\Gamma_H({N})=\Gamma_{{H'}}({M})\cap\Gamma_0({N})$ with"
                rf" $H'={pm_set(M, Hm)}$"
            )
            plain += f", = Gamma_H'({M}) cap Gamma0({N})"
        elif not generated:
            title += ", primitive"
            plain += ", primitive"
    return Group(
        slug, title, plain, N, H, functions, idents, genus=genus, lower=low, kind=kind
    )


def pm_set(N, H):
    """H as {±a, ±b, ...} with representatives at most N/2."""
    reps = sorted(h for h in set(H) if h <= N // 2 and (h == 1 or h != N - h))
    if N <= 2:
        reps = [1]
    return r"\{" + r",\allowbreak ".join(rf"\pm{h}" for h in reps) + r"\}"


def plain_pm(N, H):
    reps = sorted(h for h in set(H) if h <= N // 2)
    return "{" + ", ".join(f"+-{h}" for h in reps) + "}"


def generators(N, H):
    """A shortest list of generators of H modulo ±1, as residues at most N/2."""
    Hs = set(H)

    def span(gens):
        sub = {1, N - 1}
        while True:
            new = sub | {x * g % N for x in sub for g in gens}
            if new == sub:
                return sub
            sub = new

    reps = sorted(h for h in Hs if 1 < h <= N // 2)
    for k in range(1, len(reps) + 1):
        for gens in itertools.combinations(reps, k):
            if span(gens) == Hs:
                return list(gens)
    return []


def known_identities():
    """Identities (3), (4), (6), (7) of Hemmecke, Paule and Radu, as in the tests."""
    out = []
    a, b = SYM["a"], SYM["b"]
    G, Hs = ge.goellnitz_gordon(200)
    G2, H2 = ge.substitute(G, 2, -1).O(200), ge.substitute(Hs, 2, -1).O(200)
    q = ge.q

    # (3), Alladi: G(-q^2) - q H(-q^2) = (q; q^2) / (-q^2; q^2).
    rhs = ge.poch(1, 2) / ge.poch(2, 2, c=-1)
    (cg, g), (ch, h), (cr, r) = ge.quotients_over(32, [G2, q * H2, rhs])
    assert r == GeneralizedEtaQuotient({1: 1, 4: -1})
    out.append(
        Identity(
            "hpr3",
            "known",
            [(a, "f_1", g / r), (b, "f_2", h / r)],
            cg * a - ch * b - cr,
            None,
            "tests/test_generalized_eta.py::test_alladi_identity",
            statement="hpr3",
            rhs=r,
        )
    )
    # (4): 1/H(-q^2) - q/G(-q^2) = eta quotient.
    rhs = EtaQuotient({1: 1, 4: 1, 8: 1, 2: -1, 16: -2})
    (ca, fa), (cb, fb) = ge.quotients_over(32, [1 / H2, q / G2])
    rq = GeneralizedEtaQuotient(rhs)
    out.append(
        Identity(
            "hpr4",
            "known",
            [(a, "f_1", fa / rq), (b, "f_2", fb / rq)],
            ca * a - cb * b - 1,
            None,
            "tests/test_generalized_eta.py::test_identities_4_and_6",
            statement="hpr4",
            rhs=rq,
        )
    )
    # (6): G(-q^2) + q H(-q^2) = eta quotient.
    rhs = EtaQuotient({2: 3, 1: -1, 4: -2})
    (ca, fa), (cb, fb) = ge.quotients_over(32, [G2, q * H2])
    rq = GeneralizedEtaQuotient(rhs)
    out.append(
        Identity(
            "hpr6",
            "known",
            [(a, "f_1", fa / rq), (b, "f_2", fb / rq)],
            ca * a + cb * b - 1,
            None,
            "tests/test_generalized_eta.py::test_identities_4_and_6",
            statement="hpr6",
            rhs=rq,
        )
    )
    # (7), Chan and Huang: R(q)^2 (1 + R(q^2)) = R(q^2) (1 - R(q^2)).
    out.append(
        Identity(
            "hpr7",
            "known",
            [(a, "R(q)^2", ge.R**2), (b, "R(q^2)", ge.R2)],
            a + a * b - b + b**2,
            None,
            "tests/test_generalized_eta.py::test_chan_huang_identity",
            statement="hpr7",
        )
    )
    return out


def all_identities(subs):
    for sub in subs:
        for grp in sub["groups"]:
            yield from grp.identities


# =============================================================================
# Proofs
# =============================================================================


def fr(x) -> str:
    x = Fraction(x)
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def unfr(s) -> Fraction:
    return Fraction(s)


def cusp_str(c) -> str:
    return "inf" if c == math.inf else fr(c)


def monomials(idt):
    syms = [s for s, _, _ in idt.variables]
    poly = sympy.Poly(idt.poly, *syms)
    return {m: Fraction(int(c.p), int(c.q)) for m, c in poly.terms()}


def quotient_of(idt, m):
    f = GeneralizedEtaQuotient()
    for (_, _, g), e in zip(idt.variables, m):
        if e:
            f = f * g**e
    return f


def extended_check(idt, monos, through):
    """Whether the q-expansion of the combination vanishes through q^through.

    Computed from the series of the basic functions, not from those of the
    monomials that the prover uses: f = q^e F with F(0) != 0, and each monomial
    is q^(sum e) times a product of powers of the F, known to relative
    precision R.
    """
    funcs = [f for _, _, f in idt.variables]
    leads = [int(f.order_at_cusp(math.inf)) for f in funcs]
    shifts = {m: sum(k * e for k, e in zip(m, leads)) for m in monos}
    low = min(shifts.values())
    R = through + 1 - low
    F = [
        f.series(e + R) * QSeries([1], -e) for f, e in zip(funcs, leads)
    ]  # relative series, O(q^R)
    degs = [max(m[k] for m in monos) for k in range(len(funcs))]
    powers = []
    for Fk, d in zip(F, degs):
        p = [QSeries([1], 0, R)]
        for _ in range(d):
            p.append(p[-1] * Fk)
        powers.append(p)
    total = QSeries((), 0, through + 1)
    for m, c in monos.items():
        term = QSeries([1], 0, R)
        for k, e in enumerate(m):
            if e:
                term = term * powers[k][e]
        c = int(c) if c.denominator == 1 else c
        total = total + c * (term * QSeries([1], shifts[m]))
    total = total.O(through + 1)
    assert total.prec is not None and total.prec >= through + 1
    if total.is_zero():
        return True, None
    return False, int(total.valuation)


def prove(idt: Identity) -> dict:
    monos = monomials(idt)
    terms = [(c, quotient_of(idt, m)) for m, c in monos.items()]
    t0 = time.perf_counter()
    result = prove_gamma1_identity(terms, level=idt.level)
    t_prove = time.perf_counter() - t0

    t0 = time.perf_counter()
    L = result.level
    cusps = gamma1_cusps(L)
    widths = [gamma1_cusp_width(c, L) for c in cusps]
    index = gamma1_index(L)
    funcs = [f for _, _, f in idt.variables]
    orders = [[f.order_at_cusp(c, L) for c in cusps] for f in funcs]
    lower = [
        min(sum(e * orders[k][i] for k, e in enumerate(m)) for m in monos)
        for i in range(len(cusps))
    ]
    inf_i = cusps.index(math.inf)
    bound = -sum(lb for i, lb in enumerate(lower) if i != inf_i)
    low = lower[inf_i]
    top = math.floor(bound)
    required = int(max(top - low + 1, 0))
    count = max(MIN_CHECKED, 2 * required)
    through = int(low) + count - 1
    ok_ext, first = extended_check(idt, monos, through)
    t_check = time.perf_counter() - t0

    checks = {
        "holds": bool(result.holds),
        "widths sum to the index": sum(widths) == index,
        "divisors of the basic functions have degree 0": all(
            sum(o) == 0 for o in orders
        ),
        "lower bounds agree with the prover": all(
            result.cusp_orders[c] == lower[i] for i, c in enumerate(cusps)
        ),
        "valence bound agrees with the prover": Fraction(bound) == result.bound,
        "q-expansion vanishes through the checked exponent": ok_ext,
        "distinct monomials": len({quotient_of(idt, m) for m in monos}) == len(monos),
    }
    return {
        "fingerprint": idt.fingerprint(),
        "source": idt.source,
        "level": L,
        "index": index,
        "cusps": [cusp_str(c) for c in cusps],
        "widths": widths,
        "orders": [[fr(o) for o in row] for row in orders],
        "lower": [fr(x) for x in lower],
        "bound": fr(result.bound),
        "prover_order": result.order,
        "low": fr(low),
        "top": top,
        "required": required,
        "through": through,
        "checked": count,
        "first_nonzero_beyond": first,
        "monomials": len(monos),
        "checks": checks,
        "seconds_prove": round(t_prove, 3),
        "seconds_check": round(t_check, 3),
    }


def degree_on(f, N, H):
    orders = [f.order_at_cusp(c, N, H=H) for c in gammaH_cusps(N, H)]
    return -sum(o for o in orders if o < 0), all(o.denominator == 1 for o in orders)


def leading_and_series(f, n=9):
    lead = f.order_at_cusp(math.inf)
    if lead.denominator != 1:
        return fr(lead), None
    s = f.series(int(lead) + n)
    return fr(lead), [
        int(s[k]) if Fraction(s[k]).denominator == 1 else fr(s[k])
        for k in range(int(lead), int(lead) + n)
    ]


def group_facts(grp: Group) -> dict:
    """Facts about the functions of a group heading, computed here."""
    out = {"functions": {}}
    if grp.info.get("covers"):
        for name, f in grp.functions:
            N = int(re.sub(r"\D", "", name))
            H = units(N)
            d, integral = degree_on(f, N, H)
            out["functions"][name] = {
                "lead_series": leading_and_series(f),
                "modular": f.is_modular(N, H=H),
                "degree": fr(d),
                "genus": gammaH_genus(N, H),
                "N": N,
            }
        return out
    if grp.N is None:
        return out
    N, H = grp.N, grp.H
    out["genus"] = gammaH_genus(N, H)
    out["index"] = gammaH_index(N, H)
    out["index_in_gamma0"] = len(units(N)) // len(gammaH_group(N, H))
    for name, f in grp.functions:
        d, integral = degree_on(f, N, H)
        out["functions"][name] = {
            "lead_series": leading_and_series(f),
            "modular": f.is_modular(N, H=H),
            "degree": fr(d),
            "integral": integral,
        }
    return out


LEAST_MODULES = {"g8": g8, "g8np": g8np}


def least_keys(mod) -> list:
    def order(k):
        return (mod.GROUPS[k][0], len(mod.GROUPS[k][1]), k)

    return sorted(mod.GROUPS, key=order)


def least_row(tag, key) -> dict:
    """A row of the table of a test_genus8* module, recomputed where possible."""
    mod = LEAST_MODULES[tag]
    searched = getattr(mod, "SEARCHED", {})
    N, H, genus, least, bound = mod.GROUPS[key][:5]
    low = mod.GROUPS[key][5] if len(mod.GROUPS[key]) > 5 else None
    g = gammaH_genus(N, H)
    index = gammaH_index(N, H)
    abramovich = math.ceil(7 * index / 800)
    row = {
        "key": key,
        "N": N,
        "gens": generators(N, H),
        "size": len(H),
        "genus": g,
        "index": index,
        "abramovich": abramovich,
        "lower": [low[0], sorted(low[1])] if low else None,
        "checks": {
            "genus agrees with the test": g == genus,
            "Abramovich bound agrees with the test": abramovich == bound,
        },
    }
    if key in mod.WITNESSES:
        f = mod.WITNESSES[key]
        d, integral = degree_on(f, N, H)
        row["least"] = fr(d)
        row["checks"]["witness is modular"] = f.is_modular(N, H=H)
        row["checks"]["witness degree agrees with the test"] = d == least
        row["checks"]["witness degree at least the Abramovich bound"] = d >= abramovich
    else:
        row["least"] = None
        row["searched"] = searched[key]
    return row


def survey() -> dict:
    """Counts of groups quoted in the subsection introductions."""
    found = {g: [] for g in range(8)}
    for N in range(2, 101):
        for H in gammaH_subgroups(N):
            g = gammaH_genus(N, H)
            if g <= 7:
                found[g].append((N, len(H), len(units(N))))

    def strictly(g):
        return sorted({N for N, s, n in found[g] if 2 < s < n})

    genus2 = [
        ("Gamma1" if s <= 2 else "Gamma0" if s == n else "Gamma_H", N)
        for N, s, n in found[2]
    ]
    return {
        "genus0_intermediate_levels": strictly(0),
        "genus1_intermediate_levels": strictly(1),
        "genus2": sorted(genus2, key=lambda t: (t[0] != "Gamma1", t[1])),
        "genus3to7_count": sum(len(found[g]) for g in range(3, 8)),
    }


def _task(task):
    """One unit of work for the pool: a proof, a group heading or a table row."""
    kind = task[0]
    t0 = time.perf_counter()
    if kind == "proof":
        data = prove(IDENTITIES_BY_ID[task[1]])
        data["seconds_total"] = round(time.perf_counter() - t0, 3)
    elif kind == "group":
        data = group_facts(GROUPS_BY_KEY[task[1]])
    else:
        data = least_row(task[1], task[2])
    return task, data, time.perf_counter() - t0


GROUPS_BY_KEY: dict = {}


def _prove_one(args):
    (ident,) = args
    idt = IDENTITIES_BY_ID[ident]
    t0 = time.perf_counter()
    data = prove(idt)
    data["seconds_total"] = round(time.perf_counter() - t0, 3)
    return ident, data


IDENTITIES_BY_ID: dict = {}


def compute(subs, cache, recompute, jobs, partial=False):
    idents = list(all_identities(subs))
    IDENTITIES_BY_ID.update({i.id: i for i in idents})
    assert len(IDENTITIES_BY_ID) == len(idents), "identity ids must be unique"
    proofs = cache.get("proofs", {}) if not recompute else {}
    todo = [
        i.id
        for i in idents
        if i.id not in proofs or proofs[i.id].get("fingerprint") != i.fingerprint()
    ]

    # the slowest first, for the balance of the processes: the modularity checks
    # cost about (number of monomials) x (number of generators of Gamma_1(L))
    def cost(ident):
        idt = IDENTITIES_BY_ID[ident]
        return len(monomials(idt)) * (idt.level or 32) ** 2

    todo.sort(key=cost, reverse=True)
    t0 = time.perf_counter()
    if todo:
        print(f"proving {len(todo)} identities with {jobs} processes", flush=True)
        if jobs > 1:
            with multiprocessing.get_context("fork").Pool(jobs) as pool:
                for k, (ident, data) in enumerate(
                    pool.imap_unordered(_prove_one, [(i,) for i in todo]), 1
                ):
                    proofs[ident] = data
                    print(
                        f"  [{k}/{len(todo)}] {ident}: {data['seconds_total']} s",
                        flush=True,
                    )
                    if k % 10 == 0:  # save progress
                        CACHE.write_text(
                            json.dumps({**cache, "proofs": proofs}, indent=1)
                        )
        else:
            for k, ident in enumerate(todo, 1):
                _, data = _prove_one((ident,))
                proofs[ident] = data
                print(
                    f"  [{k}/{len(todo)}] {ident}: {data['seconds_total']} s",
                    flush=True,
                )
    wall_proofs = time.perf_counter() - t0
    if not partial:
        proofs = {i.id: proofs[i.id] for i in idents}

    facts = cache.get("groups", {}) if not recompute else {}
    least = cache.get("least", {}) if not recompute else {}
    surveyed = cache.get("survey") if not recompute else None
    t0 = time.perf_counter()
    tasks = []
    for sub in subs:
        for grp in sub["groups"]:
            GROUPS_BY_KEY[grp.key] = grp
            if grp.key not in facts:
                tasks.append(("group", grp.key))
        if "least" in sub and sub["key"] not in least:
            tag = sub["key"]
            tasks += [("least", tag, k) for k in least_keys(LEAST_MODULES[tag])]
    rows = {}
    if tasks:
        print(f"computing {len(tasks)} group headings and table rows", flush=True)
        with multiprocessing.get_context("fork").Pool(max(jobs, 1)) as pool:
            for task, value, _ in pool.imap_unordered(_task, tasks):
                if task[0] == "group":
                    facts[task[1]] = value
                else:
                    rows[task[1:]] = value
    for sub in subs:
        if "least" in sub and sub["key"] not in least:
            tag = sub["key"]
            least[tag] = [rows[tag, k] for k in least_keys(LEAST_MODULES[tag])]
    if surveyed is None:
        surveyed = survey()
    wall_facts = time.perf_counter() - t0
    timings = cache.get("timings", {}) if not recompute else {}
    if todo:
        timings["last proof run (wall, s)"] = round(wall_proofs, 1)
        timings["identities proved in last run"] = len(todo)
        timings["processes"] = jobs
    if wall_facts > 0.5:
        timings["group facts and least-degree tables (wall, s)"] = round(wall_facts, 1)
    timings["sum over identities of single-process proof time (s)"] = round(
        sum(proofs[i.id]["seconds_total"] for i in idents), 1
    )
    return {
        "proofs": proofs,
        "groups": facts,
        "least": least,
        "survey": surveyed,
        "timings": timings,
    }


# =============================================================================
# LaTeX
# =============================================================================


def word(n: int) -> str:
    return WORDS[n] if 0 <= n < len(WORDS) else str(n)


def qexp(e) -> str:
    """q^{e} for the footers and proofs (always braced)."""
    return f"q^{{{fr(e)}}}"


def sup(base: str, e) -> str:
    e = fr(e)
    if e == "1":
        return base
    return f"{base}^{e}" if len(e) == 1 else f"{base}^{{{e}}}"


def qpower(e) -> str:
    e = Fraction(e)
    if e == 0:
        return ""
    return sup("q", e)


def qarg(k: int) -> str:
    return "q" if k == 1 else sup("q", k)


def factors(f):
    """(numerator, denominator) lists of LaTeX factors of the product form."""
    num, den = [], []
    for (d, g), r in sorted(f.exponents.items()):
        if g == 0:
            base = rf"\qp{{{qarg(d)}}}{{{qarg(d)}}}"
        elif 2 * g == d:
            base, r = rf"\qp{{{qarg(g)}}}{{{qarg(d)}}}", 2 * r
        else:
            base = rf"\qp{{{qarg(g)},{qarg(d - g)}}}{{{qarg(d)}}}"
        (num if r > 0 else den).append(sup(base, abs(r)))
    return num, den


BREAK = r"\,%BR%"


def compact_factors(f):
    """(numerator, denominator) in the short notation <a>_N and J_d."""
    num, den = [], []
    for (d, g), r in sorted(f.exponents.items()):
        if g == 0:
            base = f"J_{{{d}}}"
        elif 2 * g == d:
            base, r = rf"\qp{{{qarg(g)}}}{{{qarg(d)}}}", 2 * r
        else:
            base = rf"\langle {g}\rangle_{{{d}}}"
        (num if r > 0 else den).append(sup(base, abs(r)))
    return num, den


def product_tex(f, lead) -> str:
    """The product form; long products use the short notation <a>_N, J_d."""
    num, den = factors(f)
    lead = qpower(Fraction(lead))
    if max(len(num), len(den)) > 4:
        num, den = compact_factors(f)
        if max(len(num), len(den)) > 9:
            # too wide for one fraction: a signed product that can wrap
            signed = []
            for (d, g), r in sorted(f.exponents.items()):
                if g == 0:
                    base = f"J_{{{d}}}"
                elif 2 * g == d:
                    base, r = rf"\qp{{{qarg(g)}}}{{{qarg(d)}}}", 2 * r
                else:
                    base = rf"\langle {g}\rangle_{{{d}}}"
                signed.append(sup(base, r))
            # break points are marked; wrap_products fills lines by measured width
            return (lead + r"\," if lead else "") + BREAK.join(signed)
    thin = r"\,"
    numer = thin.join(num) or "1"
    denom = thin.join(den)
    frac = rf"\frac{{{numer}}}{{{denom}}}" if den else numer
    return (lead + r"\," + "\n  " if lead else "") + frac


def series_tex(lead, coeffs) -> str:
    out = []
    for k, c in enumerate(coeffs):
        c = Fraction(c)
        if c == 0:
            continue
        n = Fraction(lead) + k
        mono = "" if n == 0 else ("q" if n == 1 else sup("q", n))
        mag = abs(c)
        if mono and mag == 1:
            body = mono
        else:
            body = fr(mag) + mono
        sign = "-" if c < 0 else "+"
        out.append((sign, body))
    s = ""
    for i, (sign, body) in enumerate(out):
        if i == 0:
            s = ("-" if sign == "-" else "") + body
        else:
            s += f" {sign} {body}"
    return s + r" + \cdots"


def collected(idt) -> str:
    """sympy's string of the polynomial, collected in the first variable."""
    X = idt.variables[0][0]
    return str(sympy.collect(idt.poly, X, sympy.factor))


def pieces(s: str, names: dict):
    """Split a sympy string into (separator, text, depth) pieces for LaTeX."""
    s = s.replace("**", "^")
    out = []
    depth = 0
    cur = ""
    sep, sep_depth = "", 0
    i = 0
    while i < len(s):
        ch = s[i]
        if ch == "(":
            depth += 1
            cur += ch
        elif ch == ")":
            depth -= 1
            cur += ch
        elif ch == " ":
            pass
        elif ch in "+-" and cur and not cur.endswith(("(", "^")):
            out.append((sep, cur, sep_depth))
            sep, sep_depth, cur = ch, depth, ""
        elif ch == "*":
            pass
        elif ch == "^":
            j = i + 1
            while j < len(s) and s[j].isdigit():
                j += 1
            e = s[i + 1 : j]
            cur += f"^{e}" if len(e) == 1 else f"^{{{e}}}"
            i = j
            continue
        elif ch.isalpha():
            cur += names[ch]
        else:
            cur += ch
        i += 1
    out.append((sep, cur, sep_depth))
    return out


def visible(text: str) -> int:
    t = re.sub(r"\\[a-zA-Z]+", "x", text)
    return len(re.sub(r"[\^{}_]", "", t))


def join_pieces(ps) -> str:
    s = ""
    for k, (sep, text, depth) in enumerate(ps):
        if k == 0:
            s = (sep if sep == "-" else "") + text
        elif depth == 0:
            s += f" {sep} {text}"
        else:
            s += f"{sep}{text}"
    return s


def join_rest(ps) -> str:
    s = ""
    for sep, text, depth in ps:
        s += f" {sep} {text}" if depth == 0 else f"{sep}{text}"
    return s


def expr_tex(expr, names) -> str:
    """A sympy expression as LaTeX, with single-letter symbols renamed."""
    return join_pieces(pieces(str(expr), names))


def latex_names(idt) -> dict:
    return {
        str(s): (name if len(name) == 1 else "{" + name + "}")
        for s, name, _ in idt.variables
    }


#: Equations whose line breaks are chosen after measuring their pieces in TeX.
POLY_REG: list = []


def poly_display(idt, rhs="0", width=66) -> str:
    """The equation P = rhs as a display; the line breaks are set later.

    Returns a placeholder. ``wrap_equations`` measures every piece in TeX and
    fills each line greedily to the text width; a break may fall inside a
    parenthesized group, so groups span lines.
    """
    ps = pieces(collected(idt), latex_names(idt))
    POLY_REG.append((ps, rhs))
    return f"%%POLY{len(POLY_REG) - 1}%%"


def _lines_tex(lines, rhs) -> str:
    if len(lines) == 1:
        return "\\[\n  " + join_pieces(lines[0]) + f" = {rhs} .\n\\]"
    out = ["  &" + join_pieces(lines[0])]
    for line in lines[1:]:
        out.append("  &\\quad " + join_rest(line).lstrip())
    return "\\begin{align*}\n" + "\\\\\n".join(out) + f" = {rhs} .\n\\end{{align*}}"


def _line_math(line, first, rhs, last) -> str:
    body = join_pieces(line) if first else "{}" + join_rest(line).lstrip()
    if not first:
        body = "\\quad " + body
    return body + (f" = {rhs} ." if last else "")


def wrap_equations(tex: str) -> str:
    """Replace each %%POLYn%% placeholder by a display filled to the text width."""
    if not POLY_REG:
        return tex
    # widths of every piece, of a binary sign between pieces, and of the tail
    texts = {t for ps, _ in POLY_REG for _, t, _ in ps}
    probes = sorted(texts | {"x", "x+x", "{}+x", "\\quad", "= 0 ."})
    W = measure(probes)
    tw = W["x"][1]
    x = W["x"][0]
    binop = W["x+x"][0] - 2 * x
    unary = W["{}+x"][0] - x
    quad = W["\\quad"][0]
    tail = W["= 0 ."][0]

    def wrap(ps, rhs, budget):
        lines, cur, used = [], [], 0.0
        for k, p in enumerate(ps):
            sep = 0.0 if not cur else binop
            if not cur and lines:
                sep = unary + quad
            if not cur and not lines and p[0] == "-":
                sep = unary
            w = W[p[1]][0] + sep
            last = k == len(ps) - 1
            extra = tail if last else 0.0
            if cur and used + w + extra > budget:
                lines.append(cur)
                cur, used = [p], W[p[1]][0] + unary + quad
                continue
            cur.append(p)
            used += w
        lines.append(cur)
        return lines

    results = {}
    for n, (ps, rhs) in enumerate(POLY_REG):
        budget = 0.97 * tw
        for _ in range(6):
            lines = wrap(ps, rhs, budget)
            maths = [
                _line_math(ln, i == 0, rhs, i == len(lines) - 1)
                for i, ln in enumerate(lines)
            ]
            got = measure(maths)
            if all(got[m] and got[m][0] <= tw for m in maths):
                break
            budget *= 0.95
        results[n] = _lines_tex(lines, rhs)
    return re.sub(r"%%POLY(\d+)%%", lambda m: results[int(m.group(1))], tex)


def num(x) -> str:
    return f"${fr(x)}$"


def cusp_tex(c: str) -> str:
    return r"$\infty$" if c == "inf" else f"${c}$"


def group_tex(level) -> str:
    return rf"$\Gamma_1({level})$"


def var_list(names):
    names = [f"${n}$" for n in names]
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


def args_of(idt) -> str:
    return ",".join(name for _, name, _ in idt.variables)


def failed(p) -> list:
    return [k for k, ok in p["checks"].items() if not ok]


def valence_expr(p) -> str:
    cusps, lower = p["cusps"], [unfr(x) for x in p["lower"]]
    terms = [-lb for c, lb in zip(cusps, lower) if c != "inf" and lb != 0]
    bound = fr(p["bound"])
    if not terms:
        return f"${bound}$"
    if len(terms) == 1:
        return f"${bound}$"
    if len(terms) <= EXPLICIT_TERMS:
        s = fr(terms[0])
        for t in terms[1:]:
            s += f"+{fr(t)}" if t > 0 else f"-{fr(-t)}"
        return f"${s} = {bound}$"
    A = sum(t for t in terms if t > 0)
    B = -sum(t for t in terms if t < 0)
    s = f"{fr(A)}-{fr(B)}" if B else fr(A)
    return f"${s} = {bound}$"


def valence_note(p, ncol) -> str:
    """For many nonzero lower bounds: what the two totals in the bound are."""
    terms = [unfr(x) for c, x in zip(p["cusps"], p["lower"]) if c != "inf" and unfr(x)]
    if len(terms) > EXPLICIT_TERMS:
        return (
            rf"\multicolumn{{{ncol}}}{{@{{}}l}}{{\quad (cusps other than $\infty$:"
            f" negative bounds ${fr(sum(t for t in terms if t < 0))}$ in all,"
            f" positive ${fr(sum(t for t in terms if t > 0))}$)}} \\\\" + "\n"
        )
    return ""


def required_text(p) -> str:
    lo, hi, n = unfr(p["low"]), p["top"], p["required"]
    if n <= 0:
        return "Required: no coefficient (0 coefficients)."
    if n == 1:
        return f"Required: the coefficient of ${qexp(lo)}$ vanishes (1 coefficient)."
    if n == 2:
        rng = f"{qexp(lo)},{qexp(hi)}"
    else:
        rng = f"{qexp(lo)},\\dots,{qexp(hi)}"
    return f"Required: the coefficients of ${rng}$ vanish ({n} coefficients)."


def table_tex_rows(idt, p) -> str:
    names = [name for _, name, _ in idt.variables]
    ncol = 3 + len(names)
    P = f"P({args_of(idt)})"
    header = ["cusp", "width"] + [rf"$\operatorname{{ord}} {n}$" for n in names]
    header.append(rf"lower bound for $\operatorname{{ord}} {P}$")
    rows = []
    for i, c in enumerate(p["cusps"]):
        row = [cusp_tex(c), num(p["widths"][i])]
        row += [num(p["orders"][k][i]) for k in range(len(names))]
        row.append(num(p["lower"][i]))
        rows.append(row)
    widths = [max(len(r[k]) for r in rows) for k in range(ncol)]
    body = []
    for r in rows:
        cells = [r[k].ljust(widths[k]) for k in range(ncol - 1)] + [
            r[-1].ljust(widths[-1])
        ]
        body.append(" & ".join(cells) + r" \\")
    bad = failed(p)
    marker = (
        rf"\multicolumn{{{ncol}}}{{@{{}}l}}{{\textbf{{[CHECK]}} failed: "
        + "; ".join(bad)
        + r".} \\"
        + "\n"
        if bad
        else ""
    )
    footer = (
        "\\midrule\n"
        rf"\multicolumn{{{ncol}}}{{@{{}}l}}{{Valence bound: a nonzero ${P}$ has order"
        rf" at most {valence_expr(p)} at $\infty$.}} \\"
        + "\n"
        + valence_note(p, ncol)
        + rf"\multicolumn{{{ncol}}}{{@{{}}l}}{{{required_text(p)}}} \\"
        + "\n"
        rf"\multicolumn{{{ncol}}}{{@{{}}l}}{{Checked: every coefficient through"
        rf" ${qexp(p['through'])}$ vanishes ({p['checked']} coefficients).}} \\"
        + "\n"
        + marker
        + "\\bottomrule\n"
    )
    caption = (
        rf"Proof data for Theorem~\ref{{thm:{idt.id}}} on {group_tex(p['level'])},"
        " which has\n"
        rf"index ${p['index']}$ in $\mathrm{{PSL}}_2(\mathbb Z)$ and"
        rf" ${len(p['cusps'])}$ cusps. Orders are in the local" + "\n"
        rf"parameter at each cusp; the widths sum to ${sum(p['widths'])}$."
    )
    colspec = "@{}l" + "r" * (ncol - 1) + "@{}"
    head = " & ".join(header) + r" \\"
    if len(rows) <= 24:
        return (
            "\\begin{table}[ht]\n\\centering\n"
            f"\\caption{{{caption}}}\n\\label{{tab:{idt.id}}}\n"
            f"\\begin{{tabular}}{{{colspec}}}\n\\toprule\n{head}\n\\midrule\n"
            + "\n".join(body)
            + "\n"
            + footer
            + "\\end{tabular}\n\\end{table}"
        )
    return (
        f"\\begin{{longtable}}{{{colspec}}}\n"
        f"\\caption{{{caption}}}\n\\label{{tab:{idt.id}}}\\\\\n"
        f"\\toprule\n{head}\n\\midrule\n\\endfirsthead\n"
        rf"\multicolumn{{{ncol}}}{{@{{}}l}}{{\emph{{Table~\ref{{tab:{idt.id}}},"
        r" continued}} \\" + "\n"
        f"\\toprule\n{head}\n\\midrule\n\\endhead\n"
        rf"\multicolumn{{{ncol}}}{{r@{{}}}}{{\emph{{continued on the next page}}}} \\"
        + "\n\\endfoot\n\\endlastfoot\n"
        + "\n".join(body)
        + "\n"
        + footer
        + "\\end{longtable}"
    )


#: Table layout: "columns" puts the cusps across the top (one column per cusp,
#: wrapped into blocks of CUSPS_PER_BLOCK); "rows" puts one cusp per row.
LAYOUT = "columns"
CUSPS_PER_BLOCK = 12


def table_tex(idt, p) -> str:
    if LAYOUT == "rows":
        return table_tex_rows(idt, p)
    return table_tex_columns(idt, p)


#: The first FULL_CAPTIONS proof tables get a full caption; later ones a short one.
FULL_CAPTIONS = 3
CAPTIONS_WRITTEN = [0]


def table_tex_columns(idt, p) -> str:
    names = [name for _, name, _ in idt.variables]
    P = f"P({args_of(idt)})"
    labels = ["cusp", "width"] + [rf"$\operatorname{{ord}} {n}$" for n in names]
    labels.append(rf"$\operatorname{{ord}} {P} \ge$")
    cusps = p["cusps"]
    # as many cusps per block as fit: cells measured in TeX at \\footnotesize size,
    # 2 x 4pt column separation; column j holds the j-th cusp of every block
    colcells = []
    for i in range(len(cusps)):
        cc = [cusp_tex(cusps[i]), num(p["widths"][i])]
        cc += [num(p["orders"][j][i]) for j in range(len(names))]
        cc.append(num(p["lower"][i]))
        colcells.append(cc)
    def key(c):
        return c[1:-1] if c.startswith("$") and c.endswith("$") else f"\\text{{{c}}}"
    allc = sorted({key(c) for cc in colcells for c in cc} | {key(l) for l in labels})
    W = measure(allc)
    tw = next(iter(W.values()))[1]
    lab_w = max(W[key(l)][0] for l in labels) * 9 / 11 + 2.5
    col_w = [max(W[key(c)][0] for c in cc) * 9 / 11 + 5 for cc in colcells]

    def table_width(kk):
        return lab_w + sum(max(col_w[j::kk]) for j in range(kk))

    k = 1
    for cap in range(1, len(cusps) + 1):
        nb = -(-len(cusps) // cap)
        kk = -(-len(cusps) // nb)
        if table_width(kk) <= tw - 12:
            k = max(k, kk)
    ncol = 1 + k
    blocks = []
    for start in range(0, len(cusps), k):
        idx = list(range(start, min(start + k, len(cusps))))
        pad = [""] * (k - len(idx))
        lines = [
            [cusp_tex(cusps[i]) for i in idx] + pad,
            [num(p["widths"][i]) for i in idx] + pad,
        ]
        lines += [[num(p["orders"][j][i]) for i in idx] + pad for j in range(len(names))]
        lines.append([num(p["lower"][i]) for i in idx] + pad)
        rows = []
        for lab, cells in zip(labels, lines):
            rows.append(" & ".join([lab] + cells) + r" \\")
        rows.insert(1, r"\midrule")
        blocks.append("\n".join(rows))
    body = "\n\\midrule\n".join(blocks)
    bad = failed(p)
    notes = [
        rf"Valence bound: a nonzero ${P}$ has order at most {valence_expr(p)} at $\infty$."
    ]
    vn = valence_note(p, 1)
    if vn:
        notes.append(re.sub(r"^\\multicolumn\{1\}\{@\{\}l\}\{(.*)\} \\\\\n?$", r"\1", vn.strip()))
    notes.append(required_text(p))
    notes.append(
        rf"Checked: every coefficient through ${qexp(p['through'])}$ vanishes"
        rf" ({p['checked']} coefficients)."
    )
    if CAPTIONS_WRITTEN[0] >= FULL_CAPTIONS:
        # after the first tables: one line with the same numbers
        lo, hi = unfr(p["low"]), p["top"]
        req = (
            f"${qexp(lo)},\\dots,{qexp(hi)}$ ({p['required']})"
            if p["required"] > 1
            else f"${qexp(lo)}$ (1)"
        )
        notes = [
            rf"Valence bound ${fr(p['bound'])}$; required {req};"
            rf" checked through ${qexp(p['through'])}$ ({p['checked']})."
        ]
    if bad:
        notes.append(r"\textbf{[CHECK]} failed: " + "; ".join(bad) + ".")
    # set below the table, so long lines do not widen its last column
    footer_block = (
        "\\par\\nopagebreak\\smallskip\n\\begin{tabular}{@{}l@{}}\n"
        + " \\\\\n".join(notes)
        + "\n\\end{tabular}\n"
    )
    CAPTIONS_WRITTEN[0] += 1
    if CAPTIONS_WRITTEN[0] <= FULL_CAPTIONS:
        caption = (
            rf"Proof data for Theorem~\ref{{thm:{idt.id}}} on {group_tex(p['level'])},"
            " which has\n"
            rf"index ${p['index']}$ in $\mathrm{{PSL}}_2(\mathbb Z)$ and"
            rf" ${len(cusps)}$ cusps. Orders are in the local" + "\n"
            rf"parameter at each cusp; the widths sum to ${sum(p['widths'])}$."
        )
    else:
        caption = (
            rf"Theorem~\ref{{thm:{idt.id}}}; {group_tex(p['level'])}, index"
            rf" ${p['index']}$, ${len(cusps)}$ cusps."
        )
    colspec = "@{}l" + "r" * k + "@{}"
    # every proof table is a longtable: it never floats, so the tables stay in
    # order and cannot overfill a page; the notes are set below it, so long
    # notes do not widen its last column
    return (
        "{\\footnotesize\\setlength{\\tabcolsep}{2.5pt}\n"
        f"\\begin{{longtable}}{{{colspec}}}\n"
        f"\\caption{{{caption}}}\n\\label{{tab:{idt.id}}}\\\\\n"
        "\\toprule\n\\endfirsthead\n"
        rf"\multicolumn{{{ncol}}}{{@{{}}l}}{{\emph{{Table~\ref{{tab:{idt.id}}},"
        r" continued}} \\" + "\n"
        "\\toprule\n\\endhead\n"
        rf"\multicolumn{{{ncol}}}{{r@{{}}}}{{\emph{{continued on the next page}}}} \\"
        + "\n\\endfoot\n\\endlastfoot\n"
        + body
        + "\n\\bottomrule\n\\end{longtable}\n"
        + "\\vspace{-\\LTpost}\\begin{center}\n"
        + footer_block.replace("\\par\\nopagebreak\\smallskip\n", "")
        + "\\end{center}\n}"
    )


#: The first FULL_PROOFS proofs are written out in full; later ones are abbreviated.
FULL_PROOFS = 3
PROOFS_WRITTEN = [0]


def proof_tex(idt, p, lhs=None) -> str:
    names = [name for _, name, _ in idt.variables]
    P = f"P({args_of(idt)})"
    mono = "".join(
        f"{n}^{'ij'[k]}" if len(n) == 1 else f"{{{n}}}^{'ij'[k]}"
        for k, n in enumerate(names)
    )
    lhs = lhs or f"the left-hand side ${P}$"
    n = p["monomials"]
    bound = fr(p["bound"])
    PROOFS_WRITTEN[0] += 1
    if PROOFS_WRITTEN[0] > FULL_PROOFS:
        text = (
            f"The {word(n)} monomials ${mono}$ are modular functions on"
            f" {group_tex(p['level'])}. By Table~\\ref{{tab:{idt.id}}}, a nonzero"
            f" ${P}$ has order at most ${bound}$ at $\\infty$."
        )
        bad = failed(p)
        if bad:
            text += "\n\\textbf{[CHECK]} Failed checks: " + "; ".join(bad) + "."
        return "\\begin{proof}\n" + text + "\n\\end{proof}"
    text = (
        f"Each of the {word(n)} monomials ${mono}$ is a modular function on"
        f" {group_tex(p['level'])}.\n"
        f"Table~\\ref{{tab:{idt.id}}} lists, at each cusp, the orders of "
        f"{var_list(names)} and the\n"
        f"resulting lower bound for the order of {lhs}. By the valence\n"
        f"formula, a nonzero ${P}$ would have order at most ${bound}$ at $\\infty$."
        f" Every\ncoefficient of its $q$-expansion through ${qexp(p['top'])}$ is $0$,"
        f" so ${P}=0$."
    )
    bad = failed(p)
    if bad:
        text += "\n\\textbf{[CHECK]} Failed checks: " + "; ".join(bad) + "."
    return "\\begin{proof}\n" + text + "\n\\end{proof}"


def definitions_tex(grp: Group, facts: dict, first: bool) -> str:
    """Define the functions of a group: product form and first terms."""
    if not grp.functions:
        return ""
    F = facts["functions"]
    if grp.info.get("section1"):
        name, f = grp.functions[0]
        lead, coeffs = F[name]["lead_series"]
        start = (
            "Let $q = e^{2\\pi i\\tau}$ with $\\tau$ in the upper half-plane, and let\n"
            if first
            else "Let\n"
        )
        out = (
            start
            + "\\[\n  t(\\tau) = "
            + product_tex(f, lead)
            + "\n  = "
            + series_tex(lead, coeffs)
            + " .\n\\]\n"
        )
        g = facts["genus"]
        d = F[name]["degree"]
        desc = grp.info["description"]
        check = ""
        if grp.info["hauptmodul"] and not (g == 0 and d == "1" and F[name]["modular"]):
            check = " \\textbf{[CHECK]}"
        if desc is None:
            desc = (
                f"It is a modular function of degree ${d}$ on $\\Gamma_1({grp.N})$,"
                f" which has genus ${g}$."
            )
            if not F[name]["modular"]:
                check = " \\textbf{[CHECK]}"
        return out + desc + check
    entries = []
    for name, f in grp.functions:
        lead, coeffs = F[name]["lead_series"]
        prod = product_tex(f, lead).replace("\n  ", "")
        entries.append(
            f"  {name}(\\tau) &= {prod}\\\\\n  &= {series_tex(lead, coeffs)}"
        )
    disp = "\\begin{align*}\n" + ",\\\\\n".join(entries) + ".\n\\end{align*}\n"
    if grp.info.get("covers"):
        parts = []
        for name, f in grp.functions:
            N = F[name]["N"]
            ok = (
                F[name]["modular"]
                and F[name]["degree"] == "1"
                and F[name]["genus"] == 0
            )
            parts.append(
                f"${name}$ is a Hauptmodul for $\\Gamma_0({N})$"
                + ("" if ok else " \\textbf{[CHECK]}")
            )
        Ns = [i.info["N"] for i in grp.identities]
        rs = [i.info["r"] for i in grp.identities]
        intro = (
            f"For $N = {', '.join(map(str, Ns))}$ let"
            " $x_N = (\\eta(N\\tau)/\\eta(\\tau))^r$ with"
            f" $r = {', '.join(map(str, rs))}$ respectively:\n"
        )
        return (
            intro
            + disp
            + "; ".join(parts)
            + (
                ". Let $t$ denote the function of level $N$ defined in"
                " Sections~\\ref{sub:level7}, \\ref{sub:level9} and \\ref{sub:level13}."
            )
        )
    names = [n for n, _ in grp.functions]
    degs = [F[n]["degree"] for n in names]
    bad = [n for n in names if not F[n]["modular"]]
    group = (
        "$\\Gamma_1(%d)$" % grp.N
        if not grp.H or len(grp.H) <= 2
        else (
            "$\\Gamma_0(%d)$" % grp.N
            if len(grp.H) == len(units(grp.N))
            else "$\\Gamma_H(%d)$" % grp.N
        )
    )
    if len(names) == 1:
        sent = f"On {group}, ${names[0]}$ is a modular function of degree ${degs[0]}$."
    else:
        sent = (
            f"On {group}, {var_list(names)} are modular functions of degrees"
            f" {var_list(degs)}."
        )
    for idt in grp.identities:
        if "degrees" in idt.info:
            dx, dy = idt.info["degrees"]
            if (F["x"]["degree"], F["y"]["degree"]) != (fr(dx), fr(dy)):
                sent += " \\textbf{[CHECK]} (degrees differ from the test)"
    if bad:
        sent += " \\textbf{[CHECK]} (not modular: " + ", ".join(bad) + ")"
    extra = ""
    if "genus" in facts and grp.info.get("genus") is not None:
        if facts["genus"] != grp.info["genus"]:
            extra = " \\textbf{[CHECK]} (genus differs from the test)"
    if grp.info.get("index_in_gamma0"):
        extra += (
            f" The group has index ${facts['index_in_gamma0']}$ in"
            f" $\\Gamma_0({grp.N})$ and genus ${facts['genus']}$."
        )
    if grp.info.get("remark"):
        extra += " " + grp.info["remark"]
    return "Let\n" + disp + sent + extra


def theorem_tex(idt, p) -> str:
    if idt.kind == "modeq":
        name = idt.info["fname"]
        pt = "2\\tau" if idt.info["p"] == 2 else f"{idt.info['p']}\\tau"
        head = f"Let $u = {name}(\\tau)$ and $v = {name}({pt})$. Then\n"
        body = poly_display(idt)
    elif idt.kind == "model":
        a, b = [n for _, n, _ in idt.variables]
        head = f"The functions ${a}$ and ${b}$ satisfy\n"
        body = poly_display(idt)
    elif idt.kind == "cover":
        N, a = idt.info["N"], idt.info["a"]
        ts = sympy.Symbol("t")
        D = sympy.expand(ts**3 - (a + 2) * ts**2 + (a - 1) * ts + 1)
        Dt = tidy_poly(D)
        name = idt.variables[1][1]
        head = (
            f"Let $t$ be the function of Section~\\ref{{sub:level{N}}}. Then\n"
            f"\\[\n  {name} = \\frac{{t(t-1)}}{{{Dt}}} .\n\\]\n"
        )
        return "\\begin{theorem}\\label{thm:%s}\n%s\\end{theorem}" % (idt.id, head)
    else:
        who, head = KNOWN_STATEMENTS[idt.info["statement"]]
        return "\\begin{theorem}[%s]\\label{thm:%s}\n%s\n\\end{theorem}" % (
            who,
            idt.id,
            head,
        )
    return "\\begin{theorem}\\label{thm:%s}\n%s%s\n\\end{theorem}" % (
        idt.id,
        head,
        body,
    )


def tidy_poly(expr) -> str:
    return expr_tex(expr, {"t": "t", "x": "x", "u": "u", "v": "v"})


KNOWN_STATEMENTS = {
    "hpr3": (
        r"{Alladi; \cite[(3)]{HPR}}",
        r"With the G\"ollnitz--Gordon functions"
        "\n"
        r"\[ G(q) = \frac{1}{\qp{q}{q^8}\qp{q^4}{q^8}\qp{q^7}{q^8}}, \qquad"
        r" H(q) = \frac{1}{\qp{q^3}{q^8}\qp{q^4}{q^8}\qp{q^5}{q^8}}, \]"
        "\n"
        r"we have"
        "\n"
        r"\[ G(-q^2) - qH(-q^2) = \frac{\qp{q}{q^2}}{\qp{-q^2}{q^2}} . \]",
    ),
    "hpr4": (
        r"{\cite[(4)]{HPR}}",
        r"With $G$ and $H$ as in Theorem~\ref{thm:hpr3},"
        "\n"
        r"\[ \frac{1}{H(-q^2)} - \frac{q}{G(-q^2)} = \frac{\qp{q}{q}\qp{q^4}{q^4}"
        r"\qp{q^8}{q^8}}{\qp{q^2}{q^2}\qp{q^{16}}{q^{16}}^2} . \]",
    ),
    "hpr6": (
        r"{\cite[(6)]{HPR}}",
        r"With $G$ and $H$ as in Theorem~\ref{thm:hpr3},"
        "\n"
        r"\[ G(-q^2) + qH(-q^2) = \frac{\qp{q^2}{q^2}^3}{\qp{q}{q}\qp{q^4}{q^4}^2} . \]",
    ),
    "hpr7": (
        r"{Chan and Huang; \cite[(7)]{HPR}}",
        r"With the Ramanujan--G\"ollnitz--Gordon continued fraction"
        "\n"
        r"$R(q) = q^{1/2}\qp{q,q^7}{q^8}/\qp{q^3,q^5}{q^8}$,"
        "\n"
        r"\[ R(q)^2\bigl(1+R(q^2)\bigr) = R(q^2)\bigl(1-R(q^2)\bigr) . \]",
    ),
}


def known_proof_tex(idt, p, facts) -> str:
    rhs_names = {
        "hpr3": r"\qp{q}{q}/\qp{q^4}{q^4}",
        "hpr4": r"\qp{q}{q}\qp{q^4}{q^4}\qp{q^8}{q^8}/(\qp{q^2}{q^2}\qp{q^{16}}{q^{16}}^2)",
        "hpr6": r"\qp{q^2}{q^2}^3/(\qp{q}{q}\qp{q^4}{q^4}^2)",
    }
    names = [n for _, n, _ in idt.variables]
    if idt.id == "hpr7":
        lhs = r"$P(R(q)^2,R(q^2)) = R(q)^2 + R(q)^2R(q^2) - R(q^2) + R(q^2)^2$"
        intro = ""
    else:
        rhs = idt.info["rhs"]
        stated = {
            "hpr3": GeneralizedEtaQuotient({1: 1, 4: -1}),
            "hpr4": GeneralizedEtaQuotient({1: 1, 4: 1, 8: 1, 2: -1, 16: -2}),
            "hpr6": GeneralizedEtaQuotient({2: 3, 1: -1, 4: -2}),
        }[idt.id]
        assert rhs == stated, "the right-hand side is the one stated"
        f1, f2 = idt.variables[0][2], idt.variables[1][2]
        intro = (
            "Divide by the right-hand side, which is"
            f" ${rhs_names[idt.id]}$. The identity becomes\n"
            f"$P(f_1,f_2) = {expr_tex(idt.poly, {'a': 'f_1', 'b': 'f_2'})} = 0$"
            " with\n"
            "\\begin{align*}\n"
            f"  f_1 &= {product_tex(f1, f1.order_at_cusp(math.inf)).replace(chr(10) + '  ', '')},\\\\\n"
            f"  f_2 &= {product_tex(f2, f2.order_at_cusp(math.inf)).replace(chr(10) + '  ', '')},\n"
            "\\end{align*}\n"
            "the quotients that the library's \\texttt{from\\_series} finds for the terms.\n"
        )
        lhs = "$P(f_1,f_2)$"
    proof = proof_tex(idt, p, lhs=lhs)
    proof = proof.replace(
        "monomials $"
        + "".join(
            f"{n}^{'ij'[k]}" if len(n) == 1 else f"{{{n}}}^{'ij'[k]}"
            for k, n in enumerate(names)
        )
        + "$",
        "terms",
    )
    if intro:
        proof = proof.replace("\\begin{proof}\n", "\\begin{proof}\n" + intro)
    return proof


LIT_SOURCES = (
    r"Cooper~\cite{Cooper}, Berndt~\cite{Berndt}, Evans~\cite{Evans},"
    r" Duke~\cite{Duke} or Liu~\cite{Liu}"
)


def literature_tex(key) -> str:
    if key == "LIT_CHECKED":
        return (
            "These equations are not in " + LIT_SOURCES + ", which were checked; this"
            " is not a claim of novelty."
        )
    if key == "LIT_CHECKED_BDS":
        return (
            "These identities are not in " + LIT_SOURCES + ", nor in Bruin, Derickx"
            " and Stoll~\\cite{BDS}, which were checked; this is not a claim of"
            " novelty."
        )
    if key == "LIT_COVERS":
        return (
            "Theorems~\\ref{thm:cover7} and~\\ref{thm:cover9} are known."
            " Theorem~\\ref{thm:cover7} is (4.24) of Elkies~\\cite{Elkies}, whose"
            " coordinate $d$ on $X_1(7)$ has the $q$-expansion of $t$. Both appear in"
            " the proof of Corollary~4.3 of Kim and Koo~\\cite{KimKoo}, for Hauptmoduln"
            " of $\\Gamma_1(7)$ and $\\Gamma_1(9)$ whose $q$-expansions are those of"
            " $t-3$ and $t-2$. Theorem~\\ref{thm:cover13} follows in a few lines from"
            " Entry~8(i) of Chapter~20 of Berndt~\\cite{Berndt} and Theorem~7.1 of"
            " Evans~\\cite{Evans}, but we did not find it stated in these sources, in"
            " Cooper~\\cite{Cooper}, Duke~\\cite{Duke} or Liu~\\cite{Liu}, or in Bruin,"
            " Derickx and Stoll~\\cite{BDS}."
        )
    return key


def covers_remark(subs) -> str:
    """The family of degree 2 equations and Shanks' cubic, checked here."""
    s_, a_ = sympy.symbols("s a")
    ok = True
    refs = []
    for N in sorted(ge.TRIPLE_COVERS):
        t, r = ge.TRIPLE_COVERS[N]
        a = 2 * r - 2
        family = (
            u**3 * (v - 1) ** 2
            - u**2 * (a * v**2 - a * v + 1)
            - u * v * (v**2 - a * v + a - 3)
            - v
        )
        ok &= sympy.expand(family - sympy.sympify(ge.MODULAR_EQUATIONS[N, 2])) == 0
        X = s_ * (s_ - 1) / (s_**3 - (a + 2) * s_**2 + (a - 1) * s_ + 1)
        ok &= sympy.simplify(X.subs(s_, 1 / (1 - s_)) - X) == 0
        refs.append(f"\\ref{{thm:level{N}deg2}}")
    mark = "" if ok else " \\textbf{[CHECK]}"
    return (
        "With $a = 2r-2$ ($=6$, $4$, $2$), the denominator is"
        " $t^3-(a+2)t^2+(a-1)t+1$. It is Shanks' simplest cubic"
        " $X^3-mX^2-(m+3)X-1$ in $X=-t$, up to $m\\mapsto -m-3$, with $m=a-1$, and"
        " $x_N$ is invariant under the map $t\\mapsto 1/(1-t)$ of order $3$, the"
        " action of the diamond operators. The equations of degree $2$ of Theorems~"
        + ", ".join(refs[:-1])
        + " and "
        + refs[-1]
        + " are the cases $a=6$, $4$, $2$ of\n\\[\n"
        "  u^3(v-1)^2 - u^2(av^2-av+1) - uv(v^2-av+a-3) - v = 0 ;\n\\]\n"
        "both statements were checked by computer algebra in this run. The equations"
        " of degrees $3$ and $5$ do not follow so simple a pattern in $a$." + mark
    )


def genus2_remark() -> str:
    x, y = SYM["x"], SYM["y"]
    ok = True
    for N, (M, r, c) in ((26, (13, 2, 13)), (50, (25, 1, 5))):
        shape = x**3 * y - 2 * r * x**2 * y - c * x**2 - x * y**2 - 2 * r * x * y + y
        ok &= sympy.expand(monomial_poly(g2.MODELS[N][2], x, y) - shape) == 0
        h = GeneralizedEtaQuotient({1: r, M: -r})
        ok &= h.is_modular(M, H=units(M)) and degree_on(h, M, units(M))[0] == 1
    return (
        "The models for $\\Gamma_0(26)$ and $\\Gamma_0(50)$ have the same shape,"
        " $x^3y-2rx^2y-cx^2-xy^2-2rxy+y=0$ with $(M,r,c)=(13,2,13)$ and $(25,1,5)$, where"
        " $(\\eta(\\tau)/\\eta(M\\tau))^r$ is a Hauptmodul for $\\Gamma_0(M)$ (checked"
        " in this run)." + ("" if ok else " \\textbf{[CHECK]}")
    )


def least_table_tex_rows(rows, tag) -> str:
    lower = rows and rows[0]["lower"] is not None
    cols = "@{}rlrrrr" + ("rl" if lower else "") + "@{}"
    head = (
        r"$N$ & $H$ & $|H|$ & genus & Abramovich bound & least degree"
        + (r" & $M$ & $H'$" if lower else "")
        + r" \\"
    )
    ncol = 8 if lower else 6
    body = []
    bad = []
    for r in rows:
        gens = r"\pm\langle " + ",".join(map(str, r["gens"])) + r"\rangle"
        least = r["least"] if r["least"] is not None else f"> {r['searched']}"
        cells = [
            f"${r['N']}$",
            f"${gens}$",
            f"${r['size']}$",
            f"${r['genus']}$",
            f"${r['abramovich']}$",
            f"${least}$" + ("" if r["least"] is not None else "$^*$"),
        ]
        if lower:
            M, Hm = r["lower"]
            gm = generators(M, Hm)
            hm = (
                r"\pm\langle " + ",".join(map(str, gm)) + r"\rangle"
                if gm
                else r"\{\pm1\}"
            )
            cells += [f"${M}$", f"${hm}$"]
        if not all(r["checks"].values()):
            cells[-1] += r" \textbf{[CHECK]}"
            bad.append(r["key"])
        body.append(" & ".join(cells) + r" \\")
    caption = (
        "Least degrees of eta quotients"
        + (" on the non-primitive groups" if lower else " on the primitive groups")
        + f" ({len(rows)} groups). Genus and index from the library; the Abramovich"
        " bound is $\\lceil 7[\\mathrm{PSL}_2(\\mathbb Z):\\Gamma_H(N)]/800\\rceil$; the"
        " least degree is the degree of the witness eta quotient of the tests,"
        " recomputed here."
        + (
            " For these non-primitive groups,"
            " $\\Gamma_H(N)=\\Gamma_{H'}(M)\\cap\\Gamma_0(N)$."
            if lower
            else ""
        )
        + (
            " $^*$No eta quotient of degree at most this exists (search of the tests,"
            " stopped; not rerun)."
            if any(r["least"] is None for r in rows)
            else ""
        )
    )
    return (
        f"\\begin{{longtable}}{{{cols}}}\n\\caption{{{caption}}}\\label{{tab:{tag}-least}}\\\\\n"
        f"\\toprule\n{head}\n\\midrule\n\\endfirsthead\n"
        rf"\multicolumn{{{ncol}}}{{@{{}}l}}{{\emph{{Table~\ref{{tab:{tag}-least}},"
        r" continued}} \\" + "\n"
        f"\\toprule\n{head}\n\\midrule\n\\endhead\n"
        "\\bottomrule\n\\endlastfoot\n" + "\n".join(body) + "\n\\end{longtable}"
    ), bad


GROUPS_PER_BLOCK = 8


def least_table_tex(rows, tag):
    if LAYOUT == "rows":
        return least_table_tex_rows(rows, tag)
    return least_table_tex_columns(rows, tag)


def least_table_tex_columns(rows, tag):
    """The least-degree table with one column per group, wrapped into blocks."""
    lower = bool(rows) and rows[0]["lower"] is not None
    labels = ["$N$", "$H$", "$|H|$", "genus", "Abramovich bound", "least degree"]
    if lower:
        labels += ["$M$", "$H'$"]
    cols, bad = [], []
    for r in rows:
        gens = r"\pm\langle " + ",".join(map(str, r["gens"])) + r"\rangle"
        least = r["least"] if r["least"] is not None else f"> {r['searched']}"
        cells = [
            f"${r['N']}$",
            f"${gens}$",
            f"${r['size']}$",
            f"${r['genus']}$",
            f"${r['abramovich']}$",
            f"${least}$" + ("" if r["least"] is not None else "$^*$"),
        ]
        if lower:
            M, Hm = r["lower"]
            gm = generators(M, Hm)
            hm = (
                r"\pm\langle " + ",".join(map(str, gm)) + r"\rangle"
                if gm
                else r"\{\pm1\}"
            )
            cells += [f"${M}$", f"${hm}$"]
        if not all(r["checks"].values()):
            cells[5] += r" \textbf{[CHECK]}"
            bad.append(r["key"])
        cols.append(cells)
    # as many columns per block as fit the text width (cells measured in TeX,
    # scaled to \\small, with 2 x 4pt column separation)
    cells = sorted({c for col in cols for c in col if c} | set(labels))
    W = measure([c.replace("$", "") if c.startswith("$") else f"\\text{{{c}}}" for c in cells])
    def width(c):
        key = c.replace("$", "") if c.startswith("$") else f"\\text{{{c}}}"
        return W[key][0] * 10 / 11 if W.get(key) else 0.0
    tw = next(iter(W.values()))[1]
    lab_w = max(width(l) for l in labels) + 4
    col_w = [max(width(c) for c in col) + 8 for col in cols]
    def table_width(k):
        # column j of the tabular holds the j-th group of every block
        return lab_w + sum(max(col_w[j::k]) for j in range(k))

    k = 1
    for cap in range(1, len(cols) + 1):
        nb = -(-len(cols) // cap)
        kk = -(-len(cols) // nb)  # balanced blocks
        if table_width(kk) <= tw:
            k = max(k, kk)
    ncol = 1 + k
    blocks = []
    for start in range(0, len(cols), k):
        chunk = cols[start : start + k]
        chunk = chunk + [[""] * len(labels)] * (k - len(chunk))
        lines = []
        for i, lab in enumerate(labels):
            lines.append(" & ".join([lab] + [c[i] for c in chunk]) + r" \\")
            if i == 0:
                lines.append(r"\midrule")
        blocks.append("\n".join(lines))
    caption = (
        "Least degrees of eta quotients"
        + (" on the non-primitive groups" if lower else " on the primitive groups")
        + f" ({len(rows)} groups). Genus and index from the library; the Abramovich"
        " bound is $\\lceil 7[\\mathrm{PSL}_2(\\mathbb Z):\\Gamma_H(N)]/800\\rceil$; the"
        " least degree is the degree of the witness eta quotient of the tests,"
        " recomputed here."
        + (
            " For these non-primitive groups,"
            " $\\Gamma_H(N)=\\Gamma_{H'}(M)\\cap\\Gamma_0(N)$."
            if lower
            else ""
        )
        + (
            " $^*$No eta quotient of degree at most this exists (search of the tests,"
            " stopped; not rerun)."
            if any(r["least"] is None for r in rows)
            else ""
        )
    )
    colspec = "@{}l" + "r" * k + "@{}"
    return (
        "{\\small\\setlength{\\tabcolsep}{4pt}\n"
        f"\\begin{{longtable}}{{{colspec}}}\n\\caption{{{caption}}}"
        f"\\label{{tab:{tag}-least}}\\\\\n"
        "\\toprule\n\\endfirsthead\n"
        rf"\multicolumn{{{ncol}}}{{@{{}}l}}{{\emph{{Table~\ref{{tab:{tag}-least}},"
        r" continued}} \\" + "\n"
        "\\toprule\n\\endhead\n"
        rf"\multicolumn{{{ncol}}}{{r@{{}}}}{{\emph{{continued on the next page}}}} \\"
        + "\n\\endfoot\n\\bottomrule\n\\endlastfoot\n"
        + "\n\\midrule\n".join(blocks)
        + "\n\\end{longtable}\n}"
    ), bad


def intro_tex(key, data, sub, subs) -> str:
    S = data["survey"]
    if key == "INTERMEDIATE_INTRO":
        g0 = "$, $".join(map(str, S["genus0_intermediate_levels"]))
        g1 = "$, $".join(map(str, S["genus1_intermediate_levels"]))
        return (
            "Up to level $100$, the groups $\\Gamma_H(N)$ of genus $0$ strictly between"
            f" $\\Gamma_1(N)$ and $\\Gamma_0(N)$ are at levels ${g0}$, and those of genus"
            f" $1$ at levels ${g1}$ (computed with \\texttt{{gammaH\\_subgroups}} and"
            " \\texttt{gammaH\\_genus}). The groups below are not of the form"
            " $\\Gamma_1(M)\\cap\\Gamma_0(Mp)$ or conjugate to a classical group."
            " Identities from \\texttt{tests/test\\_gammaH.py}."
        )
    if key == "GENUS2_INTRO":
        names = []
        for kind, N in S["genus2"]:
            names.append(
                {
                    "Gamma1": "\\Gamma_1(%d)",
                    "Gamma0": "\\Gamma_0(%d)",
                    "Gamma_H": "\\Gamma_H(%d)",
                }[kind]
                % N
            )
        return (
            "The groups $\\Gamma_H(N)$ of genus $2$ up to level $100$ are $"
            + "$, $".join(names)
            + "$ (computed here). $\\Gamma_0(23)$, $\\Gamma_0(29)$ and $\\Gamma_0(31)$"
            " have no eta quotient of degree at most $3$ with a pole at $\\infty$"
            " (search recorded in the tests, not rerun). In each model $x$ has degree"
            " $2$ and $y$ degree $3$. Identities from"
            " \\texttt{tests/test\\_genus2.py}."
        )
    if key == "GENUS37_INTRO":
        return (
            f"There are ${S['genus3to7_count']}$ groups $\\Gamma_H(N)$ of genus $3$ to"
            " $7$ up to level $100$ (computed here). The search of"
            " \\texttt{tests/test\\_genus3to7.py} covered eta quotients of degree at"
            " most $4$ with poles at $\\infty$ and at most one other cusp; below are"
            " the models and modular equations of degree $2$ it found that are proved"
            f" on $\\Gamma_1(L)$ with $L\\le {LARGE_LEVEL}$; the others are in the separate"
            " document. A group is called primitive when $H$ is not the full"
            " preimage of a subgroup $H'$ modulo a proper divisor $M$ of $N$;"
            " otherwise $\\Gamma_H(N)=\\Gamma_{H'}(M)\\cap\\Gamma_0(N)$. The primitive"
            " groups first, then the other intermediate groups, then $\\Gamma_1(N)$"
            " and $\\Gamma_0(N)$."
        )
    if key.startswith("LEAST_"):
        tag = key[len("LEAST_") :]
        mod = sub["least"]
        rows = data["least"][tag]
        table, bad = least_table_tex(rows, tag)
        sub.setdefault("bad_rows", []).extend(bad)
        ids = [i for g in sub["groups"] for i in g.identities]
        small = [i for i in ids if data["proofs"][i.id]["level"] <= LARGE_LEVEL]
        n_models = sum(1 for i in small if i.kind == "model")
        n_eqs = sum(1 for i in small if i.kind == "modeq")
        n_big = len(ids) - len(small)
        which = (
            "primitive intermediate groups $\\Gamma_H(N)$, $N\\le 100$, of genus at"
            " least $8$ with Abramovich bound at most $4$, together with the primitive"
            " groups of genus $4$ to $7$ at levels $31$, $33$, $37$, $40$ and $41$ that"
            " Section~\\ref{sub:genus3to7} left without functions"
            if tag == "g8"
            else "non-primitive intermediate groups $\\Gamma_H(N)$, $N\\le 100$, of"
            " genus at least $8$ with Abramovich bound at most $4$; each is"
            " $\\Gamma_{H'}(M)\\cap\\Gamma_0(N)$ for the least proper divisor $M$ of"
            " $N$ given in the table"
        )
        return (
            f"Table~\\ref{{tab:{tag}-least}} lists the {len(rows)} {which}, with the"
            " least degree of a nonconstant generalized eta quotient on each, with no"
            " restriction on its poles. These degrees are results of the search of"
            f" \\texttt{{tests/{mod.__name__.replace('_', chr(92) + '_')}.py}}: the"
            " divisors of eta quotients form a lattice, a divisor of degree $d$ has"
            " $\\ell^2$ norm at most $d\\sqrt2$, and all candidates of degree $d$ were"
            " found by enumerating short vectors after LLL, upward from the"
            " Abramovich bound. That search was not rerun here; the witnesses of the"
            " least degree were (their modularity and degree on $\\Gamma_H(N)$).\n\n"
            + table
            + "\n\nFor the groups of least degree at most $8$ there follow"
            f" {n_models} models, with $x$ of least degree and $y$ an eta quotient"
            " such that $x$ and $y$ generate the function field"
            + (f", and {n_eqs} modular equations of degree $2$ for $x$" if n_eqs else "")
            + f"; these are the identities proved on $\\Gamma_1(L)$ with"
            f" $L\\le {LARGE_LEVEL}$. The other {n_big}, including every modular equation"
            " of these groups, are in the separate document."
            if not n_eqs else
            f" such that $x$ and $y$ generate the function field, and {n_eqs} modular"
            " equations of degree $2$ for $x$; these are the identities proved on"
            f" $\\Gamma_1(L)$ with $L\\le {LARGE_LEVEL}$. The other {n_big} are in the"
            " separate document."
        )
    if key == "KNOWN_INTRO":
        return (
            "The same method reproduces known identities. Those below are proved with"
            " \\texttt{prove\\_gamma1\\_identity} in"
            " \\texttt{tests/test\\_generalized\\_eta.py}, and are given the same"
            " treatment."
        )
    raise KeyError(key)


KNOWN_LIST = r"""Other known identities reproduced, by other methods or outside the test
suite, need no tables here:
\begin{itemize}
\item $j$ as a rational function of Hauptmoduln of $\Gamma_0(9)$, $\Gamma_0(16)$,
$\Gamma_0(25)$ and $\Gamma_1(8)$, from the expansions at all cusps
(\nolinkurl{tests/test_cusp_expansions.py}, \nolinkurl{tests/test_generalized_eta.py});
\item the modular equations of degrees $2$ and $5$ for Ramanujan's $k=r(q)r^2(q^2)$
\cite[Prop.~3.6]{LeePark2020} and of degrees $3$ and $5$ for
$h=q\qp{q,q^{11}}{q^{12}}/\qp{q^5,q^7}{q^{12}}$ \cite[Thms.~3.5, 3.6]{MNDS}, found
again for $1/k$ and $1/h$ by the same search (not in the test suite);
\item Ramanujan's $\sum p(5n+4)q^n = 5\qp{q^5}{q^5}^5/\qp{q}{q}^6$ as a $U_5$
identity, and the computations of Smoot's localization proof~\cite{Smoot} on
$X_0(6)$ (\nolinkurl{tests/test_localization.py}), including a misprint in its
Corollary~3.8;
\item the computations of Banerjee and Smoot's genus $1$ localization
proof~\cite{BanerjeeSmoot} on $X_0(14)$ (\nolinkurl{tests/test_localization_genus1.py}).
\end{itemize}"""


# -- one-line displays ------------------------------------------------------------

WIDTHS = ARTICLE / "display_widths.json"
ALIGN_RE = re.compile(r"\\begin\{align\*\}\n(.*?)\n\\end\{align\*\}", re.S)


def one_line(body: str) -> str:
    """The lines of an align* body joined into one line of math."""
    parts = [ln.strip() for ln in body.split("\\\\")]
    parts = [re.sub(r"^&(\\quad)?\s*", "", ln).replace("&", "") for ln in parts]
    return " ".join(p for p in parts if p)


def measure(candidates: list[str]) -> dict:
    """Natural widths (pt) of math lines, typeset as in the article; cached."""
    import hashlib
    import subprocess
    import tempfile

    cache = json.loads(WIDTHS.read_text()) if WIDTHS.exists() else {}
    key = lambda m: hashlib.sha1(m.encode()).hexdigest()  # noqa: E731
    todo = [m for m in candidates if key(m) not in cache]
    if todo:
        main = (ARTICLE / "agentic_partition_theory.tex").read_text()
        preamble = main[: main.index("\\begin{document}")]
        lines = [preamble, "\\begin{document}", "\\newlength{\\W}"]
        for i, m in enumerate(todo):
            lines.append(f"\\settowidth{{\\W}}{{$\\displaystyle {m}$}}")
            lines.append(f"\\typeout{{WIDTH {i} \\the\\W\\space TEXT \\the\\textwidth}}")
        lines.append("\\end{document}")
        with tempfile.TemporaryDirectory() as d:
            Path(d, "m.tex").write_text("\n".join(lines))
            subprocess.run(
                ["pdflatex", "-interaction=nonstopmode", "m.tex"],
                cwd=d, capture_output=True, text=True,
            )
            log = Path(d, "m.log").read_text(errors="replace")
        for i, w, tw in re.findall(r"WIDTH (\d+) ([\d.]+)pt TEXT ([\d.]+)pt", log):
            cache[key(todo[int(i)])] = [float(w), float(tw)]
        WIDTHS.write_text(json.dumps(cache, indent=0) + "\n")
    return {m: cache.get(key(m)) for m in candidates}


def _groups(body: str) -> list[list[str]]:
    """Split an align* body into entries: a new entry starts at a line not
    beginning with '&' (for example 't(tau) &= ...')."""
    lines = [ln for ln in body.split("\\\\\n")]
    groups = []
    for ln in lines:
        if groups and ln.lstrip().startswith("&"):
            groups[-1].append(ln)
        else:
            groups.append([ln])
    return groups


def wrap_products(tex: str) -> str:
    """Fill the lines of long signed products (marked with BREAK) by measured width.

    An entry 'x(tau) &= lead f1 BREAK f2 ...\\\\ &= series' becomes lines of
    factors filled to the text width, with '= series' appended to the last line
    when it fits there.
    """
    pat = re.compile(r"^(\s*)(\S.*?&= )(.*%BR%.*?)(\\\\\n\s*&= )(.*?)$", re.M)
    entries = pat.findall(tex)
    if not entries:
        return tex
    cands = set()
    plans = []
    for indent, head, prod, _, series in entries:
        toks = prod.split(BREAK)
        plans.append((head, toks, series))
        lhs = head.replace("&", "")
        for k in range(1, len(toks) + 1):
            for start in range(0, k):
                pre = lhs if start == 0 else lhs + "\\qquad "
                cands.add(pre + r"\,".join(toks[start:k]))
                cands.add(pre + r"\,".join(toks[start:k]) + " = " + series.rstrip(",. "))
    W = measure(sorted(cands))
    tw = next(iter(W.values()))[1]

    def fits(m):
        w = W.get(m)
        return bool(w) and w[0] <= tw

    out = {}
    for (indent, head, prod, sep, series), (_, toks, _) in zip(entries, plans):
        lhs = head.replace("&", "")
        lines, start = [], 0
        while start < len(toks):
            pre = lhs if start == 0 else lhs + "\\qquad "
            k = start + 1
            while k < len(toks) and fits(pre + r"\,".join(toks[start : k + 1])):
                k += 1
            lines.append((start, k))
            start = k
        s0, k0 = lines[-1]
        pre = lhs if s0 == 0 else lhs + "\\qquad "
        tail_fits = fits(pre + r"\,".join(toks[s0:k0]) + " = " + series.rstrip(",. "))
        texts = []
        for i, (a, b) in enumerate(lines):
            body = r"\,".join(toks[a:b])
            texts.append((head if i == 0 else "&\\qquad ") + body)
        if tail_fits:
            texts[-1] += " = " + series
            new = (indent + ("\\\\\n" + indent).join(texts))
        else:
            new = (indent + ("\\\\\n" + indent).join(texts)) + sep + series
        out[(indent, head, prod, sep, series)] = new
    tex = pat.sub(lambda m: out[m.groups()], tex)
    return wrap_bare_products(tex)


def wrap_bare_products(tex: str) -> str:
    """Wrap marked products that have no series after them (one per line)."""
    lines = tex.split("\n")
    todo = [ln for ln in lines if "%BR%" in ln]
    if not todo:
        return tex
    cands, plans = set(), {}
    for ln in todo:
        indent = ln[: len(ln) - len(ln.lstrip())]
        head, rest = ln.strip().split("&= ", 1)
        m = re.match(r"(.*?)(,?\\\\|[.,])?$", rest)
        prod, suffix = m.group(1), m.group(2) or ""
        toks = prod.split(BREAK)
        plans[ln] = (indent, head + "&= ", toks, suffix)
        for k in range(1, len(toks) + 1):
            for a in range(k):
                pre = head + "= " if a == 0 else head + "= \\qquad "
                cands.add(pre + r"\,".join(toks[a:k]))
    W = measure(sorted(cands))
    tw = next(iter(W.values()))[1]
    out = []
    for ln in lines:
        if ln not in plans:
            out.append(ln)
            continue
        indent, head, toks, suffix = plans[ln]
        lhs = head.replace("&", "")
        parts, a = [], 0
        while a < len(toks):
            pre = lhs if a == 0 else lhs + "\\qquad "
            k = a + 1
            while k < len(toks) and (W.get(pre + r"\,".join(toks[a : k + 1])) or [1e9])[0] <= tw:
                k += 1
            parts.append((head if a == 0 else "&\\qquad ") + r"\,".join(toks[a:k]))
            a = k
        out.append(indent + ("\\\\\n" + indent).join(parts) + suffix)
    return "\n".join(out)


def compress_entries(tex: str) -> tuple[str, int]:
    """In multi-entry align* blocks, put each entry on one line if it fits."""
    blocks = ALIGN_RE.findall(tex)
    plans = {}
    cands = set()
    for b in blocks:
        gs = _groups(b)
        if len(gs) < 2:
            continue
        joined = []
        for g in gs:
            if len(g) == 1:
                joined.append((g, None))
                continue
            head = g[0].rstrip()
            rest = [re.sub(r"^\s*&(\\quad)?\s*=?\s*", "", ln).strip() for ln in g[1:]]
            one = head + " = " + " = ".join(rest) if all(
                ln.lstrip().startswith("&=") for ln in g[1:]
            ) else None
            if one:
                cands.add(one.replace("&", ""))
            joined.append((g, one))
        plans[b] = joined
    W = measure(sorted(cands))
    n = 0

    def sub(m):
        nonlocal n
        b = m.group(1)
        if b not in plans:
            return m.group(0)
        out = []
        for g, one in plans[b]:
            w = W.get(one.replace("&", "")) if one else None
            if one and w and w[0] <= w[1]:
                out.append(one)
                n += 1
            else:
                out.extend(g)
        return "\\begin{align*}\n" + "\\\\\n".join(out) + "\n\\end{align*}"

    return ALIGN_RE.sub(sub, tex), n


def compress_displays(tex: str, slack: float = 1.0) -> tuple[str, int]:
    """Replace each multi-line align* that fits on one line by a one-line display."""
    bodies = ALIGN_RE.findall(tex)
    cands = {b: one_line(b) for b in bodies if "\\\\" in b}
    widths = measure(sorted(set(cands.values())))
    n = 0

    def sub(m):
        nonlocal n
        b = m.group(1)
        c = cands.get(b)
        w = widths.get(c) if c else None
        if w and w[0] <= slack * w[1]:
            n += 1
            return "\\[\n  " + c + "\n\\]"
        return m.group(0)

    return ALIGN_RE.sub(sub, tex), n


def main_section_number() -> str:
    """The number of the article's modular-equations section, from its .aux
    (for the separate supplement, which cannot \\ref into the article)."""
    aux = ARTICLE / "agentic_partition_theory.aux"
    if aux.exists():
        m = re.search(r"\\newlabel\{sec:modular\}\{\{(\d+)\}", aux.read_text())
        if m:
            return m.group(1)
    return "2"


def resolve_article_refs(tex: str, own: str) -> str:
    """In the separate document, replace \\ref to labels it does not define by the
    numbers they have in the article (read from the article's .aux)."""
    aux = ARTICLE / "agentic_partition_theory.aux"
    labels = dict(re.findall(r"\\newlabel\{([^}]*)\}\{\{([^}]*)\}", aux.read_text())) if aux.exists() else {}
    defined = set(re.findall(r"\\label\{([^}]*)\}", own))

    def sub(m):
        lab = m.group(1)
        if lab in defined or lab not in labels:
            return m.group(0)
        return labels[lab] + " of the article"

    return re.sub(r"\\ref\{([^}]*)\}", sub, tex)


def bibliography_for(tex: str) -> str:
    """The article's bibitems for the keys cited in tex, as a thebibliography."""
    keys = []
    for group in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", tex):
        for k in group.split(","):
            if k.strip() not in keys:
                keys.append(k.strip())
    main = (ARTICLE / "agentic_partition_theory.tex").read_text()
    bib = main[main.index("\\begin{thebibliography}"):main.index("\\end{thebibliography}")]
    items = re.split(r"(?=\\bibitem)", bib)
    found = {re.match(r"\\bibitem(?:\[[^\]]*\])?\{([^}]*)\}", it).group(1): it.rstrip()
             for it in items if it.startswith("\\bibitem")}
    missing = [k for k in keys if k not in found]
    assert not missing, f"no bibitem for {missing}"
    return ("\\begin{thebibliography}{99}\n\n" + "\n\n".join(found[k] for k in keys)
            + "\n\n\\end{thebibliography}\n")


def render(subs, data, part="main") -> tuple[str, dict]:
    """part 'main': groups of level at most LARGE_LEVEL, for the article;
    part 'large': the groups above it, for the separate supplement."""
    large = part == "large"

    def keep_id(idt):
        # by the level L of the group Gamma_1(L) the proof runs on
        big = data["proofs"][idt.id]["level"] > LARGE_LEVEL
        return big if large else not big

    PROOFS_WRITTEN[0] = 0
    CAPTIONS_WRITTEN[0] = 0
    POLY_REG.clear()
    proofs = data["proofs"]
    out = []
    w = out.append
    supp = []
    ws = supp.append
    w("% Generated by article/make_modular_equations.py; do not edit by hand.")
    w("")
    app = "appx:tables" if large else "app:tables"
    if large:
        w(
            f"This document collects the identities of Section~{main_section_number()} of"
            " \\emph{Agentic Partition Theory -- Ego Death} whose proofs run on a group"
            f" $\\Gamma_1(L)$ with $L>{LARGE_LEVEL}$. Notation, conventions and the method"
            " are those of that section, which also contains the tables of least degrees"
            " and the other identities for the groups below."
        )
        w("")
    else:
        w(
            "Similar identities whose proofs run on a group $\\Gamma_1(L)$ with"
            f" $L>{LARGE_LEVEL}$ (<<LARGE_COUNT>> identities, on <<LARGE_GROUPS>> groups) are"
            " collected in a separate document, which is available to interested parties."
            " Below are those with $L\\le 50$."
        )
        w("")
    w(
        "The proof data for every identity, one table per identity, are collected in"
        f" Appendix~\\ref{{{app}}}. The first three proofs are written out in full;"
        " the rest give only the number of monomials, the group, and the valence bound,"
        " and in each the $q$-expansion vanishes through that bound, as recorded in its"
        " table. In long products we write"
        " $\\langle a\\rangle_N=\\qp{q^a,q^{N-a}}{q^N}$ and $J_d=\\qp{q^d}{q^d}$."
    )
    ws("% Generated by article/make_modular_equations.py; do not edit by hand.")
    ws("")
    ws(
        "In every table of this appendix the group is the one the proof runs on, $\\Gamma_1(L)$,"
        " and orders are\n"
        "in its local parameter at each cusp. The lower bound for the order of a"
        " combination at a\n"
        "cusp is the least order among its monomials. The valence bound is minus the"
        " sum of these\n"
        "lower bounds over all cusps other than $\\infty$, positive ones included,"
        " which is the\n"
        "convention of \\texttt{prove\\_gamma1\\_identity}; the proof requires the"
        " coefficients from the\n"
        "lower bound at $\\infty$ through the valence bound to vanish. Each"
        " combination was then\n"
        f"expanded further, to at least ${MIN_CHECKED}$ coefficients and at least"
        " twice the number required,\n"
        "from the series of the basic functions. All of this was recomputed by the"
        " script\n\\texttt{make\\_modular\\_equations.py} in the \\texttt{article}"
        " directory.\n"
        "We write $\\qp{a,b}{q} = \\qp{a}{q}\\qp{b}{q}$, and $\\eta_{\\delta,g}$ for"
        " the generalized\n"
        "Dedekind eta function $q^{\\delta P_2(g/\\delta)/2}\\qp{q^g,q^{\\delta-g}}"
        "{q^\\delta}$."
    )
    first = True
    counts = {}
    seen_terms = {}
    flagged = []
    nlarge, glarge = 0, 0
    for sub in subs:
        kept = [g for g in sub["groups"] if any(keep_id(i) for i in g.identities)]
        if large:
            nlarge += sum(1 for g in kept for i in g.identities if keep_id(i))
            glarge += len(kept)
        if large and not kept:
            continue
        w("")
        lab = f"subx:{sub['key']}" if large else f"sub:{sub['key']}"
        w(f"\\subsection{{{sub['title']}}}\\label{{{lab}}}")
        w("")
        if sub["intro"] and not large:
            w(intro_tex(sub["intro"], data, sub, subs))
            w("")
        n = 0
        for grp in kept:
            facts = data["groups"][grp.key]
            if grp.title:
                w(
                    f"\\subsubsection{{\\texorpdfstring{{{grp.title}}}{{{grp.plain}}}}}"
                    f"\\label{{sub:{grp.key}}}"
                )
                w("")
            d = definitions_tex(grp, facts, first)
            first = False
            if d:
                w(d)
                w("")
            for idt in [i for i in grp.identities if keep_id(i)]:
                p = proofs[idt.id]
                if failed(p):
                    flagged.append((idt.id, failed(p)))
                sig = (
                    p["level"],
                    str(sorted(monomials(idt).items())),
                    tuple(str(f) for _, _, f in idt.variables),
                )
                if sig in seen_terms and idt.kind == "modeq":
                    other = seen_terms[sig]
                    w(
                        f"The modular equation of degree ${idt.info['p']}$ for $t$ is"
                        f" Theorem~\\ref{{thm:{other}}}; its proof in"
                        f" \\texttt{{{idt.source.split('::')[0].replace('_', chr(92) + '_')}}}"
                        " was rerun with the same data."
                    )
                    w("")
                    n += 1
                    continue
                seen_terms[sig] = idt.id
                w(theorem_tex(idt, p))
                w("")
                if idt.kind == "known":
                    w(known_proof_tex(idt, p, facts))
                elif idt.kind == "cover":
                    name = idt.variables[1][1]
                    a = idt.info["a"]
                    ts = sympy.Symbol("t")
                    D = expr_tex(
                        sympy.expand(ts**3 - (a + 2) * ts**2 + (a - 1) * ts + 1),
                        {"t": "t"},
                    ).replace(" ", "")
                    lhs = f"$P(t,{name}) = {name}({D}) - t(t-1)$"
                    w(proof_tex(idt, p, lhs=lhs))
                else:
                    w(proof_tex(idt, p))
                w("")
                table = table_tex(idt, p)
                ws(table)
                ws("")
                if table.startswith("\\begin{table}"):
                    ws("\\FloatBarrier")  # keep the tables in order
                    ws("")
                n += 1
            if grp.title and grp.info.get("literature"):
                w(literature_tex(grp.info["literature"]))
                w("")
            if grp.title:
                w("\\FloatBarrier")
                w("")
        for e in ([] if large else sub["extra"]):
            if e == "COVERS_REMARK":
                w(covers_remark(subs))
            elif e == "GENUS2_REMARK":
                w(genus2_remark())
            elif e == "KNOWN_LIST":
                w(KNOWN_LIST)
            else:
                w(e)
            w("")
        if sub["literature"] and not large:
            w(literature_tex(sub["literature"]))
            w("")
        w("\\FloatBarrier")
        counts[sub["plain"]] = n
        if sub.get("bad_rows"):
            flagged.extend((k, ["least-degree row"]) for k in sub["bad_rows"])
    ws("\\FloatBarrier")
    return (
        "\n".join(out) + "\n",
        {"counts": counts, "flagged": flagged, "supp": "\n".join(supp) + "\n",
         "nlarge": nlarge, "glarge": glarge},
    )


# =============================================================================


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--recompute", action="store_true", help="rerun every proof")
    ap.add_argument(
        "--only", help="regex: render only identities matching it (testing)"
    )
    ap.add_argument("--jobs", type=int, default=max(1, multiprocessing.cpu_count() - 2))
    ap.add_argument(
        "--layout", choices=("columns", "rows"), default=LAYOUT,
        help="columns: cusps across the top (default); rows: one cusp per row",
    )
    args = ap.parse_args()
    globals()["LAYOUT"] = args.layout
    t_start = time.perf_counter()
    subs = subsections()
    if args.only:
        for sub in subs:
            for grp in sub["groups"]:
                grp.identities = [
                    i for i in grp.identities if re.search(args.only, i.id)
                ]
            sub["groups"] = [g for g in sub["groups"] if g.identities]
        subs = [sub for sub in subs if sub["groups"]]
    cache = json.loads(CACHE.read_text()) if CACHE.exists() else {}
    data = compute(subs, cache, args.recompute, args.jobs, partial=bool(args.only))
    CACHE.write_text(json.dumps(data, indent=1) + "\n")
    def finish(tex):
        tex = wrap_equations(tex)
        tex = wrap_products(tex)
        tex, ncomp = compress_displays(tex)
        tex, nent = compress_entries(tex)
        print(f"definition entries put on one line: {nent}; displays: {ncomp}")
        return tex

    OUT.parent.mkdir(exist_ok=True)
    # the groups of level above LARGE_LEVEL: a separate document
    ltex, lsum = render(subs, data, part="large")
    ltex = finish(ltex)
    own = ltex + lsum["supp"]
    LARGE_OUT.write_text(resolve_article_refs(ltex, own))
    LARGE_SUPP.write_text(resolve_article_refs(lsum["supp"], own))
    LARGE_BIB.write_text(bibliography_for(own))
    tex, summary = render(subs, data, part="main")
    tex = tex.replace("<<LARGE_COUNT>>", str(lsum["nlarge"]))
    tex = tex.replace("<<LARGE_GROUPS>>", str(lsum["glarge"]))
    OUT.write_text(finish(tex))
    SUPP.write_text(summary["supp"])
    summary["flagged"] += lsum["flagged"]
    print(f"wrote {LARGE_OUT.relative_to(ROOT)}: {lsum['nlarge']} identities on"
          f" {lsum['glarge']} groups of level above {LARGE_LEVEL}")
    total = sum(summary["counts"].values())
    print(f"wrote {OUT.relative_to(ROOT)}: {total} identities")
    for k, n in summary["counts"].items():
        print(f"  {n:4d}  {k}")
    if summary["flagged"]:
        print("FLAGGED [CHECK]:")
        for ident, why in summary["flagged"]:
            print(f"  {ident}: {why}")
    else:
        print("all checks passed")
    print(f"total run time {time.perf_counter() - t_start:.1f} s")


if __name__ == "__main__":
    main()
