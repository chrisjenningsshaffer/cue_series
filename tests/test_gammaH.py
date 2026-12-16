"""Groups Gamma_H(N) between Gamma_1(N) and Gamma_0(N), and identities on them."""

import math

import pytest
import sympy

from cue_series import (
    GeneralizedEtaQuotient,
    gamma0_cusps,
    gamma1_cusp_width,
    gamma1_cusps,
    gamma1_index,
    gammaH_cusp_width,
    gammaH_cusps,
    gammaH_genus,
    gammaH_group,
    gammaH_index,
    gammaH_subgroups,
    prove_gamma1_identity,
)
from test_generalized_eta import dilate, integer_relations

u, v = sympy.symbols("u v")

# The new intermediate groups: (N, |H|) -> generators of H (besides -1).
GENERATORS = {
    (13, 6): [4],
    (13, 4): [5],
    (17, 8): [2],
    (17, 4): [4],
    (19, 6): [7],
    (21, 6): [4],
}

# A function of least degree on each: a Hauptmodul in genus 0, degree 2 in genus 1.
FUNCTIONS = {
    (13, 6): GeneralizedEtaQuotient(
        {(13, 1): -1, (13, 2): 1, (13, 3): -1, (13, 4): -1, (13, 5): 1, (13, 6): 1}
    ),
    (13, 4): GeneralizedEtaQuotient({(13, 1): -1, (13, 4): 1, (13, 5): -1, (13, 6): 1}),
    (17, 8): GeneralizedEtaQuotient(
        {
            (17, 1): -1,
            (17, 2): -1,
            (17, 3): 1,
            (17, 4): -1,
            (17, 5): 1,
            (17, 6): 1,
            (17, 7): 1,
            (17, 8): -1,
        }
    ),
    (17, 4): GeneralizedEtaQuotient({(17, 1): -1, (17, 2): 1, (17, 4): -1, (17, 8): 1}),
    (19, 6): GeneralizedEtaQuotient(
        {(19, 1): 1, (19, 2): -1, (19, 3): -1, (19, 5): -1, (19, 7): 1, (19, 8): 1}
    ),
    (21, 6): GeneralizedEtaQuotient(
        {(21, 1): -1, (21, 2): 1, (21, 4): -1, (21, 5): -1, (21, 8): 1, (21, 10): 1}
    ),
}

# Modular equations P(t(tau), t(p*tau)) = 0 in u = t(tau), v = t(p*tau).
MODULAR_EQUATIONS = {
    (13, 6, 2): (
        "u**3*v**2 - 2*u**2*v**2 - 2*u**2*v - u**2 - u*v**3 + 2*u*v**2 - 2*u*v - v"
    ),
    (13, 6, 3): (
        "u**4 - u**3*v**3 + 3*u**3*v**2 - 3*u**3*v + 3*u**2*v**3 - "
        "3*u**2*v**2 - 3*u**2*v - 3*u*v**3 - 3*u*v**2 - u*v + v**4"
    ),
    (13, 6, 5): (
        "u**6*v**5 - 5*u**5*v**5 + 5*u**5*v**4 + 15*u**5*v**3 + 10*u**5*v**2 "
        "+ 5*u**5*v + u**5 + 10*u**4*v**5 - 30*u**4*v**4 - 45*u**4*v**3 - "
        "30*u**4*v**2 - 5*u**4*v - 15*u**3*v**5 + 45*u**3*v**4 - 45*u**3*v**2 "
        "- 15*u**3*v + 5*u**2*v**5 - 30*u**2*v**4 + 45*u**2*v**3 - "
        "30*u**2*v**2 - 10*u**2*v - u*v**6 + 5*u*v**5 - 10*u*v**4 + 15*u*v**3 "
        "- 5*u*v**2 - 5*u*v - v"
    ),
    (13, 4, 2): (
        "u**3*v**2 - 2*u**3*v + u**3 - 2*u**2*v**2 + 2*u**2*v - u**2 - u*v**3 "
        "+ 2*u*v**2 + u*v - v"
    ),
    (13, 4, 3): (
        "u**4*v**3 - 3*u**4*v**2 + 3*u**4*v - u**4 - 3*u**3*v**3 + "
        "9*u**3*v**2 - 6*u**3*v + u**3 - 6*u**2*v**2 + 3*u**2*v - u*v**4 + "
        "3*u*v**3 + u*v - v"
    ),
    (13, 4, 5): (
        "u**6 - u**5*v**5 + 5*u**5*v**4 - 5*u**5*v**3 - 5*u**5*v + "
        "5*u**4*v**5 - 25*u**4*v**4 + 25*u**4*v**3 + 15*u**4*v**2 - 5*u**4*v "
        "- 5*u**3*v**5 + 25*u**3*v**4 - 45*u**3*v**3 + 5*u**3*v + "
        "15*u**2*v**4 - 5*u*v**5 - 5*u*v**4 + 5*u*v**3 - u*v + v**6"
    ),
    (17, 8, 2): (
        "u**6 - 2*u**5*v**2 + 2*u**5*v + u**4*v**4 - 6*u**4*v**3 + "
        "14*u**4*v**2 + 2*u**4*v - 6*u**3*v**4 + 28*u**3*v**3 + 6*u**3*v**2 - "
        "2*u**2*v**5 + 14*u**2*v**4 + 6*u**2*v**3 + u**2*v**2 + 2*u*v**5 + "
        "2*u*v**4 + v**6"
    ),
    (17, 8, 3): (
        "u**8*v**6 - 12*u**7*v**6 - 15*u**7*v**5 + 3*u**7*v**4 + 2*u**7*v**3 "
        "+ 39*u**6*v**6 + 111*u**6*v**5 + 51*u**6*v**4 + 33*u**6*v**3 + "
        "39*u**6*v**2 + 12*u**6*v + u**6 - 2*u**5*v**7 - 33*u**5*v**6 - "
        "138*u**5*v**5 - 147*u**5*v**4 + 138*u**5*v**3 + 111*u**5*v**2 + "
        "15*u**5*v + 3*u**4*v**7 + 51*u**4*v**6 - 147*u**4*v**5 + "
        "212*u**4*v**4 + 147*u**4*v**3 + 51*u**4*v**2 - 3*u**4*v + "
        "15*u**3*v**7 - 111*u**3*v**6 + 138*u**3*v**5 + 147*u**3*v**4 - "
        "138*u**3*v**3 + 33*u**3*v**2 - 2*u**3*v + u**2*v**8 - 12*u**2*v**7 + "
        "39*u**2*v**6 - 33*u**2*v**5 + 51*u**2*v**4 - 111*u**2*v**3 + "
        "39*u**2*v**2 + 2*u*v**5 - 3*u*v**4 - 15*u*v**3 + 12*u*v**2 + v**2"
    ),
    (17, 4, 2): (
        "u**6*v**4 - 2*u**5*v**4 - 2*u**5*v**3 + 2*u**4*v**4 + 2*u**4*v**3 - "
        "2*u**4*v**2 - 2*u**4*v - u**4 - 2*u**3*v**5 + 2*u**3*v**4 - "
        "8*u**3*v**3 - 2*u**3*v**2 - 2*u**3*v - u**2*v**6 + 2*u**2*v**5 - "
        "2*u**2*v**4 - 2*u**2*v**3 + 2*u**2*v**2 - 2*u*v**3 + 2*u*v**2 + v**2"
    ),
    (17, 4, 3): (
        "u**8*v**3 + u**7*v**6 - u**7*v**3 - 3*u**7*v**2 - 3*u**7*v - u**7 - "
        "3*u**6*v**6 - 3*u**6*v**5 - 6*u**6*v**4 - u**6*v**3 + 3*u**6*v**2 + "
        "3*u**6*v + 3*u**5*v**6 + 6*u**5*v**5 + 7*u**5*v**4 + 15*u**5*v**3 + "
        "6*u**5*v**2 + 3*u**5*v - 2*u**4*v**7 + 3*u**4*v**6 - 12*u**4*v**5 + "
        "2*u**4*v**4 + 12*u**4*v**3 + 3*u**4*v**2 + 2*u**4*v + 3*u**3*v**7 - "
        "6*u**3*v**6 + 15*u**3*v**5 - 7*u**3*v**4 + 6*u**3*v**3 - 3*u**3*v**2 "
        "- 3*u**2*v**7 + 3*u**2*v**6 + u**2*v**5 - 6*u**2*v**4 + 3*u**2*v**3 "
        "- 3*u**2*v**2 + u*v**8 - 3*u*v**7 + 3*u*v**6 - u*v**5 - u*v**2 - "
        "v**5"
    ),
    (19, 6, 2): (
        "u**6*v**2 + u**5*v**4 + 2*u**5*v**3 + 4*u**5*v**2 - 2*u**5*v + "
        "4*u**4*v**4 + 6*u**4*v**3 - 2*u**4*v**2 - 4*u**4*v + u**4 + "
        "2*u**3*v**4 - 2*u**3*v**3 - 10*u**3*v**2 + 4*u**3*v - 3*u**2*v**4 - "
        "10*u**2*v**3 + 8*u**2*v**2 - 2*u**2*v - u*v**6 - 4*u*v**5 - 2*u*v**4 "
        "- 4*u*v**2 + v**2"
    ),
    (19, 6, 3): (
        "u**8*v**3 + u**7*v**6 + 3*u**7*v**5 + 5*u**7*v**3 + 6*u**6*v**6 + "
        "18*u**6*v**5 + 3*u**6*v**4 + 6*u**6*v**3 - 3*u**6*v**2 + 3*u**6*v - "
        "u**6 + 9*u**5*v**6 + 27*u**5*v**5 + 10*u**5*v**4 + 6*u**5*v**3 - "
        "12*u**5*v**2 + 6*u**5*v - 2*u**4*v**7 - 9*u**4*v**6 - 9*u**4*v**5 - "
        "7*u**4*v**4 + 12*u**4*v**3 + 3*u**4*v**2 - 6*u**4*v - 6*u**3*v**7 - "
        "27*u**3*v**6 - 30*u**3*v**5 - 42*u**3*v**4 - 33*u**3*v**3 + "
        "24*u**3*v**2 + 2*u**3*v - 11*u**2*v**5 - 42*u**2*v**4 - 6*u**2*v**3 "
        "- 15*u**2*v**2 + u*v**8 + 6*u*v**7 + 9*u*v**6 + 2*u*v**5 + 6*u*v**4 "
        "+ 6*u*v**3 + 6*u*v**2 - v**2"
    ),
    (21, 6, 2): (
        "u**6*v**4 + 2*u**5*v**4 - 6*u**5*v**3 - 2*u**5*v**2 - 2*u**4*v**5 - "
        "2*u**4*v**4 - 18*u**4*v**3 - 2*u**4*v**2 + 2*u**4*v + u**4 - "
        "6*u**3*v**5 - 18*u**3*v**4 - 44*u**3*v**3 - 18*u**3*v**2 - 6*u**3*v "
        "+ u**2*v**6 + 2*u**2*v**5 - 2*u**2*v**4 - 18*u**2*v**3 - 2*u**2*v**2 "
        "- 2*u**2*v - 2*u*v**4 - 6*u*v**3 + 2*u*v**2 + v**2"
    ),
    (21, 6, 3): (
        "u**6*v**4 + 2*u**6*v**3 + 3*u**6*v**2 + 2*u**6*v + u**6 - "
        "6*u**5*v**3 + 3*u**5*v**2 + 3*u**5*v - 3*u**4*v**4 - 39*u**4*v**3 - "
        "30*u**4*v**2 - 9*u**4*v - 2*u**3*v**5 - 40*u**3*v**4 - 96*u**3*v**3 "
        "- 40*u**3*v**2 - 2*u**3*v - 9*u**2*v**5 - 30*u**2*v**4 - "
        "39*u**2*v**3 - 3*u**2*v**2 + 3*u*v**5 + 3*u*v**4 - 6*u*v**3 + v**6 + "
        "2*v**5 + 3*v**4 + 2*v**3 + v**2"
    ),
}

# Relations P(x, y) = 0 between two functions at one argument.
RELATIONS = [
    (
        17,
        4,
        {(17, 1): -1, (17, 2): 1, (17, 4): -1, (17, 8): 1},
        {(17, 2): -1, (17, 6): 1, (17, 7): 1, (17, 8): -1},
        "u**2*v - u*v**2 - u*v + v + 1",
    ),
    (
        19,
        6,
        {(19, 1): 1, (19, 2): -1, (19, 3): -1, (19, 5): -1, (19, 7): 1, (19, 8): 1},
        {(19, 1): -1, (19, 4): 1, (19, 6): 1, (19, 7): -1, (19, 8): -1, (19, 9): 1},
        "u**2*v - u*v**2 + 2*u*v + 1",
    ),
]


def group(N, size):
    H = gammaH_group(N, GENERATORS[N, size])
    assert len(H) == size
    return H


def units(N):
    return [a for a in range(1, N) if math.gcd(a, N) == 1]


# -- the groups -------------------------------------------------------------------


@pytest.mark.parametrize("level", range(2, 41))
def test_gamma1_and_gamma0_are_the_extremes(level):
    assert gammaH_cusps(level, []) == gamma1_cusps(level)
    assert [gammaH_cusp_width(c, level, []) for c in gamma1_cusps(level)] == [
        gamma1_cusp_width(c, level) for c in gamma1_cusps(level)
    ]
    assert gammaH_index(level, []) == gamma1_index(level)
    assert len(gammaH_cusps(level, units(level))) == len(gamma0_cusps(level))
    # the cusp widths add up to the index
    for H in gammaH_subgroups(level):
        widths = [gammaH_cusp_width(c, level, H) for c in gammaH_cusps(level, H)]
        assert sum(widths) == gammaH_index(level, H)


def test_groups_of_genus_0_and_1_up_to_level_100():
    found = {0: [], 1: []}
    for N in range(2, 101):
        for H in gammaH_subgroups(N):
            g = gammaH_genus(N, H)
            if g <= 1:
                found[g].append((N, len(H)))
    assert len(found[0]) == 24 and len(found[1]) == 24
    gamma0 = [N for N in range(2, 101) if gammaH_genus(N, units(N)) == 0]
    assert gamma0 == [2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 13, 16, 18, 25]

    def intermediate(g):
        return sorted((N, size) for N, size in found[g] if 2 < size < len(units(N)))

    assert intermediate(0) == [(13, 4), (13, 6), (16, 4), (25, 10)]
    assert intermediate(1) == [
        (15, 4),
        (17, 4),
        (17, 8),
        (19, 6),
        (20, 4),
        (21, 6),
        (24, 4),
        (27, 6),
        (32, 8),
    ]


def test_subgroups():
    assert [sorted(H) for H in gammaH_subgroups(7)] == [[1, 6], [1, 2, 3, 4, 5, 6]]
    assert len(gammaH_subgroups(24)) == 5  # (Z/24)^*/{+-1} = (Z/2)^2
    with pytest.raises(ValueError, match="not a unit"):
        gammaH_group(12, [2])


# -- functions on the intermediate groups -----------------------------------------


@pytest.mark.parametrize("key", sorted(FUNCTIONS))
def test_functions_on_intermediate_groups(key):
    N, size = key
    t, H = FUNCTIONS[key], group(N, size)
    assert t.is_modular(N, H=H)
    assert not t.is_modular(N, H=units(N))
    orders = [t.order_at_cusp(c, N, H=H) for c in gammaH_cusps(N, H)]
    assert all(o.denominator == 1 for o in orders)
    degree = -sum(o for o in orders if o < 0)
    assert degree == (1 if gammaH_genus(N, H) == 0 else 2)
    assert orders[-1] < 0  # the pole is at infinity


@pytest.mark.parametrize("N, size, t, f, relation", RELATIONS)
def test_relations_on_genus_one_curves(N, size, t, f, relation):
    """Two functions of degree 2 on X_H(N); the relation is a model of the curve."""
    H = group(N, size)
    x, y = GeneralizedEtaQuotient(t), GeneralizedEtaQuotient(f)
    assert x.is_modular(N, H=H) and y.is_modular(N, H=H)
    poly = sympy.Poly(sympy.sympify(relation), u, v)
    terms = [(int(c), x**i * y**j) for (i, j), c in poly.terms()]
    assert prove_gamma1_identity(terms, level=N).holds


def modular_equation_cases():
    for key in sorted(MODULAR_EQUATIONS):
        N, size, p = key
        marks = [] if p == 2 else [pytest.mark.slow]
        yield pytest.param(*key, marks=marks, id=f"{N}-{size}-{p}")


@pytest.mark.parametrize("N, size, p", list(modular_equation_cases()))
def test_modular_equations_on_intermediate_groups(N, size, p):
    """Found by linear algebra on q-expansions, proved on Gamma_1(N*p)."""
    t = FUNCTIONS[N, size]
    H = group(N, size)
    degree = 1 if gammaH_genus(N, H) == 0 else 2
    T = dilate(t, p)
    poly = sympy.Poly(sympy.sympify(MODULAR_EQUATIONS[N, size, p]), u, v)
    expected = {m: int(c) for m, c in poly.terms()}
    d = max(max(i, j) for i, j in expected)
    assert d <= degree * (p if N % p == 0 else p + 1)
    (found,) = integer_relations(t, T, d, d, extra=100)
    top = max(expected)
    assert {m: c * expected[top] // found[top] for m, c in found.items()} == expected
    terms = [(c, t**i * T**j) for (i, j), c in expected.items()]
    assert prove_gamma1_identity(terms, level=N * p).holds
