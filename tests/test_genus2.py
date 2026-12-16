"""Eta quotients and identities on the groups Gamma_H(N) of genus 2, N <= 100.

The groups of genus 2 up to level 100 are Gamma_1(13), Gamma_1(16), Gamma_1(18)
and Gamma_0(N) for N = 22, 23, 26, 28, 29, 31, 37, 50; none lies strictly
between Gamma_1(N) and Gamma_0(N). Gamma_0(23), Gamma_0(29) and Gamma_0(31) have
no eta quotient of degree at most 3 with a pole at infinity.
"""

import pytest
import sympy

from cue_series import GeneralizedEtaQuotient, gammaH_genus, prove_gamma1_identity
from test_generalized_eta import dilate, integer_relations

u, v = sympy.symbols("u v")

# H = [] is Gamma_1(N); H = None stands for Gamma_0(N).
# Models of the curves: P(x, y) = 0 for x of degree 2 and y of degree 3.
MODELS = {
    13: (
        GeneralizedEtaQuotient({(13, 2): -1, (13, 3): -1, (13, 4): 1, (13, 6): 1}),
        GeneralizedEtaQuotient({(13, 1): -1, (13, 5): 2, (13, 6): -1}),
        "u**3*v - u**2*v**2 + 2*u**2*v - u*v**2 + u*v - u + v",
    ),
    16: (
        GeneralizedEtaQuotient({(16, 2): -1, (16, 6): 1}),
        GeneralizedEtaQuotient({(16, 1): -1, (16, 5): 2, (16, 7): -1}),
        "u**3*v + u**3 - u**2*v**2 - u**2*v + u**2 + u*v**2 - u*v + v",
    ),
    18: (
        GeneralizedEtaQuotient({(18, 4): -1, (18, 5): -1, (18, 7): 1, (18, 8): 1}),
        GeneralizedEtaQuotient({(18, 1): -1, (18, 4): 1, (18, 7): 1, (18, 8): -1}),
        "u**3*v - u**3 - u**2*v**2 + 3*u**2*v - u**2 - u*v**2 + 2*u*v + v",
    ),
    26: (
        GeneralizedEtaQuotient({(1, 0): -2, (2, 0): 2, (13, 0): 2, (26, 0): -2}),
        GeneralizedEtaQuotient({(2, 0): 2, (26, 0): -2}),
        "u**3*v - 4*u**2*v - 13*u**2 - u*v**2 - 4*u*v + v",
    ),
    28: (
        GeneralizedEtaQuotient({(1, 0): 1, (4, 0): -1, (7, 0): 1, (28, 0): -1}),
        GeneralizedEtaQuotient({(2, 0): 2, (14, 0): -2}),
        ("u**3*v - u**2*v**2 + 3*u**2*v + 7*u**2 - 2*u*v**2 - 6*u*v + 14*u - 8*v"),
    ),
    50: (
        GeneralizedEtaQuotient({(1, 0): -1, (2, 0): 1, (25, 0): 1, (50, 0): -1}),
        GeneralizedEtaQuotient({(2, 0): 1, (50, 0): -1}),
        "u**3*v - 2*u**2*v - 5*u**2 - u*v**2 - 2*u*v + v",
    ),
}

# Modular equations P(x(tau), x(2 tau)) = 0, in u = x(tau), v = x(2 tau).
MODULAR_EQUATIONS = {
    18: (
        GeneralizedEtaQuotient({(18, 1): -1, (18, 2): 1, (18, 4): -1, (18, 7): 1}),
        (
            "u**4*v**3 - u**4*v**2 - 3*u**3*v**3 + 2*u**3*v**2 - u**3*v + u**3 "
            "- u**2*v**4 + 5*u**2*v**3 - 3*u**2*v**2 + 2*u**2*v - u**2 + u*v**4 "
            "- 2*u*v**3 - u*v**2 + u*v - v**3 + 2*v**2 - v"
        ),
    ),
    22: (
        GeneralizedEtaQuotient({(1, 0): 2, (2, 0): -2, (11, 0): 2, (22, 0): -2}),
        "u**2*v + 4*u*v + 4*u - v**2",
    ),
    26: (
        GeneralizedEtaQuotient({(1, 0): -2, (2, 0): 2, (13, 0): 2, (26, 0): -2}),
        (
            "u**4*v - u**3*v**3 + 4*u**3*v**2 - 4*u**3*v + u**3 + 4*u**2*v**3 - "
            "6*u**2*v**2 + 4*u**2*v + u*v**4 - 4*u*v**3 + 4*u*v**2 - u*v + v**3"
        ),
    ),
    28: (
        GeneralizedEtaQuotient({(1, 0): 1, (4, 0): -1, (7, 0): 1, (28, 0): -1}),
        "u**2*v + 2*u**2 + 2*u*v + 4*u - v**2",
    ),
    37: (
        GeneralizedEtaQuotient({(1, 0): 2, (37, 0): -2}),
        (
            "u**9 - 3*u**8*v**2 - 44*u**8*v + 3*u**7*v**4 - 24*u**7*v**3 + "
            "228*u**7*v**2 - 111*u**7*v - u**6*v**6 + 4*u**6*v**5 - "
            "40*u**6*v**4 + 145*u**6*v**3 - 888*u**6*v**2 + 4*u**5*v**6 - "
            "37*u**5*v**5 + 224*u**5*v**4 - 1480*u**5*v**3 + 4107*u**5*v**2 + "
            "3*u**4*v**7 - 40*u**4*v**6 + 224*u**4*v**5 - 1369*u**4*v**4 + "
            "5476*u**4*v**3 - 24*u**3*v**7 + 145*u**3*v**6 - 1480*u**3*v**5 + "
            "5476*u**3*v**4 - 50653*u**3*v**3 - 3*u**2*v**8 + 228*u**2*v**7 - "
            "888*u**2*v**6 + 4107*u**2*v**5 - 44*u*v**8 - 111*u*v**7 + v**9"
        ),
    ),
    50: (
        GeneralizedEtaQuotient({(1, 0): -1, (2, 0): 1, (25, 0): 1, (50, 0): -1}),
        (
            "u**4*v - u**3*v**3 + 2*u**3*v**2 - 2*u**3*v + u**3 + 2*u**2*v**3 - "
            "2*u**2*v**2 + 2*u**2*v + u*v**4 - 2*u*v**3 + 2*u*v**2 - u*v + v**3"
        ),
    ),
}


def group(N):
    """H for the genus 2 group at level N: [] for Gamma_1(N), all units for Gamma_0."""
    if N in (13, 16, 18):
        return []
    return [a for a in range(1, N) if sympy.gcd(a, N) == 1]


def degree(f, N, H):
    from cue_series import gammaH_cusps

    orders = [f.order_at_cusp(c, N, H=H) for c in gammaH_cusps(N, H)]
    assert all(o.denominator == 1 for o in orders)
    return -sum(o for o in orders if o < 0)


@pytest.mark.parametrize("N", sorted(MODELS))
def test_models_of_genus_2_curves(N):
    x, y, relation = MODELS[N]
    H = group(N)
    assert gammaH_genus(N, H) == 2
    assert x.is_modular(N, H=H) and y.is_modular(N, H=H)
    assert (degree(x, N, H), degree(y, N, H)) == (2, 3)
    poly = sympy.Poly(sympy.sympify(relation), u, v)
    assert poly.degree(u) == 3 and poly.degree(v) == 2
    terms = [(int(c), x**i * y**j) for (i, j), c in poly.terms()]
    assert prove_gamma1_identity(terms, level=N).holds


@pytest.mark.parametrize("N", sorted(MODULAR_EQUATIONS))
def test_degree_2_modular_equations_on_genus_2_groups(N):
    x, equation = MODULAR_EQUATIONS[N]
    assert x.is_modular(N, H=group(N))
    X = dilate(x, 2)
    poly = sympy.Poly(sympy.sympify(equation), u, v)
    expected = {m: int(c) for m, c in poly.terms()}
    d = max(poly.degree(u), poly.degree(v))
    (found,) = integer_relations(x, X, d, d, extra=100)
    top = max(expected)
    assert {m: c * expected[top] // found[top] for m, c in found.items()} == expected
    terms = [(c, x**i * X**j) for (i, j), c in expected.items()]
    assert prove_gamma1_identity(terms, level=2 * N).holds
