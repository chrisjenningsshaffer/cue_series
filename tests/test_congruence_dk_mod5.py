"""Congruence families for d_15, d_19 and d_25 modulo powers of 5, by localization.

Claims (LOCALIZATION_CONGRUENCES.md, section 3), where
sum d_k(n) q^n = (q^2; q^2)^k / (q; q)^(3k+1):

- if 24n = 16 mod 5^a, then d_15(n) = 0 mod 5^floor((a+1)/2);
- if 24n = 20 mod 5^a, then d_19(n) = 0 mod 5^floor((a-1)/2);
- if 24n = 26 mod 5^a, then d_25(n) = 0 mod 5^(floor(a/2)+1).

The curve, the modular equation and the operator U^(1) = U_5 are those of the d_1
proof, imported from tests/test_congruence_d1_mod5.py, where they are proved by
the valence formula. Only U^(0) = U_5(A_k .) is new; its fundamental relations are
proved here by u_polynomial. This file carries out every computation the argument
uses: the setup and the link with d_k, the base cases of Theorem A for U^(0), the
deviant lemma, the mod-25 periodicity identity, the finite F_5 row-span checks of
Propositions D, E and F, and the base case L_1. It also runs negative controls
and checks the congruences directly from the q-series. d_1 (section 1) is run
through the same checks as a control.
"""

import math
from fractions import Fraction

import pytest
from flint import nmod_poly

from cue_series import (
    EtaQuotient,
    GenusZeroLocalization,
    QSeries,
    gamma0_cusps,
    u_operator_order_bound,
    u_polynomial,
)
from cue_series.products import eta_quotient
from test_congruence_d1_mod5 import (
    MODULAR_EQUATION,
    dilate,
    expansion,
    fundamental_relation,
    v5,
    x,
    z,
)
from test_congruence_d1_mod5 import pi as pi_d1

KS = (15, 19, 25)

# theta_i(m) = max(0, floor((5m + TH_i)/6)); U^(i) gains 5^(g_i) from V^(i) to V^(1-i).
TH = {
    1: {1: -13, 0: -10},
    15: {1: -105, 0: -23},
    19: {1: -130, 0: -28},
    25: {1: -163, 0: -40},
}
GAIN = {
    1: {1: 1, 0: 0},
    15: {1: 0, 0: 1},
    19: {1: 0, 0: 1},
    25: {1: 1, 0: 0},
}


def parse_form(text):
    """'1:1 2:3 4:1' -> {1: 1, 2: 3, 4: 1}, a linear form mod 5 on coordinates."""
    return {int(m): int(c) for m, c in (t.split(":") for t in text.split())}


# The conditions Phi_i (mod 5) on V^(i): u(m) on V^(1), t(r) on V^(0).
PHI = {
    1: {1: ["1:1 2:1 3:1"], 0: []},
    15: {
        0: ["1:1 2:3 4:1"],
        1: ["1:1 2:1 3:1 4:4 5:1 6:3 7:3 8:3 9:1 10:3 14:4 16:1 17:1 18:1 19:2 20:1"],
    },
    19: {
        0: ["2:1 3:3 5:1"],
        1: [
            "4:1 6:4 7:4 8:4 9:1 10:4 11:2 12:2 13:2 14:4 15:2 19:1 21:4 22:4 23:4 "
            "24:3 25:4"
        ],
    },
    25: {
        0: [],
        1: [
            "1:1 2:1 3:1 5:1 6:2 7:2 8:2 10:2 11:4 12:4 13:4 15:4 16:3 17:3 18:3 "
            "20:3 21:1 22:1 23:1 25:1 26:2 27:2 28:2 30:2 31:4 32:4 33:4",
            "4:1 6:4 7:4 8:4 10:4 11:3 12:3 13:3 15:3 16:1 17:1 18:1 20:1 21:2 22:2 "
            "23:2 25:2 26:4 27:4 28:4 30:4 31:3 32:3 33:3",
            "9:1 11:4 12:4 13:4 15:4 16:3 17:3 18:3 20:3 21:1 22:1 23:1 25:1 26:2 "
            "27:2 28:2 30:2 31:4 32:4 33:4",
            "14:1 16:4 17:4 18:4 20:4 21:3 22:3 23:3 25:3 26:1 27:1 28:1 30:1 31:2 "
            "32:2 33:2",
            "19:1 21:4 22:4 23:4 25:4 26:3 27:3 28:3 30:3 31:1 32:1 33:1",
            "24:1 26:4 27:4 28:4 30:4 31:3 32:3 33:3",
            "29:1 31:4 32:4 33:4",
        ],
    },
}
PHI = {k: {i: [parse_form(f) for f in v] for i, v in d.items()} for k, d in PHI.items()}


def kappa(k, i):
    """U^(i)(x^m / z^n) has denominator z^(5n + kappa_i)."""
    return k + 1 if i == 0 else 0


def eps0(k):
    return -(6 * k + 4)


def theta(k, i, m):
    return max(0, (5 * m + TH[k][i]) // 6)


def pi(k, i, m, r):
    """Theorem A: pi_1 is that of the d_1 proof; pi_0 has eps_0 = -(6k + 4)."""
    if i == 1:
        return pi_d1(1, m, r)
    return max(0, (5 * r - m + eps0(k)) // 6)


def low(k, i, m):
    return math.ceil(m / 5) if i == 1 else math.ceil((m + k + 1) / 5)


def delta(k, i, m, r):
    """The deficit of the pair (m, r) in step i."""
    return theta(k, i, m) + pi(k, i, m, r) - GAIN[k][i] - theta(k, 1 - i, r)


def e(k, a):
    return {1: a // 2, 15: (a + 1) // 2, 19: (a - 1) // 2, 25: a // 2 + 1}[k]


def s(k, a):
    """sum_N d_k(5^a N - s_a) q^N is L_a times a unit."""
    b = (a - 1) // 2
    return (k + 1) * (25 ** (b + 1) - 1) // 24


def psi(k, a):
    """L_a has denominator z^psi(a)."""
    p = k + 1
    for b in range(2, a + 1):
        p = 5 * p if b % 2 == 0 else 5 * p + k + 1
    return p


def A_k(k):
    return EtaQuotient({1: -(3 * k + 1), 2: k, 25: 3 * k + 1, 50: -k})


# -- Setup: the fundamental relations for U^(0) -------------------------------


def fundamental_relation_0(k, j):
    """z^(k+1) U_5(A_k x^j) = P(x), proved by u_polynomial (the valence formula)."""
    g = A_k(k) * x**j * dilate(z, 5) ** (k + 1)
    for c in gamma0_cusps(10):
        if c != 0:
            assert u_operator_order_bound(g, 5, c, 10) >= 0
    P = u_polynomial(g, 5, x, 10)
    return [P.get(r, 0) for r in range(max(P) + 1)], k + 1


@pytest.fixture(scope="module")
def relations():
    u1 = [fundamental_relation(1, j) for j in range(5)]
    cache = {}

    def get(k):
        if k not in cache:
            cache[k] = {0: [fundamental_relation_0(k, j) for j in range(5)], 1: u1}
        return cache[k]

    return get


@pytest.fixture(scope="module")
def engine(relations):
    cache = {}

    def get(k):
        if k not in cache:
            cache[k] = GenusZeroLocalization(5, MODULAR_EQUATION, relations(k))
        return cache[k]

    return get


def numerator(G, k, i, coeffs, n):
    """The numerator of U^(i)(P / z^n) over z^(5n + kappa_i), as exact integers."""
    P, _ = G.apply(i, coeffs, n, denominator=5 * n + kappa(k, i))
    out = []
    for c in P:
        c = Fraction(c)
        assert c.denominator == 1
        out.append(int(c))
    return out


def coeff(P, r):
    return P[r] if r < len(P) else 0


@pytest.mark.parametrize("k", KS)
def test_setup_A_k(k):
    # A_k = q^(k+1) D_k(q) / D_k(q^25) is a modular function on Gamma_0(50)
    A = A_k(k)
    assert A.is_modular(50) and A.character() == 1
    assert A.order_at_cusp(math.inf) == k + 1


@pytest.mark.parametrize("k", KS)
def test_setup_fundamental_relations(relations, k):
    # z^(k+1) U^(0)(x^j) is a polynomial of degree 6k + 3 + 5j with lowest
    # term x^ceil((j + k + 1)/5); kappa_0 = k + 1
    for j, (P, kap) in enumerate(relations(k)[0]):
        assert kap == k + 1
        assert len(P) - 1 == 6 * k + 3 + 5 * j
        assert min(r for r, c in enumerate(P) if c) == low(k, 0, j)


# -- Step 0: the link between L_a and d_k --------------------------------------

PROGRESSIONS = {  # 5^a N + lambda_a for a = 1..5
    15: [4, 9, 84, 209, 2084],
    19: [0, 5, 105, 105, 2605],
    25: [4, 24, 74, 574, 1824],
}


@pytest.mark.parametrize("k", (1, *KS))
def test_step0_s_a(k):
    for a in range(1, 30):
        # -24 s_a = (k + 1) - (k + 1) 5^(2b + 2) with 2b + 2 >= a
        assert (-24 * s(k, a) - (k + 1)) % 5**a == 0
        if a > 1:  # s_1 = s_2 = k + 1, s_(2b+1) = s_(2b) + 5^(2b) (k + 1)
            step = 5 ** (a - 1) * (k + 1) if a % 2 else 0
            assert s(k, a) == s(k, a - 1) + step
        if a % 2:
            assert psi(k, a) == (k + 1) * (5 ** (a + 1) - 1) // 24
        assert psi(k, a) % 5 == ((k + 1) % 5 if a % 2 else 0)
        # e(a + 1) = e(a) + g_(a mod 2)
        assert e(k, a + 1) == e(k, a) + GAIN[k][a % 2]
    if k in PROGRESSIONS:
        for a, lam in enumerate(PROGRESSIONS[k], 1):
            assert lam == (-s(k, a)) % 5**a
            assert (24 * lam - (k + 1)) % 5**a == 0


def L_from_dk(k, a, terms):
    """(1 / D_k(q^5 or q)) sum_N d_k(5^a N - s_a) q^N."""
    sa = s(k, a)
    dk = eta_quotient({2: k, 1: -(3 * k + 1)}, prec=5**a * terms)
    series = QSeries(
        [dk[5**a * N - sa] if 5**a * N >= sa else 0 for N in range(terms)], 0, terms
    )
    pref = {5: 3 * k + 1, 10: -k} if a % 2 else {1: 3 * k + 1, 2: -k}
    return (eta_quotient(pref, prec=terms) * series).O(terms)


@pytest.mark.parametrize("k", KS)
def test_step0_L_alpha_matches_dk(engine, k):
    # L_1 = U^(0)(1), L_2 = U^(1)(L_1), as q-series, against d_k
    G = engine(k)
    terms = 30
    xq, zq = expansion(x, terms + 1), expansion(z, terms + 1)
    P, K = G.apply(0, [1], 0)
    for a in (1, 2):
        if a == 2:
            P, K = G.apply(1, P, K)
        num = G.over(P, K, psi(k, a))
        value = sum(
            (int(Fraction(c)) * xq**r for r, c in enumerate(num[: terms + 1]) if c),
            QSeries((), 0, terms + 1),
        )
        value = value * zq.inverse() ** psi(k, a)
        assert (value - L_from_dk(k, a, terms)).O(terms).is_zero()


# -- Theorem A for U^(0): base cases --------------------------------------------


@pytest.mark.parametrize("k", (1, *KS))
def test_theoremA_base_cases(engine, k):
    """m <= 4, n <= 5: integral, lowest power r_0(m), v_5 >= pi_0; and
    eps_0 = -(6k + 4) is the largest eps these base cases allow."""
    G = engine(k)
    best = math.inf
    for m in range(5):
        for n in range(1, 6):
            P = numerator(G, k, 0, {m: 1}, n)
            for r, c in enumerate(P):
                if c == 0:
                    continue
                assert r >= low(k, 0, m), (k, m, n, r)
                assert v5(c) >= pi(k, 0, m, r), (k, m, n, r)
                # floor((5r - m + eps)/6) <= v_5(c) iff eps <= 6 v_5(c) + 5 - 5r + m
                best = min(best, 6 * v5(c) + 5 - 5 * r + m)
    assert best == eps0(k)


@pytest.mark.parametrize("k", KS)
def test_theoremA_spot_checks(engine, k):
    # consequences of the induction, away from the base cases
    G = engine(k)
    for i in (0, 1):
        for m, n in [(7, 3), (12, 9), (20, 6), (3, 11), (33, 2)]:
            P = numerator(G, k, i, {m: 1}, n)
            for r, c in enumerate(P):
                if c:
                    assert r >= low(k, i, m) and v5(c) >= pi(k, i, m, r)


# -- The deviant lemma ----------------------------------------------------------

# (step, number of pairs with delta < 0 and r >= r_i(m), columns, rows)
DEVIANTS = {
    1: (1, 3, range(1, 4), range(1, 2)),
    15: (0, 84, range(1, 6), range(4, 21)),
    19: (0, 124, range(1, 7), range(5, 26)),
    25: (1, 45, range(1, 34), range(1, 8)),
}


def m_hi(k, i):
    """For m >= m_hi, delta_i(m, r) >= 0 for every r (proof in the write-up)."""
    j, g = 1 - i, GAIN[k][i]
    eps = -1 if i == 1 else eps0(k)
    m1 = math.ceil((TH[k][j] + 6 * g - TH[k][i] - eps + 5) / 4)
    m2 = next(m for m in range(1, 10**4) if theta(k, i, m) >= g)
    return max(m1, m2, 1)


def deviant_pairs(k, i):
    eps = -1 if i == 1 else eps0(k)
    pairs = []
    for m in range(1, m_hi(k, i)):
        # beyond r_act no clamp is active and delta(m, r + 6) = delta(m, r)
        r_act = max(math.ceil((m - eps) / 5), math.ceil(-TH[k][1 - i] / 5), 1)
        for r in range(low(k, i, m), r_act + 6):
            d = delta(k, i, m, r)
            assert d >= -1
            if d < 0:
                assert r < r_act
                pairs.append((m, r))
    return pairs


M_HI = {1: (3, 4), 15: (6, 22), 19: (7, 27), 25: (9, 34)}  # (step 0, step 1)


@pytest.mark.parametrize("k", (1, *KS))
def test_deviant_lemma(k):
    assert (m_hi(k, 0), m_hi(k, 1)) == M_HI[k]
    step, count, cols, rows = DEVIANTS[k]
    for i in (0, 1):
        pairs = deviant_pairs(k, i)
        if i != step:
            assert pairs == []
            continue
        assert len(pairs) == count
        assert sorted({m for m, _ in pairs}) == list(cols)
        assert sorted({r for _, r in pairs}) == list(rows)
    # the inequality for m >= m_hi is proved by hand; check it on a range
    for i in (0, 1):
        for m in range(m_hi(k, i), m_hi(k, i) + 60):
            for r in range(low(k, i, m), 120):
                assert delta(k, i, m, r) >= 0


# -- The finite check: rows, columns, period ------------------------------------


def deviant_rows(k, i):
    return sorted({r for _, r in deviant_pairs(k, i)})


def rows_used(k, i):
    return sorted(set(deviant_rows(k, i)) | {r for f in PHI[k][1 - i] for r in f})


def column_bound(k, i):
    """M_i: for m > M_i, theta_i(m) - g_i >= 1, so column m is 0 mod 25 in 5E."""
    return next(m for m in range(1, 10**4) if theta(k, i, m) - GAIN[k][i] >= 1) - 1


COLUMN_BOUNDS = {1: (3, 4), 15: (6, 22), 19: (7, 27), 25: (9, 34)}  # (M_0, M_1)


@pytest.mark.parametrize("k", (1, *KS))
def test_rows_and_columns(k):
    for i in (0, 1):
        # theta_j = 0 on every row used, so 5E = 5^(1 + theta_i(m) - g_i) c exactly
        assert all(theta(k, 1 - i, r) == 0 for r in rows_used(k, i))
        assert column_bound(k, i) == COLUMN_BOUNDS[k][i]
        assert all(m <= column_bound(k, i) for f in PHI[k][i] for m in f)


def five_E(k, i, m, r, c):
    """5 E_i(m, r) = 5^(1 + theta_i(m) - g_i - theta_j(r)) c_i(m, n, r)."""
    ex = 1 + theta(k, i, m) - GAIN[k][i] - theta(k, 1 - i, r)
    assert ex >= 0
    return c * 5**ex


def step_table(G, k, i, n):
    """{(m, r): 5E_i(m, r)} for the columns m <= M_i and the rows used, exactly."""
    out = {}
    for m in range(1, column_bound(k, i) + 1):
        P = numerator(G, k, i, {m: 1}, n)
        for r in rows_used(k, i):
            out[m, r] = five_E(k, i, m, r, coeff(P, r))
    return out


@pytest.mark.parametrize("k", (1, *KS))
def test_period_identity(engine, k):
    # c_i(m, n, r) = [x^r] (T_m - 5n T_(m+1)) mod 25, T_m = z^kappa_i U^(i)(x^m)
    G = engine(k)
    for i in (0, 1):
        M = max(column_bound(k, i), 12)
        T = {m: numerator(G, k, i, {m: 1}, 0) for m in range(M + 2)}
        for n in range(1, 11):
            for m in range(M + 1):
                P = numerator(G, k, i, {m: 1}, n)
                for r in range(60):
                    c = coeff(T[m], r) - 5 * n * coeff(T[m + 1], r)
                    assert (coeff(P, r) - c) % 25 == 0, (k, i, m, n, r)


# -- Propositions D, E, F: the F_5 row-span checks -----------------------------


def rank5(rows):
    M = [[c % 5 for c in row] for row in rows]
    rank = 0
    for col in range(len(M[0]) if M else 0):
        piv = next((a for a in range(rank, len(M)) if M[a][col]), None)
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        inv = pow(M[rank][col], -1, 5)
        M[rank] = [c * inv % 5 for c in M[rank]]
        for a in range(len(M)):
            if a != rank and M[a][col]:
                f = M[a][col]
                M[a] = [(u - f * v) % 5 for u, v in zip(M[a], M[rank], strict=True)]
        rank += 1
    return rank


def in_span(forms, vec, W):
    """Is vec (mod 5) in the F_5-row span of the forms?"""
    v = [vec.get(m, 0) % 5 for m in range(1, W + 1)]
    if not any(v):
        return True
    rows = [[f.get(m, 0) for m in range(1, W + 1)] for f in forms]
    return bool(rows) and rank5(rows) == rank5(rows + [v])


def check_step(k, i, table, phi_i, phi_j):
    """(I): each deviant row of 5E mod 5 is in the span of Phi_i, so the image is
    integral on Lambda_i. (II): for each form phi of Phi_j, the form
    sum_r phi(r) 5E[r] is 0 mod 5 and its quotient by 5 is in the span of Phi_i,
    so the image satisfies phi. Returns (I, II)."""
    W = column_bound(k, i)
    cols = range(1, W + 1)
    ok1 = all(
        in_span(phi_i, {m: table[m, r] for m in cols}, W) for r in deviant_rows(k, i)
    )
    ok2 = True
    for phi in phi_j:
        pull = {m: sum(c * table[m, r] for r, c in phi.items()) for m in cols}
        if any(v % 5 for v in pull.values()):
            ok2 = False
        elif not in_span(phi_i, {m: v // 5 for m, v in pull.items()}, W):
            ok2 = False
    return ok1, ok2


@pytest.fixture(scope="module")
def tables(engine):
    cache = {}

    def get(k, i, n):
        if (k, i, n) not in cache:
            cache[k, i, n] = step_table(engine(k), k, i, n)
        return cache[k, i, n]

    return get


@pytest.mark.parametrize("k", (1, *KS))
@pytest.mark.parametrize("i", (1, 0))
def test_propositions_DEF(tables, k, i):
    """Both steps, for n = 1..5, hence (by the period identity) for every n >= 1:
    U^(i) maps Lambda_i into V^(1-i) with gain 5^(g_i) (D for i = 1, E for
    i = 0), and the images satisfy Phi_(1-i) (F)."""
    for n in range(1, 6):
        ok1, ok2 = check_step(k, i, tables(k, i, n), PHI[k][i], PHI[k][1 - i])
        assert ok1 and ok2, (k, i, n, ok1, ok2)


@pytest.mark.parametrize("k", (1, *KS))
def test_period_on_the_data_used(tables, k):
    # 5E mod 25 has period 5 in n on the data used (the period identity, directly)
    for i in (0, 1):
        for n in range(1, 6):
            a, b = tables(k, i, n), tables(k, i, n + 5)
            assert all((a[key] - b[key]) % 25 == 0 for key in a)


def span_equal(F, G, W):
    return all(in_span(F, g, W) for g in G) and all(in_span(G, f, W) for f in F)


@pytest.mark.parametrize("k", (1, *KS))
def test_conditions_are_forced(tables, k):
    """The conditions are not chosen: Phi on the source of the step with deviants
    is spanned by its deviant rows, and (d_15, d_19) Phi_1 is the pullback of
    Phi_0 through U^(1)."""
    step = DEVIANTS[k][0]
    W = column_bound(k, step)
    for n in range(1, 6):
        table = tables(k, step, n)
        rows = [
            {m: table[m, r] % 5 for m in range(1, W + 1)} for r in deviant_rows(k, step)
        ]
        assert span_equal(rows, PHI[k][step], W)
    if step == 0:
        W = column_bound(k, 1)
        for n in range(1, 6):
            table = tables(k, 1, n)
            (phi0,) = PHI[k][0]
            pull = {
                m: sum(c * table[m, r] for r, c in phi0.items()) // 5 % 5
                for m in range(1, W + 1)
            }
            assert any(pull.values()), n
            assert span_equal([pull], PHI[k][1], W)


def d25_row(r):
    """rho_r = 4u(5r-6) + u(5r-4) + u(5r-3) + u(5r-2) + 2u(5r-1) + u(5r), m <= 33."""
    f = {5 * r - 6: 4, 5 * r - 4: 1, 5 * r - 3: 1, 5 * r - 2: 1, 5 * r - 1: 2, 5 * r: 1}
    return {m: c for m, c in f.items() if 1 <= m <= 33}


def test_d25_conditions_closed_form(tables):
    # the deviant rows of the U^(1) step for d_25 are rho_1, ..., rho_7 mod 5, at
    # every n, and they span the seven forms of Phi_1
    W = column_bound(25, 1)
    for n in range(1, 6):
        table = tables(25, 1, n)
        for r in deviant_rows(25, 1):
            row = {m: table[m, r] % 5 for m in range(1, W + 1)}
            assert {m: c for m, c in row.items() if c} == d25_row(r)
    assert span_equal([d25_row(r) for r in range(1, 8)], PHI[25][1], W)


# -- Negative controls -------------------------------------------------------


@pytest.mark.parametrize("k", KS)
def test_negative_controls(tables, k):
    def result(phi):
        return {
            i: check_step(k, i, tables(k, i, 1), phi[i], phi[1 - i]) for i in (0, 1)
        }

    assert result(PHI[k]) == {0: (True, True), 1: (True, True)}
    step = DEVIANTS[k][0]
    # without the conditions on the source of the deviant step, (I) fails
    dropped = dict(PHI[k])
    dropped[step] = []
    assert result(dropped)[step][0] is False
    if k in (15, 19):
        # without the V^(1) condition (only V^(0) conditioned), (II) fails at U^(1)
        assert result({0: PHI[k][0], 1: []})[1] == (True, False)
    # one coefficient of one form of Phi_1 changed
    changed = [dict(f) for f in PHI[k][1]]
    m = max(changed[0])
    changed[0][m] = (changed[0][m] + 1) % 5
    res = result({0: PHI[k][0], 1: changed})
    assert not all(res[0] + res[1])


# -- Literal application to bases of the lattices -----------------------------


def lattice_basis(forms, W):
    """A basis of Lambda = {u : forms(u) = 0 mod 5} on the coordinates m <= W, for
    forms in reduced echelon form (pivot = least m, coefficient 1)."""
    pivots = [min(f) for f in forms]
    for f, p in zip(forms, pivots, strict=True):
        assert f[p] == 1 and all(g.get(p, 0) == 0 for g in forms if g is not f)
    basis = [{p: 5} for p in pivots]
    for m in range(1, W + 1):
        if m not in pivots:
            v = {m: 1}
            for f, p in zip(forms, pivots, strict=True):
                if f.get(m, 0):
                    v[p] = -f[m] % 5
            basis.append(v)
    return basis


def image_in_lattice(G, k, i, u, n):
    """Apply U^(i) to z^(-n) sum u(m) 5^theta_i(m) x^m and check every row: no
    constant term, divisibility by 5^(g_i + theta_j(r)), and the conditions."""
    j, g = 1 - i, GAIN[k][i]
    P = numerator(G, k, i, {m: c * 5 ** theta(k, i, m) for m, c in u.items()}, n)
    if P and P[0]:
        return False
    t = {}
    for r, c in enumerate(P):
        if r and c:
            if c % 5 ** (g + theta(k, j, r)):
                return False
            t[r] = c // 5 ** (g + theta(k, j, r))
    return all(sum(c * t.get(r, 0) for r, c in f.items()) % 5 == 0 for f in PHI[k][j])


@pytest.mark.parametrize("k", KS)
def test_basis_images(engine, k):
    G = engine(k)
    for i in (0, 1):
        for n in (1, 5):
            for u in lattice_basis(PHI[k][i], 40):
                assert image_in_lattice(G, k, i, u, n), (k, i, n, u)


# -- The base case and the induction for small a --------------------------------


def in_lattice(k, a, P):
    """L_a / 5^e(a) in Lambda_(a mod 2), from the numerator P over z^psi(a)."""
    i, ea = a % 2, e(k, a)
    if P[0] != 0:
        return False
    u = {}
    for m in range(1, len(P)):
        if P[m] % 5 ** (ea + theta(k, i, m)):
            return False
        u[m] = P[m] // 5 ** (ea + theta(k, i, m))
    return all(sum(c * u.get(m, 0) for m, c in f.items()) % 5 == 0 for f in PHI[k][i])


@pytest.mark.parametrize("k", (1, *KS))
def test_base_case(relations, k):
    # L_1 = U^(0)(1) = T_0 / z^(k+1), from the proved relation; all coordinates
    P, kap = relations(k)[0][0]
    assert kap == psi(k, 1)
    assert in_lattice(k, 1, P)
    assert min(v5(c) for c in P if c) == e(k, 1)  # exactly 5^e(1)


@pytest.mark.parametrize("k", KS)
def test_conclusion_L2(engine, relations, k):
    # L_2 = U^(1)(L_1): in Lambda_0 with exactly 5^e(2), all coordinates
    G = engine(k)
    P1, kap = relations(k)[0][0]
    P2, K2 = G.apply(1, P1, kap)
    P2 = [int(Fraction(c)) for c in G.over(P2, K2, psi(k, 2))]
    assert in_lattice(k, 2, P2)
    assert min(v5(c) for c in P2 if c) == e(k, 2)


# -- The congruences, directly from the q-series --------------------------------

MOD = 5**20
NTERMS = 200000


def euler(N, step=1):
    """(q^step; q^step)_oo mod 5^20, to N terms (pentagonal number theorem)."""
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
            return nmod_poly(c, MOD)
        j += 1


@pytest.fixture(scope="module")
def dk_mod():
    E1, E2 = euler(NTERMS), euler(NTERMS, 2)
    cache = {}

    def get(k):
        if k not in cache:
            num = E2.pow_trunc(k, NTERMS)
            den = E1.pow_trunc(3 * k + 1, NTERMS)
            D = (num * den.inverse_series_trunc(NTERMS)).truncate(NTERMS)
            cache[k] = [int(D[n]) for n in range(NTERMS)]
        return cache[k]

    return get


def v5_capped(c):
    return 20 if c % MOD == 0 else v5(c)


@pytest.mark.parametrize("k", KS)
def test_congruences_numerically(dk_mod, k):
    """24n = k + 1 mod 5^a implies 5^e(a) | d_k(n) for n < 200000 and a <= 7, and
    the power is sharp: the least v_5 on each progression is e(a)."""
    d = dk_mod(k)
    for a in range(1, 8):
        ns = [n for n in range(NTERMS) if (24 * n - (k + 1)) % 5**a == 0]
        assert len(ns) >= 2
        assert min(v5_capped(d[n]) for n in ns) == e(k, a), (k, a)


# (k, modulus 5^a, residue, power of 5): the published first cases, and the first
# cases not found in the literature
LITERATURE = [
    (15, 5, 4, 1),  # da Silva-Hirschhorn-Sellers, Cor. 4.5
    (25, 5, 4, 1),  # da Silva-Hirschhorn-Sellers, Cor. 4.5
    (15, 25, 9, 1),  # Banerjee-Smoot, Thm 1.5
    (25, 25, 24, 2),  # Guadalupe, Thm 1.2
    (19, 125, 105, 1),  # Guadalupe, Thm 1.4
    (15, 125, 84, 2),  # Guadalupe, Thm 1.5
    (15, 3125, 2084, 3),  # not found
    (19, 3125, 2605, 2),  # not found
    (25, 625, 574, 3),  # not found
]


@pytest.mark.parametrize("k, modulus, residue, power", LITERATURE)
def test_first_cases(dk_mod, k, modulus, residue, power):
    a = round(math.log(modulus, 5))
    assert 5**a == modulus and (24 * residue - (k + 1)) % modulus == 0
    assert e(k, a) == power  # a case of the theorem
    d = dk_mod(k)
    assert all(d[n] % 5**power == 0 for n in range(residue, NTERMS, modulus))
