"""The corrected lower bound for orders of Zwegers' mu~ at cusps (MOCK_CUSP_ORDERS.md).

The holomorphic part of mu~(u tau + v, w tau + x; tau) is built as a truncated
q-series from the definitions in Zwegers' thesis: mu (Prop. 1.4), theta
(Prop. 1.3), the holomorphic terms of R (proof of Lemma 1.8), and
mu~ = mu + (i/2) R (Thm. 1.11). Its lowest exponent is compared with the
corrected nu~(u, w) and with the printed one (arXiv:1601.06674, Prop. 5.1).
"""

import cmath
import math
import random
from fractions import Fraction as F

import pytest

T = F(6)  # truncation: keep exponents < T
EPS = 1e-9


def add(s, e, c):
    if e < T:
        s[e] = s.get(e, 0) + c


def mul(a, b):
    out = {}
    for e1, c1 in a.items():
        for e2, c2 in b.items():
            add(out, e1 + e2, c1 * c2)
    return out


def inverse(s, N):
    """Return 1/s for a series with exponents in (1/N)Z (truncated)."""
    e0 = min(e for e, c in s.items() if abs(c) > EPS)
    c0 = s[e0]
    # s = c0 q^e0 (1 + t), t has positive exponents
    t = {e - e0: c / c0 for e, c in s.items() if e != e0}
    inv = {F(0): 1}
    term = {F(0): 1}
    for _ in range(int(T * N) + 2):
        term = mul(term, {e: -c for e, c in t.items()})
        if not term:
            break
        for e, c in term.items():
            add(inv, e, c)
    return {e - e0: c / c0 for e, c in inv.items() if e - e0 < T}


def theta(w, x):
    """Return theta(w tau + x; tau).

    theta = sum_{nu in Z+1/2} q^{nu^2/2 + nu w} e^{2 pi i nu (x + 1/2)}.
    """
    s = {}
    for k in range(-40, 41):
        nu = F(2 * k + 1, 2)
        add(s, nu * nu / 2 + nu * w, cmath.exp(2j * math.pi * float(nu) * (x + 0.5)))
    return s


def geom(c, e):
    """Return 1/(1 - c q^e) as a series."""
    s = {}
    if e > 0:
        for k in range(0, int(T / e) + 2):
            add(s, k * e, c**k)
    elif e < 0:
        for k in range(1, int(T / -e) + 2):
            add(s, -k * e, -(c ** (-k)))
    else:
        add(s, F(0), 1 / (1 - c))
    return s


def mu(u, v, w, x, N):
    """Return mu(u tau + v, w tau + x; tau), with u' = u tau + v and v' = w tau + x.

    mu = e^{pi i u'} / theta(v') sum_n (-1)^n q^{n(n+1)/2} e^{2 pi i n v'}
         / (1 - e^{2 pi i u'} q^n).
    """
    total = {}
    cu = cmath.exp(2j * math.pi * v)
    for n in range(-12, 13):
        pref = {F(n * (n + 1), 2) + n * w: (-1) ** n * cmath.exp(2j * math.pi * n * x)}
        g = geom(cu, u + n)
        for e, c in mul(pref, g).items():
            add(total, e, c)
    return mul(
        mul({u / 2: cmath.exp(1j * math.pi * v)}, inverse(theta(w, x), N)), total
    )


def R_hol(u, v, w, x):
    """Return the holomorphic terms of R((u-w) tau + (v-x); tau).

    These are the nu with sgn(nu) != sgn(nu + a).
    """
    a, b = u - w, v - x
    s = {}

    def sg(t):
        return (t > 0) - (t < 0)

    for k in range(-5, 5):
        nu = F(2 * k + 1, 2)
        d = sg(nu) - sg(nu + a)
        if d:
            # (-1)^{nu-1/2} e^{-pi i nu^2 tau - 2 pi i nu (a tau + b)}
            add(
                s,
                -nu * nu / 2 - nu * a,
                d
                * (-1) ** int(nu - F(1, 2))
                * cmath.exp(-2j * math.pi * float(nu) * b),
            )
    return s


def hol_part(u, v, w, x, N, with_R=True):
    s = dict(mu(u, v, w, x, N))
    if with_R:
        for e, c in R_hol(u, v, w, x).items():
            add(s, e, 0.5j * c)
    return s


def lead(s):
    return min(e for e, c in s.items() if abs(c) > 1e-7)


def nu(u, w):
    return (u + w) / 2 - F(1, 8) if u + w <= 1 else F(7, 8) - (u + w) / 2


def k_paper(u, w):
    return min(F(1, 8), nu(u, w)) if abs(u - w) == F(1, 2) else nu(u, w)


def k_fixed(u, w):
    return abs(u - w) / 2 - F(1, 8) if abs(u - w) >= F(1, 2) else nu(u, w)


def nu_tilde_printed(u, w):
    D, a = math.floor(u) - math.floor(w), frac(u) - frac(w)
    return F(D * D, 2) + D * a + k_paper(frac(u), frac(w))


def nu_tilde(u, w):
    """Corrected nu~(u, w), in the closed form of MOCK_CUSP_ORDERS.md."""
    a = frac(u) - frac(w)
    if abs(a) >= F(1, 2):
        return (u - w) ** 2 / 2 - (abs(a) - F(1, 2)) ** 2 / 2
    return (u - w) ** 2 / 2 - a * a / 2 + nu(frac(u), frac(w))


def frac(t):
    return t - math.floor(t)


def leading(u, w, N, rng):
    v, x = rng.random(), rng.random()
    return lead(hol_part(u, v, w, x, N))


def test_k_on_reduced_grid():
    """On [0,1)^2, denominator 12, the corrected k is exact.

    The printed k is too large only when |u - w| > 1/2.
    """
    rng = random.Random(3)
    grid = [F(i, 12) for i in range(12)]
    printed_too_big = []
    for u in grid:
        for w in grid:
            L = leading(u, w, 12, rng)
            assert L == k_fixed(u, w), (u, w)
            if L < k_paper(u, w):
                printed_too_big.append((u, w))
    assert len(printed_too_big) == 20
    assert all(abs(u - w) > F(1, 2) for u, w in printed_too_big)
    assert (F(1, 12), F(2, 3)) in printed_too_big


def test_nu_tilde_unreduced():
    """The corrected nu~ is exact for u, w outside [0, 1)."""
    global T
    T, saved = F(10), T
    try:
        rng = random.Random(7)
        vals = [F(i, 8) for i in range(-12, 16)]
        for u, w in rng.sample([(u, w) for u in vals for w in vals], 60):
            assert leading(u, w, 8, rng) == nu_tilde(u, w), (u, w)
    finally:
        T = saved


def test_closed_form_matches_definition():
    for u in [F(i, 8) for i in range(-12, 16)]:
        for w in [F(i, 8) for i in range(-12, 16)]:
            D, a = math.floor(u) - math.floor(w), frac(u) - frac(w)
            assert nu_tilde(u, w) == F(D * D, 2) + D * a + k_fixed(frac(u), frac(w))


def test_bound_strict_only_on_special_line():
    """For u + w = 1 and v + x = 1/2 the bound holds but is not attained."""
    assert (
        lead(hol_part(F(5, 8), 0.3, F(3, 8), 0.2, 8))
        == F(3, 4)
        > k_fixed(F(5, 8), F(3, 8))
    )


@pytest.mark.parametrize(
    "u, w", [(F(9, 10), F(1, 10)), (F(7, 10), F(1, 10)), (F(5, 6), F(1, 6))]
)
def test_shift_law_needs_R_term(u, w):
    """The shift law holds on holomorphic parts only with R's term.

    mu~(u' + tau, v') = -e^{2 pi i (u' - v')} q^{1/2} mu~(u', v').
    """
    v, x = 0.3141, 0.2718
    fac = -cmath.exp(2j * math.pi * (v - x))

    def mismatch(with_R):
        lhs = hol_part(u, v, w, x, 10, with_R)
        rhs = {
            e + (u - 1 - w) + F(1, 2): fac * c
            for e, c in hol_part(u - 1, v, w, x, 10, with_R).items()
        }
        keys = [e for e in set(lhs) | set(rhs) if e < T - 1]
        return max(abs(lhs.get(e, 0) - rhs.get(e, 0)) for e in keys)

    assert mismatch(True) < 1e-9
    assert mismatch(False) > 0.5
