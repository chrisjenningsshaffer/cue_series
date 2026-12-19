"""Proofs of the modular classes in the 5- and 7-dissections of the spt function.

With a(n) = 12 spt(n) + (24n - 1) p(n) and, for a class k mod l,
G_k(tau) = sum_n a(ln + k) q^(n + (24k-1)/(24l)), the classes with -(24k-1) a
non-residue mod l are modular forms: (l, k) = (5, 1), (5, 2), (7, 1), (7, 3),
(7, 4). Each test proves an explicit product formula for G_k by the valence
formula on Gamma_1(l). SPT_DISSECTIONS.md gives the argument.
"""

import math
from fractions import Fraction

import pytest

from cue_series import (
    GeneralizedEtaQuotient,
    QSeries,
    gamma1_cusp_width,
    gamma1_cusps,
    partition_series,
)
from cue_series.eta import _eta_multiplier
from cue_series.gamma1 import gamma1_generators
from cue_series.generalized_eta import _p2
from cue_series.products import etaq

# -- spt(n) and a(n) ----------------------------------------------------------


def sigma_list(n):
    s = [0] * n
    for d in range(1, n):
        for m in range(d, n, d):
            s[m] += d
    return s


def a_list(n):
    """a(m) for m < n, from Andrews' identity for the spt generating function.

    sum spt(m) q^m = (1/(q)_oo) [sum sigma(m) q^m
                                 + sum_{j != 0} (-1)^j q^(j(3j+1)/2) / (1-q^j)^2].
    """
    inner = [0] + sigma_list(n)[1:]
    j = 1
    while j * (3 * j - 1) // 2 < n:
        for jj in (j, -j):
            e = jj * (3 * jj + 1) // 2
            sgn = -1 if jj % 2 else 1
            # 1/(1-x)^2 with x = q^jj; for jj = -m: q^(2m)/(1-q^m)^2
            m, t0, off = (jj, 0, 1) if jj > 0 else (-jj, 2, -1)
            t = t0
            while e + m * t < n:
                inner[e + m * t] += sgn * (t + off)
                t += 1
        j += 1
    p = partition_series(n)
    spt = p * QSeries(inner, 0, n)
    return [12 * int(spt[m]) + (24 * m - 1) * int(p[m]) for m in range(n)]


def test_spt_values():
    a = a_list(10)
    spt = [
        (a[m] - (24 * m - 1) * int(partition_series(10)[m])) // 12 for m in range(10)
    ]
    assert spt == [0, 1, 3, 5, 10, 14, 26, 35, 57, 80]  # OEIS A092269


# -- multipliers ---------------------------------------------------------------


def class_multiplier(ell, k, g):
    """chi with G_k(g tau) = chi (c tau + d)^(3/2) G_k(tau), g in Gamma_1(l), c >= 0.

    A(tau) has multiplier 1/nu_eta on SL_2(Z) (Garvan, Theorem 2.1), and
    G_k = (1/l) sum_j w^(-j(24k-1)) A((tau+j)/l) with w = e^(2 pi i/(24 l)). With
    (1 j; 0 l) g = g_j (1 j'; 0 l), each term picks up 1/nu_eta(g_j). The result is
    a phase in Q/Z, or None if the terms do not share one."""
    a, b, c, d = g
    if c == 0:
        return Fraction(b * (24 * k - 1), 24 * ell) % 1
    chis = set()
    for j in range(ell):
        aj = a + j * c
        jp = ((b + j * d) * pow(aj, -1, ell)) % ell
        gj = (aj, (b + j * d - aj * jp) // ell, ell * c, d - c * jp)
        assert gj[0] * gj[3] - gj[1] * gj[2] == 1
        chi = Fraction(-j * (24 * k - 1), 24 * ell) - _eta_multiplier(gj)
        chis.add((chi + Fraction(jp * (24 * k - 1), 24 * ell)) % 1)
    return chis.pop() if len(chis) == 1 else None


def geq_multiplier(G, g):
    """chi with G(g tau) = chi (c tau + d)^weight G(tau), or None."""
    sq1, ph1, or1, fa1 = G._transform((1, 0, 0, 1), 1)
    sq, ph, order, fa = G._transform(tuple(g), 1)
    if fa != fa1 or order != or1 or sq != sq1:
        return None
    return (ph - ph1) % 1


def test_multiplier_reproduces_ramanujan():
    """Class 5n+4 of 1/eta is 5 eta(5 tau)^5 / eta(tau)^6: same multiplier."""
    E = GeneralizedEtaQuotient({(5, 0): 5, (1, 0): -6})
    for g in _generators(5):
        assert class_multiplier(5, 4, g) == geq_multiplier(E, g)


def _generators(ell):
    return [
        g if g[2] >= 0 else (g[3], -g[1], -g[2], g[0]) for g in gamma1_generators(ell)
    ]


# -- the identities -------------------------------------------------------------


def l5_terms(k, coeffs):
    """(q^5;q^5)^10/(q;q)^7 * sum_s c_s q^s R^(k-4+5(s-1)).

    Here R = (q, q^4; q^5)_oo / (q^2, q^3; q^5)_oo.
    """
    out = []
    for s, c in enumerate(coeffs):
        j = k - 4 + 5 * (s - 1)
        out.append((c, s, {"eta5": 10, "eta1": -7, "g1": j, "g2": -j}))
    return out


L7 = {
    1: [
        (15778, 2, {"eta7": 7, "eta1": -4, "g2": -2}),
        (-10290, 2, {"eta7": 8, "eta1": -5, "g2": 2, "g3": -1}),
        (4459, 1, {"eta7": 7, "eta1": -4, "g1": -3, "g3": 1}),
        (100842, 3, {"eta7": 11, "eta1": -8, "g2": -2}),
        (-273, 1, {"eta7": 5, "eta1": -2, "g1": 1, "g2": 3}),
        (595, 1, {"eta7": 5, "eta1": -2, "g1": 2, "g3": 2}),
        (-50421, 3, {"eta7": 12, "eta1": -9, "g2": 2, "g3": -1}),
        (33614, 2, {"eta7": 11, "eta1": -8, "g1": -3, "g3": 1}),
        (35, 0, {"eta7": 5, "eta1": -2, "g1": -1, "g2": 2, "g3": 3}),
    ],
    3: [
        (15778, 2, {"eta7": 7, "eta1": -4, "g3": -2}),
        (10290, 1, {"eta7": 8, "eta1": -5, "g1": -1, "g3": 2}),
        (4459, 2, {"eta7": 7, "eta1": -4, "g1": 1, "g2": -3}),
        (100842, 3, {"eta7": 11, "eta1": -8, "g3": -2}),
        (273, 0, {"eta7": 5, "eta1": -2, "g2": 1, "g3": 3}),
        (595, 1, {"eta7": 5, "eta1": -2, "g1": 2, "g2": 2}),
        (50421, 2, {"eta7": 12, "eta1": -9, "g1": -1, "g3": 2}),
        (33614, 3, {"eta7": 11, "eta1": -8, "g1": 1, "g2": -3}),
        (35, 1, {"eta7": 5, "eta1": -2, "g1": 3, "g2": -1, "g3": 2}),
    ],
    4: [
        (15778, 1, {"eta7": 7, "eta1": -4, "g1": -2}),
        (-10290, 2, {"eta7": 8, "eta1": -5, "g1": 2, "g2": -1}),
        (-4459, 2, {"eta7": 7, "eta1": -4, "g2": 1, "g3": -3}),
        (100842, 2, {"eta7": 11, "eta1": -8, "g1": -2}),
        (595, 0, {"eta7": 5, "eta1": -2, "g2": 2, "g3": 2}),
        (-273, 1, {"eta7": 5, "eta1": -2, "g1": 3, "g3": 1}),
        (-50421, 3, {"eta7": 12, "eta1": -9, "g1": 2, "g2": -1}),
        (-33614, 3, {"eta7": 11, "eta1": -8, "g2": 1, "g3": -3}),
        (-35, 1, {"eta7": 5, "eta1": -2, "g1": 2, "g2": 3, "g3": -1}),
    ],
}

CASES = {
    (5, 1): l5_terms(1, [35, 1360, -1105, 130]),
    (5, 2): l5_terms(2, [130, 1105, 1360, -35]),
    (7, 1): L7[1],
    (7, 3): L7[3],
    (7, 4): L7[4],
}


def _key(ell, name):
    """'eta1' -> eta(tau), 'eta5' -> eta(5 tau), 'g2' -> (q^2, q^(l-2); q^l)_oo."""
    if name.startswith("eta"):
        return (int(name[3:]), 0)
    return (ell, int(name[1:]))


def to_geq(ell, c, s, factors):
    """c q^s prod as c * q^offset * (generalized eta quotient)."""
    ex, offset = {}, Fraction(s)
    for name, e in factors.items():
        d, g = _key(ell, name)
        ex[(d, g)] = ex.get((d, g), 0) + e
        offset -= (
            Fraction(d * e, 24)
            if g == 0
            else e * Fraction(ell, 2) * _p2(Fraction(g, ell))
        )
    return GeneralizedEtaQuotient(ex), offset


def product_series(ell, s, factors, n):
    out = QSeries([0] * s + [1], 0, n)
    for name, e in factors.items():
        d, g = _key(ell, name)
        if g == 0:
            f = etaq(d, prec=n)
        else:
            f = QSeries([1], 0, n)
            for r in (g, ell - g):
                m = r
                while m < n:
                    f = f * QSeries([1] + [0] * (m - 1) + [-1], 0, n)
                    m += ell
        out = out * (f**e if e >= 0 else (1 / f) ** (-e))
    return out


@pytest.mark.parametrize("case", list(CASES))
def test_modular_class_identity(case):
    ell, k = case
    terms = CASES[case]
    shift = Fraction(24 * k - 1, 24 * ell)
    quotients = []
    for c, s, factors in terms:
        G, offset = to_geq(ell, c, s, factors)
        assert offset + shift == 0  # each term has exactly the q-power of G_k
        quotients.append(G)
    # every term transforms like G_k on Gamma_1(l): each ratio is a modular function
    for g in _generators(ell):
        chi = class_multiplier(ell, k, g)
        assert chi is not None
        assert all(geq_multiplier(G, g) == chi for G in quotients)
    # valence formula for F = (G_k - RHS) / E with E the first term
    E = quotients[0]
    bound = Fraction(0)
    for cusp in gamma1_cusps(ell):
        if cusp == math.inf:
            continue
        # G_k at a/c is a combination of alpha((a' tau + b')/d'), a'd' = l
        g_bound = (
            Fraction(-ell, 24)
            if Fraction(cusp).denominator % ell
            else Fraction(-1, 24 * ell)
        )
        low = min(
            [g_bound] + [G.order_at_cusp(cusp) for G in quotients]
        ) - E.order_at_cusp(cusp)
        bound -= gamma1_cusp_width(cusp, ell) * low
    n_max = math.floor(bound + E.order_at_cusp(math.inf) - shift) + 1
    n = n_max + 30  # check well past the bound
    a = a_list(ell * n + k + 1)
    lhs = QSeries([a[ell * m + k] for m in range(n)], 0, n)
    rhs = QSeries([], 0, n)
    for c, s, factors in terms:
        rhs = rhs + product_series(ell, s, factors, n) * c
    assert (lhs - rhs).is_zero()
