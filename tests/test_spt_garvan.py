"""Garvan's class of the l-dissections of a(n) = 12 spt(n) + (24n - 1) p(n).

For l = 5, 7, 13 let k be the residue with 24k = 1 (mod l): k = 4, 5, 6. In this
class the projection of Garvan's harmonic Maass form A keeps the non-holomorphic
terms with l | m, and they are chi_12(l) l times those of A(l tau). So

    alpha_l(tau) = q^(1 - l/24) G_k(q) - chi_12(l) l alpha(l tau)
                 = q^(-l/24) (q G_k(q) - chi_12(l) l sum_n a(n) q^(ln))

is holomorphic on the upper half-plane (Garvan, Congruences for Andrews'
spt-function modulo powers of 5, 7 and 13, Trans. AMS 364 (2012),
arXiv:1011.1955, proof of Theorem 2.2). Garvan's identities (his (2.23) and
Theorems 3.1, 3.11 and 3.20 with a = 1) are

    q G_k(q) - chi_12(l) l sum_n a(n) q^(ln) = (Eis_l / J_l) Phi_l(q J_l^e / J_1^e),

with e = 24/(l - 1), J_d = (q^d; q^d)_oo, the weight-2 Eisenstein series
Eis_l = (l E_2(q^l) - E_2(q))/(l - 1) on Gamma_0(l), and the polynomials Phi_l of
GARVAN. We prove them as the modular classes of test_spt_dissections.py are
proved: D = alpha_l(tau) eta(l tau) - Eis_l Phi_l(Y) is a weight-2 form on
Gamma_1(l) with trivial multiplier (checked on generators), holomorphic on the
upper half-plane, with orders at the cusps bounded below through the expansion
of alpha_l in terms of A; by the valence formula it vanishes once its expansion
vanishes far enough. Andrews' congruences spt(5n+4) = 0 (mod 5),
spt(7n+5) = 0 (mod 7), spt(13n+6) = 0 (mod 13) and Garvan's congruences
spt(l^2 n - s_l) - chi_12(l) l spt(n) = 0 (mod l^2), s_l = (l^2 - 1)/24
(his (3.24), (3.47), (3.66)), follow; both are also checked numerically.
"""

import math
from fractions import Fraction

import mpmath
import pytest

from cue_series import (
    GeneralizedEtaQuotient,
    QSeries,
    gamma1_cusp_width,
    gamma1_cusps,
    partition_series,
)
from cue_series.eta import _eta_multiplier
from cue_series.products import etaq
from test_spt_dissections import _generators, a_list, class_multiplier, geq_multiplier

# l: (k, chi_12(l), coefficients of Phi_l, lowest power first)
PHI13 = [1, 11, 108, 190, 140, 54, 11, 1]  # Phi_13 = sum 13^(i+1) PHI13[i] X^i
GARVAN = {
    5: (4, -1, [-5, 5**4]),
    7: (5, -1, [-7, 3 * 7**3, 7**5]),
    13: (6, 1, [c * 13 ** (i + 1) for i, c in enumerate(PHI13)]),
}
EXTRA = 30  # coefficients compared beyond the valence bound
# the congruences are checked numerically for arguments below N_CONGRUENCE
N_CONGRUENCE = 100_000
# the cancellation of the non-holomorphic terms is tabulated for m < M_CANCEL
M_CANCEL = 2000
# the series facts behind the mod l^2 congruences are checked to O(q^N_SQUARE)
N_SQUARE = 400


def chi12(n):
    return {1: 1, 11: 1, 5: -1, 7: -1}.get(n % 12, 0)


def y_exponent(ell):
    """e with Y = (eta(l tau)/eta(tau))^e = q J_l^e/J_1^e a Hauptmodul of Gamma_0(l)."""
    assert 24 % (ell - 1) == 0
    return 24 // (ell - 1)


# -- the series ------------------------------------------------------------------


def eisenstein(ell, n):
    """Eis_l = (l E_2(q^l) - E_2(q))/(l - 1) = 1 + 24/(l-1) sum sigma*(m) q^m to O(q^n),
    with sigma*(m) the sum of the divisors of m prime to l."""
    s = [0] * n
    for d in range(1, n):
        if d % ell:
            for m in range(d, n, d):
                s[m] += d
    c = 24 // (ell - 1)
    return QSeries([1] + [c * s[m] for m in range(1, n)], 0, n)


def lhs_series(ell, n, a):
    """q G_k(q) - chi_12(l) l sum_m a(m) q^(lm) to O(q^n)."""
    k, chi, _ = GARVAN[ell]
    gk = QSeries([0] + [a[ell * m + k] for m in range(n - 1)], 0, n)
    dil = QSeries.from_dict({ell * m: a[m] for m in range(n) if ell * m < n}, n)
    return gk - dil * (chi * ell)


def rhs_series(ell, n):
    """(Eis_l / J_l) Phi_l(q J_l^e / J_1^e) to O(q^n)."""
    _, _, coeffs = GARVAN[ell]
    e = y_exponent(ell)
    Jl, J1 = etaq(ell, prec=n), etaq(1, prec=n)
    Y = QSeries([0, 1], 0, n) * (Jl / J1) ** e
    P = QSeries([], 0, n)
    for i, c in enumerate(coeffs):
        P = P + Y**i * c
    return eisenstein(ell, n) / Jl * P


def d_series(ell, n, a):
    """The expansion of D = alpha_l eta(l tau) - Eis_l Phi_l(Y), to O(q^n).

    alpha_l eta(l tau) = J_l (q G_k - chi l sum a(m) q^(lm)): no fractional power."""
    return etaq(ell, prec=n) * (lhs_series(ell, n, a) - rhs_series(ell, n))


# -- step 1: the non-holomorphic parts cancel ----------------------------------------


def nonholomorphic_cancellation(ell, m_max=M_CANCEL):
    """Bookkeeping of the cancellation, for 0 < m < m_max with gcd(m, 6) = 1.

    The non-holomorphic part of A is sum_m c chi_12(m) m h(m^2 tau), with
    h(z) = Gamma(-1/2, pi Im(z)/6) e(-z/24) (Garvan, (2.1)-(2.5)). The class-k
    projection (1/l) sum_j e(-j(24k-1)/(24l)) A((tau+j)/l) multiplies the term m
    by (1/l) sum_j e(-j(k + (m^2-1)/24)/l), which is 1 if l | k + (m^2-1)/24 and 0
    otherwise, and replaces h(m^2 tau) by h(m^2 tau / l). For each m we check that
    the term survives exactly when l | m, and that it is then chi_12(l) l times the
    term m/l of A(l tau), which is chi_12(m/l) (m/l) h((m/l)^2 l tau)."""
    k, chi, _ = GARVAN[ell]
    kept = 0
    for m in range(1, m_max):
        if math.gcd(m, 6) != 1:
            continue
        survives = (k + (m * m - 1) // 24) % ell == 0
        assert survives == (m % ell == 0)
        if survives:
            mp = m // ell
            assert chi12(m) * m == chi * ell * chi12(mp) * mp
            assert Fraction(m * m, ell) == mp * mp * ell
            kept += 1
    return kept


# -- step 2: multipliers on Gamma_1(l) -----------------------------------------------


def dilate_multiplier(ell, g):
    """chi with A(l g tau) = chi (c tau + d)^(3/2) A(l tau) for g in Gamma_1(l), c >= 0.

    l g tau = g* (l tau) with g* = (a, l b; c/l, d), and c/l (l tau) + d = c tau + d,
    so chi = 1/nu_eta(g*) by Garvan's Theorem 2.1."""
    a, b, c, d = g
    return (-_eta_multiplier((a, ell * b, c // ell, d))) % 1


def check_multipliers(ell):
    """alpha_l eta(l tau) and Y have trivial multiplier on generators of Gamma_1(l)."""
    k, _, _ = GARVAN[ell]
    eta_l = GeneralizedEtaQuotient({(ell, 0): 1})
    Y = GeneralizedEtaQuotient({(ell, 0): y_exponent(ell), (1, 0): -y_exponent(ell)})
    gens = _generators(ell)
    for g in gens:
        chi = class_multiplier(ell, k, g)  # the projection of A
        assert chi is not None
        assert chi == dilate_multiplier(ell, g)  # the dilate A(l tau): the same
        assert (chi + geq_multiplier(eta_l, g)) % 1 == 0  # times eta(l tau): trivial
        assert geq_multiplier(Y, g) == 0
    return len(gens)


# -- step 3: orders at the cusps, and the valence bound -------------------------------


def alpha_bounds(ell, cusp):
    """Lower bounds for the invariant orders at a/c of the projection and of the dilate.

    G_k-hat(g_s tau) is a combination of A((a' tau + b')/d'), a'd' = l, with a' = l
    for one j if l does not divide c and never if it does (Lemma spt-cusp). And
    l g_s = gamma (a', b'; 0, d') with a' = l exactly when l | c. The holomorphic part
    of A((a' tau + b')/d') has lowest exponent -a'/(24 d')."""
    big, small = Fraction(-ell, 24), Fraction(-1, 24 * ell)
    if Fraction(cusp).denominator % ell:
        return big, small
    return small, big


def valence_data(ell):
    """The valence bound for D on Gamma_1(l), with the cusp data."""
    e = y_exponent(ell)
    deg = len(GARVAN[ell][2]) - 1
    eta_l = GeneralizedEtaQuotient({(ell, 0): 1})
    Y = GeneralizedEtaQuotient({(ell, 0): e, (1, 0): -e})
    cusps = gamma1_cusps(ell)
    index = sum(gamma1_cusp_width(c, ell) for c in cusps)
    bound = Fraction(2 * index, 12)  # the number of zeros of a weight-2 form
    rows = []
    for cusp in cusps:
        if cusp == math.inf:
            continue
        w = gamma1_cusp_width(cusp, ell)
        proj, dil = alpha_bounds(ell, cusp)
        lhs = min(proj, dil) + eta_l.order_at_cusp(cusp)
        # Eis_l has order >= 0 at every cusp
        rhs = min(i * Y.order_at_cusp(cusp) for i in range(deg + 1))
        low = min(lhs, rhs)
        bound -= w * low
        rows.append(
            dict(
                cusp=cusp,
                width=w,
                proj=proj,
                dil=dil,
                eta=eta_l.order_at_cusp(cusp),
                lhs=lhs,
                rhs=rhs,
                contribution=-w * low,
            )
        )
    return dict(index=index, zeros=Fraction(2 * index, 12), bound=bound, cusps=rows)


def prove(ell):
    """Prove Garvan's identity for l; returns the proof data."""
    kept = nonholomorphic_cancellation(ell)
    gens = check_multipliers(ell)
    V = valence_data(ell)
    needed = math.floor(V["bound"]) + 1  # D = O(q^needed) forces D = 0
    n = needed + EXTRA
    k = GARVAN[ell][0]
    a = a_list(ell * n + k + 1)
    D = d_series(ell, n, a)
    assert D.is_zero()
    return dict(V, kept=kept, gens=gens, needed=needed, compared=n)


# -- step 4: the congruences ------------------------------------------------------


def spt_list(N):
    a = a_list(N)
    p = partition_series(N)
    out = []
    for n in range(N):
        num = a[n] - (24 * n - 1) * int(p[n])
        assert num % 12 == 0
        out.append(num // 12)
    return out


def andrews_derivation(ell):
    """The formula mod l gives a(ln+k) = 0, hence spt(ln+k) = 0 (mod l)."""
    k, chi, coeffs = GARVAN[ell]
    assert (24 * k - 1) % ell == 0  # (24(ln+k) - 1) p(ln+k) = 0 (mod l)
    assert all(c % ell == 0 for c in coeffs) and (chi * ell) % ell == 0
    assert 24 % (ell - 1) == 0  # Eis_l, J_l, J_1 have integer coefficients
    assert math.gcd(12, ell) == 1
    return True


def e2_series(n):
    sig = [0] * n
    for d in range(1, n):
        for m in range(d, n, d):
            sig[m] += d
    return QSeries([1] + [-24 * sig[m] for m in range(1, n)], 0, n)


def square_derivation(ell, n):
    """The formula mod l^2 at q^(l m) gives Garvan's congruence mod l^2.

    Phi_l(Y) = chi l (mod l^2), so the class q^(lm) of the right side is
    chi l [U_l(Eis_l)/J_1]_m (mod l^2); U_l(Eis_l) = Eis_l, as sigma*(lm) = sigma*(m),
    and Eis_l = E_2 (mod l), as 24/(l-1) = -24 (mod l) and sigma*(m) = sigma(m)
    (mod l). So sum (a(l^2 m - s) - chi l a(m)) q^m = chi l E_2/J_1 (mod l^2),
    which is also sum (dp(l^2 m - s) - chi l dp(m)) q^m, dp(n) = (24n-1)p(n),
    since -E_2/J_1 = sum dp(n) q^n and l^2 | 24(l^2 m - s) - 1. The facts about
    series are checked to O(q^n), the class q^(lm) of the identity included."""
    k, chi, coeffs = GARVAN[ell]
    s = (ell * ell - 1) // 24
    assert coeffs[0] == chi * ell and all(c % ell**2 == 0 for c in coeffs[1:])
    assert ell * (ell - 1) + k == ell * ell - s  # n = lm - 1 in a(ln + k)
    assert 24 * s + 1 == ell**2  # so l^2 | 24(l^2 m - s) - 1
    assert (24 // (ell - 1) + 24) % ell == 0
    assert (eisenstein(ell, ell * n).sift(ell) - eisenstein(ell, n)).is_zero()
    E2 = e2_series(n)
    assert all(int((eisenstein(ell, n) - E2)[m]) % ell == 0 for m in range(n))
    # the intermediate congruence: sum (a(l^2 m - s) - chi l a(m)) q^m = chi l E_2/J_1
    a = a_list(ell * ell * n)
    lhs = QSeries([a[ell * ell * m - s] if m else 0 for m in range(n)], 0, n) - QSeries(
        a[:n], 0, n
    ) * (chi * ell)
    rhs = E2 / etaq(1, prec=n) * (chi * ell)
    assert all(int((lhs - rhs)[m]) % ell**2 == 0 for m in range(n))
    return True


@pytest.fixture(scope="module")
def spt_values():
    return spt_list(N_CONGRUENCE)


# -- the tests -------------------------------------------------------------------


@pytest.mark.parametrize("ell", sorted(GARVAN))
def test_garvan_identity(ell):
    """Garvan's identity for the class 24k = 1 (mod l), on Gamma_1(l)."""
    R = prove(ell)
    assert R["kept"] > 0
    assert R["needed"] < R["compared"]


def test_eisenstein_numerically():
    """A sanity check of Lemma spt-Eis2: Eis_l(g tau) = (c tau + d)^2 Eis_l(tau)."""
    mpmath.mp.dps = 30
    eps = mpmath.mpf(10) ** -32

    def e2(tau):
        q = mpmath.exp(2j * mpmath.pi * tau)
        s, n, t = mpmath.mpf(0), 1, mpmath.mpf(1)
        while abs(t) > eps or n < 5:
            t = n * q**n / (1 - q**n)
            s += t
            n += 1
        return 1 - 24 * s

    def eis(ell, tau):
        return (ell * e2(ell * tau) - e2(tau)) / (ell - 1)

    for ell in GARVAN:
        for a, b, c, d in [
            (1, 0, ell, 1),
            (1, 1, ell, ell + 1),
            (ell + 1, 1, ell, 1),
            (1, 0, 2 * ell, 1),
        ]:
            assert a * d - b * c == 1 and c % ell == 0
            tau = mpmath.mpc(mpmath.mpf(1 - 3 * d) / (3 * c), mpmath.mpf(1) / c)
            lhs = eis(ell, (a * tau + b) / (c * tau + d))
            rhs = (c * tau + d) ** 2 * eis(ell, tau)
            assert abs(lhs - rhs) < mpmath.mpf(10) ** -20 * (1 + abs(rhs))


@pytest.mark.parametrize("ell", sorted(GARVAN))
def test_andrews_congruence(ell, spt_values):
    """spt(ln + k) = 0 (mod l), derived from the identity and checked numerically."""
    assert andrews_derivation(ell)
    k = GARVAN[ell][0]
    assert all(spt_values[n] % ell == 0 for n in range(k, N_CONGRUENCE, ell))


@pytest.mark.parametrize("ell", sorted(GARVAN))
def test_garvan_square_congruence(ell, spt_values):
    """spt(l^2 n - s_l) - chi_12(l) l spt(n) = 0 (mod l^2): derived, and checked."""
    assert square_derivation(ell, N_SQUARE)
    _, chi, _ = GARVAN[ell]
    s = (ell * ell - 1) // 24
    ns = range(1, (N_CONGRUENCE + s) // ell**2)
    assert all(
        (spt_values[ell * ell * n - s] - chi * ell * spt_values[n]) % ell**2 == 0
        for n in ns
    )
