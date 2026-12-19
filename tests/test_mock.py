"""Appell-Lerch sums and automatic proofs of the fifth order mock theta conjectures.

The building blocks of cue_series.mock are checked against their definitions,
and six of Ramanujan's ten fifth order identities (the mock theta conjectures,
in the form of Hickerson-Mortenson, arXiv:1208.1421, Section 5) are proved
from Andrews' Hecke-type double sums (Trans. AMS 293 (1986), Theorem 9),
which are the cited input. MOCK_THETA.md describes the method.
"""

import pytest

from cue_series import QSeries
from cue_series.mock import (
    J,
    Mono,
    Term,
    _change_z,
    _g_series,
    _g_to_m,
    _hecke_series,
    _hecke_to_m,
    _m_series,
    _m_shift,
    _m_split,
    appell_lerch,
    expand,
    hecke,
    jtheta,
    prove_mock_identity,
    theta_const,
    universal_g,
)

P = 80


def qm(e, sign=1):
    return Mono(sign, e)


def poch(sign, a, step, n, prec):
    """prod_{k<n} (1 - sign q^(a + k step)), a > 0."""
    s = QSeries([1], 0, prec)
    for k in range(n):
        e = a + k * step
        if e < prec:
            s = s * QSeries([1] + [0] * (e - 1) + [-sign], 0, prec)
    return s


def mono_series(e, prec):
    return QSeries([0] * e + [1], 0, prec) if e < prec else QSeries([], 0, prec)


def eulerian(terms, prec):
    total = QSeries([], 0, prec)
    for e, num, den in terms:
        if e < prec:
            total = total + mono_series(e, prec) * num / den
    return total


def f0(p):
    return eulerian([(n * n, 1, poch(-1, 1, 1, n, p)) for n in range(40)], p)


def f1(p):
    return eulerian([(n * n + n, 1, poch(-1, 1, 1, n, p)) for n in range(40)], p)


def F0(p):
    return eulerian([(2 * n * n, 1, poch(1, 1, 2, n, p)) for n in range(40)], p)


def F1(p):
    return eulerian(
        [(2 * n * n + 2 * n, 1, poch(1, 1, 2, n + 1, p)) for n in range(40)], p
    )


def phi0(p):
    return eulerian([(n * n, poch(-1, 1, 2, n, p), 1) for n in range(40)], p)


def psi1(p):
    return eulerian([(n * (n + 1) // 2, poch(-1, 1, 1, n, p), 1) for n in range(60)], p)


def Jam(a, m):
    return jtheta(qm(a), qm(m))


def Jbar(a, m):
    return jtheta(qm(a, -1), qm(m))


def c(value, e=0):
    return theta_const(value, qm(e))


# -- building blocks ---------------------------------------------------------


def test_jtheta_is_the_triple_product():
    for a, n in [(2, 5), (1, 3), (3, 7)]:
        for sign in (1, -1):
            direct = (
                poch(sign, a, n, P, P)
                * poch(sign, n - a, n, P, P)
                * poch(1, n, n, P, P)
            )
            assert (jtheta(qm(a, sign), qm(n)).series(P) - direct).is_zero()


def test_jtheta_quasiperiodicity_and_zeros():
    # j(Q^k x; Q) = (-1)^k Q^(-k(k-1)/2) x^(-k) j(x; Q)   (HM (2.2a))
    x, Q = qm(2, -1), qm(5)
    for k in (1, 3, -2):
        lhs = jtheta(Q**k * x, Q)
        rhs = (
            jtheta(x, Q)
            * Mono((-1) ** (k % 2), 0)
            * (Q ** (-(k * (k - 1) // 2)))
            * x ** (-k)
        )
        assert lhs == rhs
    assert jtheta(qm(10), qm(5)).is_zero


def test_appell_lerch_evaluations():
    # HM Corollary 3.2
    assert (_m_series(qm(1), qm(2), qm(0, -1), 30) - QSeries([1], 0, 30) / 2).is_zero()
    assert _m_series(qm(0, -1), qm(2), qm(1), 30).is_zero()


def test_change_of_z():
    x, Q = qm(14), qm(30)
    diff = _m_series(x, Q, qm(4), P) - _m_series(x, Q, qm(0, -1), P)
    assert (diff - _change_z(x, Q, qm(4), qm(0, -1)).series(P)).is_zero()


@pytest.mark.parametrize("k, zp", [(2, qm(0, -1)), (3, qm(1))])
def test_splitting(k, zp):
    x, Q, z = qm(2), qm(3), qm(0, -1)
    assert (_m_series(x, Q, z, P) - expand(_m_split(x, Q, z, k, zp), P)).is_zero()


@pytest.mark.parametrize("k", [2, -3])
def test_shift_in_x(k):
    x, Q, z = qm(2), qm(3), qm(0, -1)
    polys, coeff = _m_shift(x, Q, k)
    rhs = [Term(theta_const(1, m)) for m in polys] + [
        appell_lerch(x, Q, z, theta_const(1, coeff))
    ]
    assert (_m_series(Q**k * x, Q, z, P) - expand(rhs, P)).is_zero()


def test_universal_g_in_appell_lerch_sums():
    x, Q = qm(2), qm(10)
    assert (_g_series(x, Q, P) - expand(_g_to_m(x, Q), P)).is_zero()


@pytest.mark.parametrize(
    "abc, x, y, Q",
    [
        ((3, 7, 3), qm(2), qm(2), qm(1)),
        ((1, 4, 1), qm(3), qm(5), qm(4)),
        ((1, 2, 1), qm(1), qm(1, -1), qm(1)),
    ],
)
def test_hecke_master_formula(abc, x, y, Q):
    """HM Theorem 1.3 against the double sum itself."""
    a, b, cc = abc
    assert (
        expand(_hecke_to_m(a, b, cc, x, y, Q), P) - _hecke_series(a, b, cc, x, y, Q, P)
    ).is_zero()


# -- the mock theta conjectures ----------------------------------------------

iJ1, iJ2 = J(1).inverse(), J(2).inverse()
PRE_PHI = J(2) / (J(1) * J(4))  # (-q; q^2)_oo / (q^2; q^2)_oo
PRE_PSI = J(2) / J(1) ** 2  # (-q; q)_oo / (q; q)_oo

# name: (Andrews' Hecke form, Ramanujan's identity (HM (5.x)), Eulerian series)
CASES = {
    "f0": (
        [
            hecke(3, 7, 3, qm(2), qm(2), qm(1), iJ1),
            hecke(3, 7, 3, qm(7), qm(7), qm(1), iJ1 * qm(3)),
        ],
        [Term(Jam(5, 10) * Jam(2, 5) * iJ1), universal_g(qm(2), qm(10), c(-2, 2))],
        f0,
    ),
    "f1": (
        [
            hecke(3, 7, 3, qm(3), qm(3), qm(1), iJ1),
            hecke(3, 7, 3, qm(8), qm(8), qm(1), iJ1 * qm(4)),
        ],
        [Term(Jam(5, 10) * Jam(1, 5) * iJ1), universal_g(qm(4), qm(10), c(-2, 3))],
        f1,
    ),
    "F0": (
        [
            hecke(3, 7, 3, qm(4), qm(6), qm(2), iJ2),
            hecke(3, 7, 3, qm(14), qm(16), qm(2), iJ2 * qm(7, -1)),
        ],
        [
            Term(c(1)),
            universal_g(qm(1), qm(5), c(1, 1)),
            Term(J(10) * Jbar(5, 20) / Jam(4, 10) * qm(1, -1)),
        ],
        F0,
    ),
    "F1": (
        [
            hecke(3, 7, 3, qm(6), qm(8), qm(2), iJ2),
            hecke(3, 7, 3, qm(16), qm(18), qm(2), iJ2 * qm(9, -1)),
        ],
        [universal_g(qm(2), qm(5), c(1, 1)), Term(J(10) * Jbar(5, 20) / Jam(2, 10))],
        F1,
    ),
    "phi0": (
        [
            hecke(1, 4, 1, qm(3), qm(5), qm(4), PRE_PHI),
            hecke(1, 4, 1, qm(13), qm(15), qm(4), PRE_PHI * qm(7)),
        ],
        [
            universal_g(qm(1, -1), qm(5, -1), c(1, 1)),
            Term(J(10) * jtheta(qm(2, -1), qm(5, -1)) / Jam(2, 10)),
        ],
        phi0,
    ),
    "psi1": (
        [
            hecke(1, 4, 1, qm(2), qm(3), qm(2), PRE_PSI),
            hecke(1, 4, 1, qm(7), qm(8), qm(2), PRE_PSI * qm(4)),
        ],
        [universal_g(qm(4), qm(10), c(1, 3)), Term(J(5) * Jam(3, 10) / Jam(1, 5))],
        psi1,
    ),
}


@pytest.mark.parametrize("name", list(CASES))
def test_inputs_match_the_eulerian_series(name):
    """Andrews' Hecke form and Ramanujan's right side both equal the definition."""
    hecke_side, ramanujan_side, eul = CASES[name]
    e = eul(100)
    assert (expand(hecke_side, 100) - e).is_zero()
    assert (expand(ramanujan_side, 100) - e).is_zero()


def _prove(name):
    hecke_side, ramanujan_side, _ = CASES[name]
    return prove_mock_identity(
        hecke_side + [t.scaled(-1) for t in ramanujan_side], check_prec=100
    )


@pytest.mark.parametrize(
    "name, level",
    [
        ("psi1", 180),
        ("phi0", 360),
        pytest.param("f0", 480, marks=pytest.mark.slow),
        pytest.param("f1", 480, marks=pytest.mark.slow),
        pytest.param("F0", 960, marks=pytest.mark.slow),
        pytest.param("F1", 960, marks=pytest.mark.slow),
    ],
)
def test_mock_theta_conjecture(name, level):
    """The Appell-Lerch sums cancel; the theta identity left is proved on Gamma_1(N)."""
    result = _prove(name)
    assert result.holds, result.summary()
    assert not result.mock_remaining
    assert any(r.detail and r.detail["level"] == level for r in result.theta_results)


def test_a_false_identity_is_rejected():
    hecke_side, ramanujan_side, _ = CASES["psi1"]
    wrong = [ramanujan_side[0], Term(ramanujan_side[1].coeff * 2)]
    result = prove_mock_identity(
        hecke_side + [t.scaled(-1) for t in wrong], check_prec=60
    )
    assert not result.holds
