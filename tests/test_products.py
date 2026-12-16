from fractions import Fraction

import pytest

from cue_series import (
    QSeries,
    eta_quotient,
    etamake,
    etaq,
    jacprod,
    partition_series,
    prodmake,
    psi,
    qbinomial,
    qpochhammer_series,
    theta3,
    theta4,
)
from cue_series.series import O, q

PREC = 120


def test_euler_pentagonal_number_theorem():
    # The generic product loop against the pentagonal-number fast path.
    product = qpochhammer_series(1, 1, PREC, prec=PREC)
    assert product == etaq(1, prec=PREC)
    assert qpochhammer_series(1, 1, prec=PREC) == product
    assert qpochhammer_series(3, 3, prec=PREC) == etaq(1, prec=PREC).dilate(3)


def test_finite_pochhammer_is_exact():
    f = qpochhammer_series(1, 1, 3)
    assert f.is_exact
    assert f == (1 - q) * (1 - q**2) * (1 - q**3)
    assert qpochhammer_series(0, 1, 2, c=Fraction(1, 2)) == Fraction(1, 2) * (1 - q / 2)


def test_euler_odd_parts_equal_distinct_parts():
    distinct = qpochhammer_series(1, 1, c=-1, prec=PREC)
    odd = 1 / qpochhammer_series(1, 2, prec=PREC)
    assert distinct == odd


def test_jacobi_triple_product():
    for a, b in [(1, 2), (1, 5), (2, 5), (3, 7)]:
        product = (
            qpochhammer_series(a, b, prec=PREC)
            * qpochhammer_series(b - a, b, prec=PREC)
            * qpochhammer_series(b, b, prec=PREC)
        )
        assert jacprod(a, b, prec=PREC) == product


def test_theta_functions_as_eta_quotients():
    assert theta3(prec=PREC) == eta_quotient({1: -2, 2: 5, 4: -2}, prec=PREC)
    assert theta4(prec=PREC) == eta_quotient({1: 2, 2: -1}, prec=PREC)
    assert psi(prec=PREC) == eta_quotient({1: -1, 2: 2}, prec=PREC)


def test_jacobi_four_squares():
    # r_4(n) = 8 * (sum of the divisors of n not divisible by 4)
    r4 = theta3(prec=40) ** 4
    for n in range(1, 40):
        divisors = [d for d in range(1, n + 1) if n % d == 0 and d % 4]
        assert r4[n] == 8 * sum(divisors)


def test_ramanujan_tau():
    delta = q * eta_quotient({1: 24}, prec=7)
    assert delta.coefficients(1, 8) == [1, -24, 252, -1472, 4830, -6048, -16744]
    assert delta.prec == 8


def test_ramanujan_congruences():
    p = partition_series(300)
    assert (p.sift(5, 4) % 5).is_zero()
    assert (p.sift(7, 5) % 7).is_zero()
    assert (p.sift(11, 6) % 11).is_zero()
    assert not (p.sift(5, 3) % 5).is_zero()


def test_ramanujans_most_beautiful_identity():
    # sum p(5n+4) q^n = 5 (q^5; q^5)^5 / (q; q)^6
    prec = 60
    lhs = partition_series(5 * prec).sift(5, 4)
    assert lhs.prec == prec
    assert lhs == 5 * eta_quotient({5: 5, 1: -6}, prec=prec)


def test_qbinomial():
    assert str(qbinomial(4, 2)) == "1 + q + 2*q^2 + q^3 + q^4"
    assert qbinomial(5, 0) == 1
    assert qbinomial(3, 5).is_zero()
    assert qbinomial(10, 4)(1) == 210
    # q-Pascal: [n, k] = [n-1, k-1] + q^k [n-1, k]
    assert qbinomial(9, 4) == qbinomial(8, 3) + q**4 * qbinomial(8, 4)


def test_prodmake_rogers_ramanujan():
    # sum q^(n^2) / (q; q)_n = 1 / (q, q^4; q^5)_oo
    prec = 100
    total = QSeries([0], prec=prec)
    n = 0
    while n * n < prec:
        total += q ** (n * n) / qpochhammer_series(1, 1, n, prec=prec)
        n += 1
    expected = {k: -1 for k in range(1, prec) if k % 5 in (1, 4)}
    assert prodmake(total) == expected


def test_prodmake_fractional_exponents():
    # (1 - q)^(1/2) to second order
    half = 1 - q / 2 - q**2 / 8 + O(q**3)
    assert prodmake(half)[1] == Fraction(1, 2)


def test_prodmake_rejects_bad_input():
    with pytest.raises(ValueError, match="constant term 1"):
        prodmake(2 + q + O(q**5))
    with pytest.raises(ValueError, match="nmax"):
        prodmake(1 + q)
    with pytest.raises(ValueError, match="precision"):
        prodmake(1 + q + O(q**5), nmax=5)


def test_etamake_round_trip():
    exponents = {1: -1, 2: 5, 4: -2, 6: 3}
    assert etamake(eta_quotient(exponents, prec=80)) == exponents
    assert etamake(QSeries([1], prec=20)) == {}


def test_precision_must_be_positive():
    for build in (etaq, theta3, partition_series):
        with pytest.raises(ValueError, match="positive"):
            build(prec=0)
    with pytest.raises(ValueError, match="needs prec"):
        qpochhammer_series(1, 1)
