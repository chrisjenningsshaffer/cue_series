import math
from fractions import Fraction

import pytest
import sympy

from cue_series import (
    EtaQuotient,
    eta_quotient,
    etamake,
    gamma0_cusps,
    gamma0_index,
    prove_eta_identity,
    q,
    series,
    theta3,
)

DELTA = EtaQuotient({1: 24})
THETA3 = EtaQuotient({1: -2, 2: 5, 4: -2})


def test_construction_and_printing():
    f = EtaQuotient({4: -2, 2: 5, 1: -2, 3: 0})
    assert f.exponents == {1: -2, 2: 5, 4: -2}
    assert repr(f) == "EtaQuotient({1: -2, 2: 5, 4: -2})"
    assert str(f) == "eta(2*tau)^5 / (eta(tau)^2 * eta(4*tau)^2)"
    assert str(EtaQuotient({1: 1, 2: -1})) == "eta(tau) / eta(2*tau)"
    assert str(EtaQuotient({3: -1})) == "1 / eta(3*tau)"
    assert str(EtaQuotient()) == "1"
    for bad in ({0: 1}, {-2: 1}, {1: Fraction(1, 2)}):
        with pytest.raises(ValueError):
            EtaQuotient(bad)


def test_weight():
    assert DELTA.weight == 12
    assert THETA3.weight == Fraction(1, 2)
    assert EtaQuotient({1: 1, 2: -1}).weight == 0


def test_algebra():
    f = EtaQuotient({1: 2, 11: 2})
    g = EtaQuotient({1: 1, 2: -1})
    assert (f * g).exponents == {1: 3, 2: -1, 11: 2}
    assert (f / g).exponents == {1: 1, 2: 1, 11: 2}
    assert f / f == EtaQuotient()
    assert g**-3 == EtaQuotient({1: -3, 2: 3})
    assert len({f, EtaQuotient({11: 2, 1: 2})}) == 1


def test_order_at_infinity_is_the_leading_power_of_q():
    assert DELTA.order_at_cusp(math.inf) == 1
    assert EtaQuotient({1: 1}).order_at_cusp(math.inf) == Fraction(1, 24)
    assert EtaQuotient({5: 5, 1: -1}).order_at_cusp(math.inf) == 1
    for infinity in (math.inf, sympy.oo, (1, 0), (-1, 0)):
        assert THETA3.order_at_cusp(infinity) == 0


def test_invariant_order():
    f = EtaQuotient({1: 2, 11: 2})
    assert f.order_at_cusp(0) == Fraction(1, 11)
    assert THETA3.order_at_cusp(0) == 0
    assert THETA3.order_at_cusp(Fraction(1, 2)) == Fraction(1, 4)
    assert all(isinstance(THETA3.order_at_cusp(c), Fraction) for c in (0, math.inf))


def test_order_depends_only_on_the_denominator():
    f = EtaQuotient({1: 3, 2: -1, 6: 4, 12: -2})
    for cusp in (
        Fraction(1, 6),
        Fraction(5, 6),
        (5, 6),
        (-10, 12),
        sympy.Rational(7, 6),
    ):
        assert f.order_at_cusp(cusp) == f.order_at_cusp(Fraction(1, 6))
    assert f.order_at_cusp(3) == f.order_at_cusp(0) == f.order_at_cusp((0, 1))


def test_order_with_level_scales_by_the_cusp_width():
    f = EtaQuotient({1: 2, 11: 2})
    assert f.order_at_cusp(0, level=11) == 1
    assert f.order_at_cusp(math.inf, level=11) == 1
    assert f.order_at_cusp(0, level=22) == 2
    assert THETA3.order_at_cusp(Fraction(1, 2), level=4) == Fraction(1, 4)
    assert THETA3.order_at_cusp(Fraction(1, 2), level=8) == Fraction(1, 2)
    with pytest.raises(ValueError, match="multiple"):
        THETA3.order_at_cusp(0, level=6)


@pytest.mark.parametrize(
    "exponents, level",
    [
        ({1: 24}, 1),
        ({1: 2, 11: 2}, 11),
        ({1: -2, 2: 5, 4: -2}, 4),
        ({1: -2, 2: 5, 4: -2}, 16),
        ({1: 1, 2: -1, 3: 4, 6: 2, 12: -5}, 12),
        ({2: 3, 9: -1, 18: 7, 36: 1}, 72),
        ({5: 5, 1: -1}, 25),
        ({1: 1, 2: -1}, 2),
    ],
)
def test_valence_formula(exponents, level):
    # An eta quotient has no zeros or poles in the upper half plane, so its
    # orders at the cusps add up to weight * index / 12.
    f = EtaQuotient(exponents)
    total = sum(f.order_at_cusp(cusp, level=level) for cusp in gamma0_cusps(level))
    assert total == f.weight * gamma0_index(level) / 12


def test_bad_cusps():
    with pytest.raises(ValueError):
        DELTA.order_at_cusp((0, 0))
    for bad in ("oo", 0.5, (1, 2, 3), (1.0, 2)):
        with pytest.raises(TypeError):
            DELTA.order_at_cusp(bad)


def test_series_of_an_eta_quotient_with_integral_leading_power():
    delta = series(DELTA, 6)
    assert delta.coefficients(1, 7) == [1, -24, 252, -1472, 4830, -6048]
    assert series(THETA3, 50) == theta3(prec=51)


def test_fractional_leading_power_is_reported():
    with pytest.raises(NotImplementedError, match="integer powers"):
        series(EtaQuotient({1: 1}), 5)
    # The product part is still available.
    f = EtaQuotient({1: 1, 2: -1})
    assert str(eta_quotient(f.exponents, prec=4)) == "1 - q - q^3 + O(q^4)"


def test_eta_quotients_inside_sympy_expressions():
    assert str(series(q / DELTA, 1)) == "1 + 24*q + O(q^2)"
    assert series(q**-1 * DELTA, 3) == eta_quotient({1: 24}, prec=4)
    assert series(DELTA + DELTA, 3) == 2 * series(DELTA, 3)
    assert series(2 * DELTA - DELTA, 3) == series(DELTA, 3)
    assert series(-DELTA, 2) == -series(DELTA, 2)
    assert isinstance(DELTA + 1, sympy.Expr)


def test_an_identity_between_eta_quotients():
    # Jacobi: theta_3^4 = theta_4^4 + theta_2^4
    theta4_to_4 = EtaQuotient({1: 8, 2: -4})
    theta2_to_4 = 16 * EtaQuotient({2: -4, 4: 8})
    difference = series(THETA3**4 - theta4_to_4 - theta2_to_4, 200)
    assert difference.is_zero() and difference.prec == 201


def test_round_trip_through_etamake():
    f = EtaQuotient({1: -1, 2: 5, 4: -2, 6: 3})
    assert EtaQuotient(etamake(eta_quotient(f.exponents, prec=80))) == f


def test_newman_conditions():
    theta4_to_4 = EtaQuotient({1: 8, 2: -4})
    assert not theta4_to_4.is_modular(2)
    assert theta4_to_4.is_modular(4) and theta4_to_4.is_modular(8)
    assert not EtaQuotient({4: 24}).is_modular(6)  # 6 is not a multiple of 4
    assert DELTA.is_modular(1)
    assert EtaQuotient().is_modular(1)
    assert not THETA3.is_modular(4)  # weight 1/2
    assert not EtaQuotient({1: 2}).is_modular(24)  # sum(d * r_d) = 2


def test_minimal_level():
    assert DELTA.minimal_level() == 1
    assert EtaQuotient().minimal_level() == 1
    assert EtaQuotient({1: 8, 2: -4}).minimal_level() == 4
    assert EtaQuotient({1: 1, 23: 1}).minimal_level() == 23
    assert EtaQuotient({1: 2, 11: 2}).minimal_level() == 11
    assert EtaQuotient({1: 2}).minimal_level() is None
    assert THETA3.minimal_level() is None
    for f in (EtaQuotient({1: 8, 2: -4}), EtaQuotient({3: 1, 21: 1})):
        level = f.minimal_level()
        assert f.is_modular(level) and f.is_modular(5 * level)
        assert not any(f.is_modular(n) for n in range(1, level))


def test_character():
    assert DELTA.character() == 1
    assert EtaQuotient({1: 2, 11: 2}).character() == 1
    assert EtaQuotient({1: 1, 23: 1}).character() == -23
    assert EtaQuotient({3: 1, 21: 1}).character() == -7
    assert EtaQuotient({2: 4, 4: -2, 8: 2}).character() == 1  # 2^4 * 4^-2 * 8^2
    assert EtaQuotient({1: 3, 2: 1, 4: -2, 8: 2}).character() == 2
    with pytest.raises(ValueError, match="integer weight"):
        THETA3.character()


JACOBI = [
    (1, THETA3**4),
    (-1, EtaQuotient({1: 8, 2: -4})),
    (-16, EtaQuotient({2: -4, 4: 8})),
]


def test_prove_jacobis_identity():
    result = prove_eta_identity(JACOBI)
    assert result.holds and bool(result)
    assert (result.level, result.weight, result.character) == (4, 2, 1)
    assert result.cusp_orders == {0: 0, Fraction(1, 2): 0, math.inf: 0}
    assert result.bound == 1
    assert result.order is None
    assert prove_eta_identity(JACOBI, level=8).holds


def test_prove_the_same_identity_in_weight_12_and_weight_0():
    # Multiply through by eta(tau)^8 eta(2tau)^4 eta(4tau)^8, or divide by theta_3^4.
    weight_12 = [
        (1, EtaQuotient({2: 24})),
        (-1, EtaQuotient({1: 16, 4: 8})),
        (-16, EtaQuotient({1: 8, 4: 16})),
    ]
    result = prove_eta_identity(weight_12)
    assert result.holds and result.weight == 12 and result.bound > 1
    weight_0 = [(c, f / THETA3**4) for c, f in JACOBI]
    result = prove_eta_identity(weight_0)
    assert result.holds and result.weight == 0


def test_prove_an_identity_on_level_6():
    terms = [
        (-1, EtaQuotient({1: -6, 2: 12, 3: 2, 6: -4})),
        (1, EtaQuotient({1: -5, 2: 7, 3: 7, 6: -5})),
        (1, EtaQuotient({1: -2, 2: 4, 3: -2, 6: 4})),
    ]
    result = prove_eta_identity(terms)
    assert result.holds and result.level == 6
    # weight * index / 12 = 2, less the common zero of order 1 at the cusp 1/2.
    assert result.cusp_orders[Fraction(1, 2)] == 1
    assert result.bound == 1


def test_false_identity_that_agrees_to_several_terms():
    # Adding Delta(4*tau) = q^4 + ... leaves the first four coefficients alone.
    terms = [
        (1, EtaQuotient({2: 24})),
        (-1, EtaQuotient({1: 16, 4: 8})),
        (-16, EtaQuotient({1: 8, 4: 16})),
        (Fraction(1, 3), EtaQuotient({4: 24})),
    ]
    result = prove_eta_identity(terms)
    assert not result.holds
    assert result.order == 4 and result.order <= result.bound
    assert series(sum(c * f for c, f in terms), 3).is_zero()


def test_wrong_coefficient_is_refuted():
    terms = [(1, JACOBI[0][1]), (-1, JACOBI[1][1]), (-15, JACOBI[2][1])]
    result = prove_eta_identity(terms)
    assert not result.holds and result.order == 1


def test_repeated_terms_are_combined():
    f = EtaQuotient({1: 2, 11: 2})
    assert prove_eta_identity([(2, f), (-1, f), (-1, f), (0, DELTA), *JACOBI]).holds
    with pytest.raises(ValueError, match="no terms"):
        prove_eta_identity([(1, f), (-1, f)])


def test_requirements_are_reported():
    with pytest.raises(ValueError, match="different weights"):
        prove_eta_identity([(1, DELTA), (1, EtaQuotient({1: 2, 11: 2}))])
    with pytest.raises(ValueError, match="not an integer"):
        prove_eta_identity([(1, THETA3)], multiplier=None)
    with pytest.raises(ValueError, match="divisible by 24"):
        prove_eta_identity([(1, EtaQuotient({1: 2}))], multiplier=None)
    with pytest.raises(ValueError, match="multiplier must be"):
        prove_eta_identity(JACOBI, multiplier="yes")
    with pytest.raises(ValueError, match=r"Gamma_0\(2\)"):
        prove_eta_identity(JACOBI, level=2)
    with pytest.raises(ValueError, match="different characters"):
        prove_eta_identity(
            [(1, EtaQuotient({1: 1, 23: 1})), (1, EtaQuotient({3: 1, 21: 1}))]
        )
    with pytest.raises(TypeError):
        prove_eta_identity([(0.5, DELTA)])
    with pytest.raises(TypeError):
        prove_eta_identity([(1, q)])


THETA4 = EtaQuotient({1: 2, 2: -1})
# theta_3(q) + theta_4(q) = 2 theta_3(q^4) and theta_3(q) - theta_4(q) = 2 theta_2(q^4)
HALF_WEIGHT_SUM = [(1, THETA3), (1, THETA4), (-2, EtaQuotient({4: -2, 8: 5, 16: -2}))]
HALF_WEIGHT_DIFFERENCE = [(1, THETA3), (-1, THETA4), (-4, EtaQuotient({8: -1, 16: 2}))]


def test_no_multiplier_when_none_is_needed():
    assert prove_eta_identity(JACOBI).multiplier == EtaQuotient()


@pytest.mark.parametrize("terms", [HALF_WEIGHT_SUM, HALF_WEIGHT_DIFFERENCE])
def test_half_integral_weight_gets_a_multiplier(terms):
    result = prove_eta_identity(terms)
    assert result.holds
    h = result.multiplier
    assert h != EtaQuotient() and h.weight.denominator == 2
    assert all((f * h).is_modular(result.level) for _, f in terms)
    assert result.weight == THETA3.weight + h.weight
    # The same proof goes through with the multiplier given, and not without.
    assert prove_eta_identity(terms, multiplier=h).holds
    with pytest.raises(ValueError, match="not an integer"):
        prove_eta_identity(terms, multiplier=None)


def test_half_integral_weight_false_identity_is_refuted():
    terms = [(1, THETA3), (-1, THETA4), (-3, EtaQuotient({8: -1, 16: 2}))]
    result = prove_eta_identity(terms)
    assert not result.holds and result.order is not None
    # theta_3 alone is not zero.
    assert not prove_eta_identity([(1, THETA3)]).holds


@pytest.mark.parametrize("factor", [{1: 1}, {1: 2}, {3: 1}, {1: -5, 2: 3}, {6: 7}])
def test_multiplier_undoes_an_arbitrary_common_factor(factor):
    # Jacobi's identity times any eta quotient is still an identity, though the
    # terms then have a fractional power of q or half-integral weight.
    factor = EtaQuotient(factor)
    terms = [(c, f * factor) for c, f in JACOBI]
    result = prove_eta_identity(terms)
    assert result.holds
    assert all((f * result.multiplier).is_modular(result.level) for _, f in terms)
    wrong = [(c + (i == 2), f) for i, (c, f) in enumerate(terms)]
    assert not prove_eta_identity(wrong).holds


def test_multiplier_search_respects_a_given_level():
    result = prove_eta_identity(HALF_WEIGHT_SUM, level=32)
    assert result.holds and result.level == 32
    assert all(32 % d == 0 for d in result.multiplier.exponents)
    with pytest.raises(ValueError, match=r"no multiplier.*Gamma_0\(8\)"):
        prove_eta_identity(HALF_WEIGHT_SUM, level=8)


def test_multiplier_prefers_the_lowest_level():
    result = prove_eta_identity(HALF_WEIGHT_SUM)
    assert result.level == 16
    assert result.multiplier == THETA4


def test_terms_in_different_classes_of_q_powers():
    # eta(tau) = q^(1/24) * ... and eta(2*tau) = q^(1/12) * ... cannot cancel.
    with pytest.raises(ValueError, match="different classes"):
        prove_eta_identity([(1, EtaQuotient({1: 1})), (1, EtaQuotient({2: 1}))])


def test_a_given_multiplier_must_work():
    with pytest.raises(ValueError, match="not an integer"):
        prove_eta_identity(JACOBI, multiplier=EtaQuotient({1: 1}))
