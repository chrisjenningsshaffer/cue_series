import math
from fractions import Fraction

import pytest
import sympy

from cue_series import gamma0_cusp_width, gamma0_cusps, gamma0_index


def test_index():
    assert [gamma0_index(n) for n in (1, 2, 4, 11, 12, 72)] == [1, 3, 6, 12, 24, 144]
    with pytest.raises(ValueError):
        gamma0_index(0)


def test_cusps_of_small_levels():
    assert gamma0_cusps(1) == [math.inf]
    assert gamma0_cusps(7) == [0, math.inf]
    assert gamma0_cusps(4) == [0, Fraction(1, 2), math.inf]
    assert gamma0_cusps(9) == [0, Fraction(1, 3), Fraction(2, 3), math.inf]
    assert gamma0_cusps(12) == [
        0,
        Fraction(1, 2),
        Fraction(1, 3),
        Fraction(1, 4),
        Fraction(1, 6),
        math.inf,
    ]


@pytest.mark.parametrize("level", range(1, 150))
def test_cusp_count_and_widths(level):
    cusps = gamma0_cusps(level)
    divisors = [c for c in range(1, level + 1) if level % c == 0]
    assert len(cusps) == sum(sympy.totient(math.gcd(c, level // c)) for c in divisors)
    assert len(set(cusps)) == len(cusps)
    # The widths of the cusps add up to the index.
    assert sum(gamma0_cusp_width(c, level) for c in cusps) == gamma0_index(level)


def test_cusps_are_inequivalent():
    # a/c and a'/c' are equivalent iff c = c' and a = a' mod gcd(c, N/c).
    for level in (16, 36, 72, 144):
        keys = set()
        for cusp in gamma0_cusps(level):
            if cusp == math.inf:
                key = (level, 0)
            else:
                c = cusp.denominator
                assert level % c == 0
                key = (c, cusp.numerator % math.gcd(c, level // c))
            assert key not in keys
            keys.add(key)


def test_width_accepts_every_cusp_form():
    assert gamma0_cusp_width(0, 12) == 12
    assert gamma0_cusp_width(math.inf, 12) == 1
    assert gamma0_cusp_width((1, 0), 12) == 1
    assert gamma0_cusp_width(Fraction(1, 2), 12) == 3
    assert gamma0_cusp_width((5, 2), 12) == 3
