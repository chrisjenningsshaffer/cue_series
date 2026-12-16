"""The congruence subgroup Gamma_1(N)."""

import math
import random
from fractions import Fraction

import pytest
import sympy

from cue_series import (
    gamma1_cusp_map,
    gamma1_cusp_width,
    gamma1_cusps,
    gamma1_generators,
    gamma1_index,
)
from cue_series.gamma1 import _cusp_key, _in_gamma1


def cusp_count(level):
    if level <= 4:
        return {1: 1, 2: 2, 3: 2, 4: 3}[level]
    divisors = [d for d in range(1, level + 1) if level % d == 0]
    return sum(sympy.totient(d) * sympy.totient(level // d) for d in divisors) // 2


def key(cusp, level):
    if cusp == math.inf:
        return _cusp_key(1, 0, level)
    cusp = Fraction(cusp)
    return _cusp_key(cusp.numerator, cusp.denominator, level)


@pytest.mark.parametrize("level", range(1, 41))
def test_cusps_and_widths(level):
    cusps = gamma1_cusps(level)
    assert len(cusps) == cusp_count(level)
    assert len({key(c, level) for c in cusps}) == len(cusps)
    assert cusps[-1] == math.inf and (level == 1 or cusps[0] == 0)
    # The widths add up to the index.
    assert sum(gamma1_cusp_width(c, level) for c in cusps) == gamma1_index(level)


def test_every_cusp_is_equivalent_to_one_in_the_list():
    rng = random.Random(0)
    for level in (5, 8, 12, 16, 32):
        keys = {key(c, level) for c in gamma1_cusps(level)}
        for _ in range(100):
            a, c = rng.randint(-200, 200), rng.randint(1, 200)
            if math.gcd(a, c) == 1:
                assert key(Fraction(a, c), level) in keys


def test_widths():
    assert gamma1_cusp_width(Fraction(1, 2), 4) == 1  # irregular, width 1 in PSL_2
    assert gamma1_cusp_width(0, 5) == 5
    assert gamma1_cusp_width(Fraction(2, 5), 5) == 1
    assert gamma1_cusp_width(math.inf, 12) == 1
    assert [gamma1_cusp_width(c, 8) for c in gamma1_cusps(8)] == [8, 4, 8, 2, 1, 1]


def test_index():
    assert [gamma1_index(n) for n in (1, 2, 3, 4, 5, 6, 8, 16, 32)] == [
        1,
        3,
        4,
        6,
        12,
        12,
        24,
        96,
        384,
    ]


@pytest.mark.parametrize("level", [1, 2, 4, 5, 8, 12, 16, 32])
def test_cusp_map(level):
    for cusp in gamma1_cusps(level):
        a, b, c, d = gamma1_cusp_map(cusp, level)
        assert a * d - b * c == 1
        if cusp == math.inf:
            assert (a, c) == (1, 0)
        else:
            assert Fraction(a, c) == cusp


@pytest.mark.parametrize("level", [1, 2, 3, 4, 5, 8, 12])
def test_generators(level):
    generators = gamma1_generators(level)
    assert generators
    for g in generators:
        assert g[0] * g[3] - g[1] * g[2] == 1
        assert _in_gamma1(g, level)
