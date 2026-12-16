import math

import pytest

pytest.importorskip("cypari2")

from cue_series import (  # noqa: E402
    EtaQuotient,
    eta_quotient,
    gamma0_cusp_width,
    gamma0_cusps,
)
from cue_series.modular import modular_forms_basis  # noqa: E402
from cue_series.series import q  # noqa: E402


def test_delta_spans_the_cusp_forms_of_weight_12():
    (delta,) = modular_forms_basis(1, 12, 30, space="cusp")
    assert delta == q * eta_quotient({1: 24}, prec=29)
    assert delta.prec == 30


def test_dimensions():
    assert len(modular_forms_basis(1, 12, 5)) == 2
    assert len(modular_forms_basis(11, 2, 5)) == 2
    assert len(modular_forms_basis(11, 2, 5, space="cusp")) == 1


def test_level_11_cusp_form_is_an_eta_product():
    (f,) = modular_forms_basis(11, 2, 40, space="cusp")
    assert f == q * eta_quotient({1: 2, 11: 2}, prec=39)


def test_unknown_space():
    with pytest.raises(ValueError, match="space"):
        modular_forms_basis(1, 12, 5, space="everything")


def _pari():
    import cypari2

    return cypari2.Pari()


def _pari_cusp(cusp):
    return "oo" if cusp == math.inf else str(cusp)


def test_cusps_and_widths_agree_with_pari():
    pari = _pari()
    for level in range(1, 80):
        ours = gamma0_cusps(level)
        theirs = pari.mfcusps(level)
        assert len(ours) == int(pari.mfnumcusps(level))
        our_widths = sorted(gamma0_cusp_width(c, level) for c in ours)
        assert our_widths == sorted(int(pari.mfcuspwidth(level, c)) for c in theirs)


@pytest.mark.parametrize(
    "exponents",
    [
        {1: 24},
        {1: 2, 11: 2},
        {1: -2, 2: 5, 4: -2},
        {1: -6, 2: 12, 3: 2, 6: -4},
        {1: 4, 2: -2, 3: 4, 6: -2},
        {1: 1, 23: 1},
    ],
)
def test_invariant_cusp_orders_agree_with_pari(exponents):
    pari = _pari()
    f = EtaQuotient(exponents)
    flat = [x for pair in exponents.items() for x in pair]
    form = pari.mffrometaquo(pari.matrix(len(exponents), 2, flat))
    space = pari.mfinit(form)
    for cusp in gamma0_cusps(math.lcm(*exponents)):
        theirs = pari.mfcuspval(space, form, _pari_cusp(cusp))
        assert str(theirs) == str(f.order_at_cusp(cusp))
