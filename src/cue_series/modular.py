"""Spaces of modular forms, computed by PARI/GP.

This module needs the optional ``cypari2`` package:
``pip install "cue-series[pari]"``. It is imported only when a function here
is called, so the rest of the package works without it.
"""

from __future__ import annotations

from fractions import Fraction

from .series import QSeries

__all__ = ["modular_forms_basis"]

# Space flags of PARI's mfinit.
_SPACES = {"full": 4, "cusp": 1, "new": 0, "eisenstein": 3}


def _pari():
    try:
        import cypari2
    except ImportError as err:
        raise ImportError(
            "cue_series.modular needs PARI/GP bindings; "
            'install them with: pip install "cue-series[pari]"'
        ) from err
    return cypari2.Pari()


def _to_rational(x) -> int | Fraction:
    kind = x.type()
    if kind == "t_INT":
        return int(x)
    if kind == "t_FRAC":
        return Fraction(int(x.numerator()), int(x.denominator()))
    raise ValueError(f"coefficient {x} is not rational (PARI type {kind})")


def modular_forms_basis(
    level: int, weight: int, prec: int, space: str = "full"
) -> list[QSeries]:
    """A basis of a space of modular forms on Gamma_0(level), as q-expansions.

    ``space`` is ``"full"`` (M_k), ``"cusp"`` (S_k), ``"new"`` (the new
    cuspidal subspace) or ``"eisenstein"``. Each form is returned to
    ``O(q^prec)``. The character is trivial.

    >>> modular_forms_basis(1, 12, 4, space="cusp")
    [q - 24*q^2 + 252*q^3 + O(q^4)]
    """
    if space not in _SPACES:
        raise ValueError(f"space must be one of {sorted(_SPACES)}")
    if prec < 1:
        raise ValueError("prec must be positive")
    pari = _pari()
    mf = pari.mfinit([level, weight], _SPACES[space])
    return [
        QSeries([_to_rational(c) for c in pari.mfcoefs(form, prec - 1)], 0, prec)
        for form in pari.mfbasis(mf)
    ]
