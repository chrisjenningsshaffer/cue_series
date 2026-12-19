"""Valence-formula proof of a weight-k identity sum_i Y_i = 0 on Gamma_1(N).

Each Y_i is c * H_i * X_i with H_i a generalized eta quotient (offset 0) and X_i
one of: 1, a weight-1 Eisenstein series E(y; q^n) (holomorphic modular form on
Gamma_1(N), N = 2n or n), or a weight-2 Eisenstein class sigma^{(t)} (M_2(Gamma_1(l^2))).
"""
import math
import sys
from fractions import Fraction
sys.path.insert(0, "src")
from cue_series import gamma1_cusps, gamma1_cusp_width, GeneralizedEtaQuotient
from cue_series.gamma1 import gamma1_generators


def generators(N):
    out = []
    for a, b, c, d in gamma1_generators(N):
        if c < 0 or (c == 0 and a < 0):
            a, b, c, d = d, -b, -c, a  # inverse; invariance under g iff under g^-1
        if c < 0:
            raise ValueError
        out.append((a, b, c, d))
    return out


def trivial_multiplier(H: GeneralizedEtaQuotient, gens) -> bool:
    """H(g tau) = (c tau + d)^k H(tau) exactly for every g in gens (k = weight of H)."""
    sq1, ph1, or1, fa1 = H._transform((1, 0, 0, 1), 1)
    for g in gens:
        sq, ph, order, fa = H._transform(tuple(g), 1)
        if fa != fa1 or order != or1:
            return False
        if sq != sq1 or (ph - ph1) % 1 != 0:
            return False
    return True


def valence_bound(Hs, T0, N, extra_nonneg=True):
    """-sum over cusps != oo of width * min_i ord(H_i / T0); X_i have order >= 0."""
    bound = Fraction(0)
    details = []
    for cu in gamma1_cusps(N):
        if cu == math.inf:
            continue
        low = min(H.order_at_cusp(cu, N) for H in Hs) - T0.order_at_cusp(cu, N)
        if low < 0:
            bound -= low
        details.append((cu, low))
    return bound, details
