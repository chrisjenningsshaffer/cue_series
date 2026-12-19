"""l = 13: find a GEQ W with G_k * W in M_K(Gamma_1(13)) (trivial multiplier, holomorphic at the cusps)."""
import itertools
import math
import sys
from fractions import Fraction
sys.path.insert(0, "tests")
from test_spt_dissections import class_multiplier, _generators
from cue_series import GeneralizedEtaQuotient, gamma1_cusps, gamma1_cusp_width

ELL = 13
GENS = _generators(ELL)
CUSPS = gamma1_cusps(ELL)
KS = [2, 3, 5, 7, 9, 10]
BASIC = [(1, 0), (13, 0)] + [(13, g) for g in range(1, 7)]


def phase_vec(key):
    G = GeneralizedEtaQuotient({key: 1})
    out = []
    sq1, ph1, or1, fa1 = G._transform((1, 0, 0, 1), 1)
    for g in GENS:
        sq, ph, order, fa = G._transform(tuple(g), 1)
        assert sq == sq1 and fa == fa1 and order == or1
        out.append((ph - ph1) % 1)
    return out


PV = {key: phase_vec(key) for key in BASIC}
ORD = {key: [GeneralizedEtaQuotient({key: 1}).order_at_cusp(cu) for cu in CUSPS] for key in BASIC}


def g_lower(k, cu):
    """lower bound for the invariant order of G_k at a cusp (infinity: exact leading order)."""
    if cu == math.inf:
        return Fraction(24 * k - 1, 24 * ELL)
    return Fraction(-ELL, 24) if Fraction(cu).denominator % ELL else Fraction(-1, 24 * ELL)


def search(k, K, rng=range(-3, 4)):
    chi = [class_multiplier(ELL, k, g) for g in GENS]
    sols = []
    tot = 2 * K - 3
    for a in range(0, tot + 1):
        b = tot - a
        for rs in itertools.product(rng, repeat=6):
            ex = {(1, 0): a, (13, 0): b}
            ex.update({(13, g): r for g, r in zip(range(1, 7), rs)})
            ok = True
            for i, cu in enumerate(CUSPS):
                o = sum(e * ORD[key][i] for key, e in ex.items()) + g_lower(k, cu)
                if o < 0:
                    ok = False
                    break
            if not ok:
                continue
            ph = [(sum(e * PV[key][j] for key, e in ex.items()) + chi[j]) % 1 for j in range(len(GENS))]
            if all(p == 0 for p in ph):
                sols.append(ex)
    return sols


if __name__ == "__main__":
    for k in KS:
        for K in range(2, 12):
            sols = search(k, K)
            if sols:
                # prefer few generalized factors
                sols.sort(key=lambda ex: sum(abs(v) for key, v in ex.items() if key[1]))
                print(k, "K =", K, len(sols), "solutions; e.g.", sols[0])
                break
        else:
            print(k, "none up to K=11")
