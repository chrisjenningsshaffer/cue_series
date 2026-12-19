"""l = 13: minimal-weight W = eta(tau)^A eta(13tau)^b prod_{g=1}^6 eta_{13,g}^{r_g} with G_k W in M_K(Gamma_1(13)).

The multiplier condition (solved with PARI's matsolvemod in l13_lattice.py) is a coset of the
lattice with HNF basis c1..c8 below; the free coordinates are b, r2..r6, and then r1 mod 13 and
A mod 24 are determined.  Orders: G_k has invariant order >= -13/24 at cusps with 13 not | c,
>= -1/312 at the other cusps a/13, and exactly (24k-1)/312 at infinity."""
import itertools
import math
import sys
from fractions import Fraction
sys.path.insert(0, "tests"); sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import cypari2
from l13_search import GENS, PV, ORD, BASIC, CUSPS, KS, g_lower, class_multiplier, ELL
from cue_series import GeneralizedEtaQuotient

pari = cypari2.Pari()
D = 312
M = pari.matrix(len(GENS), 8, [int(PV[key][j] * D) for j in range(len(GENS)) for key in BASIC])


def coset(k):
    chi = [int(((-class_multiplier(ELL, k, g)) % 1) * D) for g in GENS]
    sol = pari.matsolvemod(M, D, pari(str(chi) + "~"), 1)
    x0 = [int(v) for v in sol[0]]
    H = pari.mathnf(pari.concat(sol[1], pari.matid(8) * D))
    C = [[int(H[i, j]) for i in range(8)] for j in range(8)]
    # reduce x0 by the unit pivots (coordinates 7..3 and 1), then coordinate 2 mod C[2][2], 0 mod C[0][0]
    x = list(x0)
    for j in (7, 6, 5, 4, 3, 1):
        t = x[j] // C[j][j]
        x = [xi - t * ci for xi, ci in zip(x, C[j])]
    return x, C


def check(k, ex):
    G = GeneralizedEtaQuotient(ex)
    ords = [G.order_at_cusp(cu) + g_lower(k, cu) for cu in CUSPS]
    chi = [class_multiplier(ELL, k, g) for g in GENS]
    ph = [(sum(e * PV[key][j] for key, e in ex.items()) + chi[j]) % 1 for j in range(len(GENS))]
    return all(o >= 0 for o in ords) and all(p == 0 for p in ph)


def search(k, R=4, B=range(-2, 12)):
    x, C = coset(k)
    best = None
    S = 312
    ordm = [[int(ORD[key][i] * S) for key in BASIC] for i in range(len(CUSPS))]
    assert all(Fraction(ordm[i][j], S) == ORD[key][i] for i in range(len(CUSPS)) for j, key in enumerate(BASIC))
    lows = [int(g_lower(k, cu) * S) for cu in CUSPS]
    ncu = len(CUSPS)
    for b in B:
        for rr in itertools.product(range(-R, R + 1), repeat=5):
            v = list(x)
            for coef, col in zip((b,) + rr, (C[1], C[3], C[4], C[5], C[6], C[7])):
                if coef:
                    v = [vi + coef * ci for vi, ci in zip(v, col)]
            for t3 in range(-1, 2):
                sh = t3 - v[2] // 13
                w = [vi + sh * ci for vi, ci in zip(v, C[2])]
                # A * 13 + rest_i >= 0 (scaled by 312: eta(tau) has order 13/312 everywhere)
                Amin = -10**9
                for i in range(ncu):
                    oi = ordm[i]
                    r_ = lows[i] + oi[1] * w[1] + oi[2] * w[2] + oi[3] * w[3] + oi[4] * w[4] + oi[5] * w[5] + oi[6] * w[6] + oi[7] * w[7]
                    am = -(r_ // 13)  # ceil(-r_/13)
                    if am > Amin:
                        Amin = am
                A = w[0] + 24 * (-((w[0] - Amin) // 24))
                if (A + w[1]) % 2 == 0:
                    continue
                K = (A + w[1] + 3) // 2
                size = sum(abs(e) for e in w[2:])
                if best is None or (K, size) < best[0]:
                    best = ((K, size), dict(zip(BASIC, [A] + w[1:])))
    return best


if __name__ == "__main__":
    import json
    out = {}
    for k in KS:
        (K, size), ex = search(k)
        assert check(k, ex)
        print(k, "K =", K, {f"{d},{g}": e for (d, g), e in ex.items() if e}, flush=True)
        out[k] = (K, {f"{d},{g}": e for (d, g), e in ex.items()})
    print(json.dumps(out))
