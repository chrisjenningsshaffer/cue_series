"""l = 13 mock classes: shadow keys and the A_{b,c} that carry them.

Garvan's non-holomorphic part has exponents -m^2/24, gcd(m,6)=1; class k keeps m^2 = 1-24k (13).
Dm(q^a, q^39, z) has shadow exponents (2a + 39(2j+1))^2/312, i.e. m = 2a + 39(2j+1); so class k
needs the canonical keys a in [0,19] with 2a = +-c0 (mod 13), 3 not | a.
"""
import sys
from fractions import Fraction
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from dmock import *

ELL = 13
MOCK = {}
for k in range(13):
    r = (1 - 24 * k) % 13
    roots = [c for c in range(1, 7) if c * c % 13 == r]
    if roots:
        MOCK[k] = roots[0]


def target_keys(k):
    c0 = MOCK[k]
    return {a for a in range(0, 20) if (2 * a) % 13 in (c0 % 13, (-c0) % 13) and a % 3}


def keys_of(b, c):
    nf = normalize(appell_A(b, c, ELL))
    out = set()
    for key, ths in nf.items():
        if key[0] == "Dm" and combine(ths):
            out.add(key[1].exp)
    return out


def shift(k, b, c, ell=ELL):
    """q-power s making q^s A_{b,c}/(q^l;q^l) have the natural offset of G_k."""
    kappa = -Fraction(b * c, ell) + Fraction(3 * c * c, 2 * ell) - Fraction(c, 2)
    return -Fraction(24 * k - 1, 24 * ell) - Fraction(ell, 24) - kappa


if __name__ == "__main__":
    for k, c0 in MOCK.items():
        if k == 6:
            continue
        tk = target_keys(k)
        good = []
        for c in range(1, 13):
            for b in range(-39, 40):
                ks = keys_of(b, c)
                s = shift(k, b, c)
                if ks and ks <= tk and s.denominator == 1:
                    good.append((b, c, int(s), sorted(ks)))
        print(k, "c0 =", c0, "target", sorted(tk), "candidates:", good[:12], len(good))
