"""Rigorous (interval-arithmetic) certificates for the 8_5 tail.  Run from the repo root:
    .venv/bin/python scripts/knot_tails/certify_85.py

1. X = real root of x^3+x^2+x-1, enclosed by bisection with exact sign checks.
2. d2 = 6309/85184 + (2575/42592) X + (3819/85184) X^2 (exact value from perturbative.py) and the interval
   enclosure of d2 from laplace_generic.py (Krawczyk-certified saddle, Wick expansion in interval arithmetic).
3. The Bloch-Wigner value D(xi), xi = [X^2] - 4[X], at the complex embedding X -> X2: nonzero, so xi is
   non-torsion in B(Q(X)).
4. Resultant test: exp(t h + sum_{m>=2} d_m h^m) is a polynomial in h of degree <= p for no complex t,
   p = 0..PMAX (this excludes finite sums of weakly holomorphic quasimodular forms of 'spread' <= p).
"""

import sys
from fractions import Fraction

sys.path.insert(0, __import__("os").path.dirname(__file__))
import mpmath as mp
from laplace_generic import phi85, run
from mpmath import iv

iv.dps = 60
mp.mp.dps = 60


# ---------- 1. X by bisection ----------
def cubic(x):
    return x**3 + x**2 + x - 1


lo, hi = Fraction(1, 2), Fraction(3, 5)
assert cubic(lo) < 0 < cubic(hi)
for _ in range(220):
    mid = (lo + hi) / 2
    if cubic(mid) < 0:
        lo = mid
    else:
        hi = mid
X = iv.mpf(
    [mp.mpf(lo.numerator) / lo.denominator, mp.mpf(hi.numerator) / hi.denominator]
)
# (exact rationals -> outward rounding is automatic at 60 digits since the interval has width 2^-220)
X = iv.mpf([X.a - mp.mpf(10) ** -58, X.b + mp.mpf(10) ** -58])
print("X  in", X)
print("   (the cubic has a single real root since its derivative 3x^2+2x+1 > 0)")

# ---------- 2. d2 ----------
d2_exact = iv.mpf(6309) / 85184 + iv.mpf(2575) / 42592 * X + iv.mpf(3819) / 85184 * X**2
print("d2 (exact formula, perturbative.py) in", d2_exact)
res = run(phi85(), order=8, dps=60, interval=True, verbose=False)
d = res["d"]
print("d2 (laplace_generic, interval)      in", d[1])
print(
    "   certified saddle:",
    res["certified_saddle"],
    "; d2 > 0:",
    d[1].a > 0,
    "; enclosures overlap:",
    max(d[1].a, d2_exact.a) <= min(d[1].b, d2_exact.b),
)
print("V1 in", res["V"])
print("C  in", res["C"], " kappa =", res["kappa"])
for m, dm in enumerate(d, 1):
    print(
        f"   d{m} in [{mp.nstr(float(dm.a), 17)}, {mp.nstr(float(dm.b), 17)}]  width {mp.nstr(float(dm.b - dm.a), 3)}"
    )


# ---------- 3. D(xi) at the complex place ----------
class CI:
    """Complex interval as a pair of real intervals."""

    def __init__(self, re, im):
        self.re, self.im = iv.mpf(re), iv.mpf(im)

    def __add__(s, o):
        return CI(s.re + o.re, s.im + o.im)

    def __sub__(s, o):
        return CI(s.re - o.re, s.im - o.im)

    def __mul__(s, o):
        return CI(s.re * o.re - s.im * o.im, s.re * o.im + s.im * o.re)

    def inv(s):
        n = s.re**2 + s.im**2
        return CI(s.re / n, -s.im / n)

    def abs2(s):
        return s.re**2 + s.im**2


def li2_series(w, terms):
    """Li2(w) for |w| <= r < 1, with rigorous tail bound r^{M+1}/((M+1)^2 (1-r))."""
    r = iv.sqrt(w.abs2()).b
    assert r < 0.9
    s, p = CI(0, 0), CI(1, 0)
    for n in range(1, terms + 1):
        p = p * w
        s = s + CI(p.re / (n * n), p.im / (n * n))
    tail = mp.mpf(r) ** (terms + 1) / ((terms + 1) ** 2 * (1 - mp.mpf(r)))
    e = iv.mpf([-tail, tail])
    return CI(s.re + e, s.im + e)


def arg_ci(z):
    """Argument of a complex interval z with Re z > 0 (all uses below satisfy this)."""
    assert z.re.a > 0
    return iv.atan2(z.im, z.re)


def bloch_wigner(z, terms=400):
    """D(z) = Im Li2(z) + arg(1-z) log|z|.  For |z| > 1 use D(z) = -D(1/z)."""
    if iv.sqrt(z.abs2()).a > 1:
        return -bloch_wigner(z.inv(), terms)
    L = li2_series(z, terms)
    one_minus = CI(1 - z.re, -z.im)
    return L.im + arg_ci(one_minus) * iv.log(iv.sqrt(z.abs2()))


disc = 4 / X - (1 + X) ** 2
assert disc.a > 0
X2 = CI(
    -(1 + X) / 2, -iv.sqrt(disc) / 2
)  # X2, X3 = conj(X2): roots of x^2 + (1+X) x + 1/X
# check X2 is a root of the cubic (enclosure contains 0)
c = X2 * X2 * X2 + X2 * X2 + X2 - CI(1, 0)
print(
    "\nX2 in",
    X2.re,
    "+ i",
    X2.im,
    "; cubic(X2) encloses 0:",
    c.re.a <= 0 <= c.re.b and c.im.a <= 0 <= c.im.b,
)
DX2 = bloch_wigner(X2)
DX2sq = bloch_wigner(X2 * X2)
Dxi = DX2sq - 4 * DX2
print("D(X2)   in", DX2)
print("D(X2^2) in", DX2sq)
print("D(xi) = D(X2^2) - 4 D(X2) in", Dxi, " -> nonzero:", Dxi.a > 0 or Dxi.b < 0)


# ---------- 4. resultant test for 'spread' p ----------
def exp_series(coeffs, n):
    """exp(sum_{m>=1} coeffs[m] h^m) up to h^n (coeffs[0] ignored), interval arithmetic."""
    e = [iv.mpf(1)] + [iv.mpf(0)] * n
    # e' = a' e  ->  k e_k = sum_{m=1}^k m a_m e_{k-m}
    for k in range(1, n + 1):
        s = iv.mpf(0)
        for m in range(1, k + 1):
            if m < len(coeffs):
                s += m * coeffs[m] * e[k - m]
        e[k] = s / k
    return e


def det_iv(M):
    n = len(M)
    a = [row[:] for row in M]
    det = iv.mpf(1)
    for c in range(n):
        p = max(range(c, n), key=lambda r: float(abs(a[r][c]).a))
        if p != c:
            a[c], a[p] = a[p], a[c]
            det = -det
        piv = a[c][c]
        assert not (piv.a <= 0 <= piv.b), "pivot interval contains 0"
        det *= piv
        for r in range(c + 1, n):
            f = a[r][c] / piv
            a[r] = [vr - f * vc for vr, vc in zip(a[r], a[c])]
    return det


def sylvester(P, Q):
    """Sylvester matrix of P, Q given as coefficient lists (constant term first)."""
    m, n = len(P) - 1, len(Q) - 1
    rows = []
    for i in range(n):
        rows.append([iv.mpf(0)] * i + list(reversed(P)) + [iv.mpf(0)] * (n - 1 - i))
    for i in range(m):
        rows.append([iv.mpf(0)] * i + list(reversed(Q)) + [iv.mpf(0)] * (m - 1 - i))
    return rows


dd = [iv.mpf(0), iv.mpf(0)] + d[
    1:
]  # t h + sum_{m>=2} d_m h^m, with the h^1 coefficient carried by t
E = exp_series(dd, len(d))  # coefficients eps_n of exp(sum_{m>=2} d_m h^m)
fact = [1]
for i in range(1, 30):
    fact.append(fact[-1] * i)


def e_poly(n):
    # coefficient of h^n in exp(t h) * E(h), as a polynomial in t: sum_j eps_{n-j} t^j / j!
    return [E[n - j] / fact[j] for j in range(n + 1)]


PMAX = len(d) - 2
print(
    "\nResultant test (no t in C makes exp(t h + sum d_m h^m) a polynomial of degree <= p):"
)
for p in range(0, PMAX + 1):
    P, Q = e_poly(p + 1), e_poly(p + 2)
    if p == 0:
        # e1 = t, e2 = t^2/2 + d2: common root iff d2 = 0
        R = d[1]
    else:
        R = det_iv(sylvester(P, Q))
    print(
        f"  p={p}: Res(e_{p + 1}, e_{p + 2}) in [{mp.nstr(float(R.a), 12)}, {mp.nstr(float(R.b), 12)}] -> nonzero: {R.a > 0 or R.b < 0}"
    )
