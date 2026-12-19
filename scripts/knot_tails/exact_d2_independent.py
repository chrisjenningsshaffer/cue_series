"""Independent exact computation of d_1, d_2 (and d_3) for the 8_5 tail.

Written from scratch for the referee report; does not import perturbative.py or laplace_generic.py.

Phi(q) = (q)_oo^2 sum_{a,b} q^{a^2+a+b^2+b} (q)_{a+b} / ((q)_a^2 (q)_b^2), q = e^{-h}.

With (q)_m = (q)_oo / (q^{m+1};q)_oo and l_h(u) = log(e^{-u} q; q)_oo:
  log[(q)_oo^2 T(a,b)] = -log(q)_oo - h(a^2+a+b^2+b) + 2 l_h(ah) + 2 l_h(bh) - l_h((a+b)h).
Euler-Maclaurin: l_h(u) ~ -Li2(e^{-u})/h - g(u)/2 - (h/12) g'(u) + (h^3/720) g'''(u) ...,  g(u) = log(1-e^{-u}).
log(q)_oo = -pi^2/(6h) + (1/2)log(2pi/h) + h/24 + O(e^{-4pi^2/h}).
Lattice sum -> h^{-2} * integral (Poisson); lam = lam* + sqrt(h) x.
So log Phi = V/h - (1/2) log h + log C + log E[exp(P)],  E = Gaussian expectation, covariance H'^{-1},
P = sum_{n>=3} t^{n-2} F_n(x) + sum_{n>=1} t^n G0_n(x) + t^2 (G1(lam*) - 1/24) + sum_{n>=1} t^{2+n} G1_n(x),
t = sqrt(h), F_n etc. the degree-n Taylor polynomials at lam*.

Field arithmetic: Q(X), X^3 = 1 - X - X^2, elements as coefficient triples of Fractions.
"""

from fractions import Fraction as Fr

import mpmath as mp
import sympy as sp


# ---------------- Q(X) ----------------
class K:
    __slots__ = ("c",)

    def __init__(self, c0=0, c1=0, c2=0):
        self.c = (Fr(c0), Fr(c1), Fr(c2))

    @staticmethod
    def lift(v):
        return v if isinstance(v, K) else K(v)

    def __add__(self, o):
        o = K.lift(o)
        return K(*(a + b for a, b in zip(self.c, o.c)))

    __radd__ = __add__

    def __neg__(self):
        return K(*(-a for a in self.c))

    def __sub__(self, o):
        return self + (-K.lift(o))

    def __rsub__(self, o):
        return K.lift(o) - self

    def __mul__(self, o):
        o = K.lift(o)
        a, b = self.c, o.c
        p = [Fr(0)] * 5
        for i in range(3):
            for j in range(3):
                p[i + j] += a[i] * b[j]
        # reduce X^4, X^3: X^3 = 1 - X - X^2
        for d in (4, 3):
            co = p[d]
            if co:
                p[d] = Fr(0)
                p[d - 3] += co
                p[d - 2] -= co
                p[d - 1] -= co
        return K(p[0], p[1], p[2])

    __rmul__ = __mul__

    def inv(self):
        # solve self * y = 1 as a 3x3 linear system
        cols = [(self * K(*e)).c for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
        M = sp.Matrix(
            3, 3, lambda i, j: sp.Rational(cols[j][i].numerator, cols[j][i].denominator)
        )
        y = M.LUsolve(sp.Matrix([1, 0, 0]))
        return K(*(Fr(int(sp.fraction(v)[0]), int(sp.fraction(v)[1])) for v in y))

    def __truediv__(self, o):
        return self * K.lift(o).inv()

    def __rtruediv__(self, o):
        return K.lift(o) * self.inv()

    def is_zero(self):
        return all(a == 0 for a in self.c)

    def val(self, Xv):
        return (
            mp.mpf(self.c[0].numerator) / self.c[0].denominator
            + mp.mpf(self.c[1].numerator) / self.c[1].denominator * Xv
            + mp.mpf(self.c[2].numerator) / self.c[2].denominator * Xv**2
        )

    def __repr__(self):
        return "%s + (%s) X + (%s) X^2" % self.c


Xk = K(0, 1, 0)
one = K(1)
assert (Xk * Xk * Xk + Xk * Xk + Xk - 1).is_zero()

# ---------------- derivatives of g(v) = log(1 - e^{-v}) as rational functions of x = e^{-v} -------------
xs = sp.symbols("x")
gder = {1: xs / (1 - xs)}  # g'(v)
MAXD = 9
for k in range(2, MAXD + 1):
    gder[k] = sp.cancel(-xs * sp.diff(gder[k - 1], xs))


def ev_rat(expr, z):
    """Evaluate a rational function of x at z in K."""
    num, den = sp.fraction(sp.together(expr))

    def ev_poly(p):
        P = sp.Poly(p, xs)
        out = K(0)
        for (e,), co in P.terms():
            term = K(Fr(int(sp.fraction(co)[0]), int(sp.fraction(co)[1])))
            for _ in range(e):
                term = term * z
            out = out + term
        return out

    return ev_poly(num) / ev_poly(den)


X2k = Xk * Xk
gX = {k: ev_rat(gder[k], Xk) for k in gder}  # g^{(k)}(lam*), e^{-lam*} = X
gS = {k: ev_rat(gder[k], X2k) for k in gder}  # g^{(k)}(2 lam*), e^{-2lam*} = X^2


# ---------------- Taylor coefficients at lam* = (l, l) ----------------
def dF(a1, a2):
    """partial^{(a1,a2)} F at lam*, for |a| >= 2. F = -(l1^2+l2^2) - 2Li2(e^-l1) - 2Li2(e^-l2) + Li2(e^-(l1+l2))."""
    k = a1 + a2
    assert k >= 2
    v = gS[k - 1]  # from Li2(e^{-s}): d/ds Li2(e^{-s}) = g(s); so d^k = g^{(k-1)}(s)
    if a2 == 0 or a1 == 0:
        v = v - 2 * gX[k - 1]
        if k == 2:
            v = v - 2
    return v


def dG0(a1, a2):
    """G0 = -(l1+l2) - g(l1) - g(l2) + g(l1+l2)/2, |a| >= 1."""
    k = a1 + a2
    v = gS[k] * Fr(1, 2)
    if a2 == 0 or a1 == 0:
        v = v - gX[k]
        if k == 1:
            v = v - 1
    return v


def dG1(a1, a2):
    """G1 = -(1/12)[2g'(l1) + 2g'(l2) - g'(l1+l2)], |a| >= 0."""
    k = a1 + a2
    if k == 0:
        return Fr(-1, 12) * (4 * gX[1] - gS[1])
    v = gS[k + 1] * Fr(1, 12)
    if a2 == 0 or a1 == 0:
        v = v - Fr(1, 6) * gX[k + 1]
    return v


# check saddle: dF/dl1 = -2 l - 2 g(l) + g(2l) = 0  <=>  X^2 (1 - X^2) = (1 - X)^2
assert (Xk * Xk * (1 - Xk * Xk) - (1 - Xk) * (1 - Xk)).is_zero()

# ---------------- polynomials in (t, x1, x2) with K coefficients ----------------
TMAX = 6  # keep t^0..t^6 (h^3)


def padd(p, q):
    r = dict(p)
    for k, v in q.items():
        r[k] = r[k] + v if k in r else v
    return r


def pmul(p, q):
    r = {}
    for (i, a, b), u in p.items():
        for (j, c, d), w in q.items():
            if i + j > TMAX:
                continue
            k = (i + j, a + c, b + d)
            r[k] = r[k] + u * w if k in r else u * w
    return r


def pscale(p, s):
    return {k: v * s for k, v in p.items()}


fact = [1]
for i in range(1, 30):
    fact.append(fact[-1] * i)

P = {}
# F terms: t^{n-2} sum_{|a|=n} dF(a)/a! x^a, n = 3..TMAX+2
for n in range(3, TMAX + 3):
    for a1 in range(n + 1):
        a2 = n - a1
        P = padd(P, {(n - 2, a1, a2): dF(a1, a2) * Fr(1, fact[a1] * fact[a2])})
# G0 terms: t^n, n = 1..TMAX
for n in range(1, TMAX + 1):
    for a1 in range(n + 1):
        a2 = n - a1
        P = padd(P, {(n, a1, a2): dG0(a1, a2) * Fr(1, fact[a1] * fact[a2])})
# G1 terms: t^{2+n}; constant part plus sigma/24 = -1/24 from (q)_oo^{-1}
for n in range(0, TMAX - 1):
    for a1 in range(n + 1):
        a2 = n - a1
        c = dG1(a1, a2) * Fr(1, fact[a1] * fact[a2])
        if n == 0:
            c = c - Fr(1, 24)
        P = padd(P, {(2 + n, a1, a2): c})
# G3 terms: h^3 G3, G3 = -B4/4! sum e_j g'''(w.lam) = (1/720)(... ) ; only constant at order t^6
G3 = Fr(1, 720) * (4 * gX[3] - gS[3])
# l_h term (h^3/720) g'''; F-coefficients e: 2 l_h(l1) + 2 l_h(l2) - l_h(s) -> (1/720)(2g'''(l1)+2g'''(l2)-g'''(s))
P = padd(P, {(6, 0, 0): G3})

# ---------------- exp(P) truncated at t^TMAX ----------------
E = {(0, 0, 0): K(1)}
term = {(0, 0, 0): K(1)}
for i in range(1, TMAX + 1):  # P has no t^0 part, so P^i = O(t^i)
    term = pscale(pmul(term, P), Fr(1, i))
    E = padd(E, term)

# ---------------- Gaussian moments, covariance S = H'^{-1} ----------------
# H' = -Hess F(lam*)
H11 = -dF(2, 0)
H12 = -dF(1, 1)
det = H11 * H11 - H12 * H12
S11 = H11 / det
S12 = -H12 / det
S = {(0, 0): S11, (0, 1): S12, (1, 0): S12, (1, 1): S11}

mom = {}


def moment(a, b):
    if (a, b) in mom:
        return mom[(a, b)]
    if (a + b) % 2:
        r = K(0)
    elif a == 0 and b == 0:
        r = K(1)
    elif a >= 1:
        # E[x1 * x1^{a-1} x2^b] = S11 (a-1) E[x1^{a-2} x2^b] + S12 b E[x1^{a-1} x2^{b-1}]
        r = K(0)
        if a >= 2:
            r = r + S11 * (a - 1) * moment(a - 2, b)
        if b >= 1:
            r = r + S12 * b * moment(a - 1, b - 1)
    else:
        r = S11 * (b - 1) * moment(a, b - 2)
    mom[(a, b)] = r
    return r


gam = [K(0)] * (TMAX + 1)
for (i, a, b), c in E.items():
    gam[i] = gam[i] + c * moment(a, b)
for i in range(1, TMAX + 1, 2):
    assert gam[i].is_zero(), "odd t-powers must vanish"
g1, g2, g3 = gam[2], gam[4], gam[6]
d1 = g1
d2 = g2 - g1 * g1 * Fr(1, 2)
d3 = g3 - g1 * g2 + g1 * g1 * g1 * Fr(1, 3)

mp.mp.dps = 60
Xv = mp.findroot(lambda x: x**3 + x**2 + x - 1, mp.mpf("0.54"))
lam = -mp.log(Xv)
V1 = -2 * lam**2 - 4 * mp.polylog(2, Xv) + mp.polylog(2, Xv**2) + mp.pi**2 / 6
Lr = lambda z: mp.polylog(2, z) + mp.log(z) * mp.log(1 - z) / 2
V1b = Lr(Xv**2) - 4 * Lr(Xv) + mp.pi**2 / 6
C = mp.sqrt(2 * mp.pi / det.val(Xv)) * Xv / (1 - Xv)

print("X   =", Xv)
print("V1  =", V1, " (Rogers form:", V1b, ")")
print("det H' =", det, "=", det.val(Xv))
print("C   =", C)
print("d1  =", d1, "\n    =", d1.val(Xv))
print("d2  =", d2, "\n    =", d2.val(Xv))
print("d3  =", d3, "\n    =", d3.val(Xv))
claim = K(Fr(6309, 85184), Fr(2575, 42592), Fr(3819, 85184))
print("d2 - claimed exact =", d2 - claim)
claim1 = K(Fr(5813, 11616), Fr(127, 726), Fr(689, 11616))
print("d1 - claimed exact =", d1 - claim1)
