"""Exact perturbative coefficients of Phi(e^{-h}) at the real saddle, in the field K = Q(X), X^3+X^2+X-1=0.

Phi(e^{-h}) ~ C h^{-1/2} e^{V1/h} exp(d1 h + d2 h^2 + ...), C = sqrt(2 pi / det(-H)) * X/(1-X).
Method: Phi = h^-2 (h/2pi)^(1/2) iint exp(F/h + g + h g1 + h^3 g3 + ...) dalpha dbeta (Poisson summation;
error exponentially small), F, g, g1 from log(x;q)_oo ~ sum_k B_k (-h)^(k-1)/k! Li_{2-k}(x); then a formal
Gaussian expansion at the saddle alpha = beta = -log X with Wick's theorem.
"""

import sys
from math import factorial

import sympy as sp
from sympy import Rational as R

order = int(sys.argv[1]) if len(sys.argv) > 1 else 2  # compute d1..d_order
xs = sp.symbols("x")
Xr = sp.CRootOf(xs**3 + xs**2 + xs - 1, 0)
K = sp.QQ.algebraic_field(Xr)
X = K.from_sympy(Xr)
one = K.one


# phi(u) = log(1-e^{-u}); phi^{(n)}(u) = (-x d/dx)^{n-1} [x/(1-x)] for n >= 1, x = e^{-u}
def phi_derivs(N):
    f = xs / (1 - xs)
    out = {1: f}
    for n in range(2, N + 1):
        f = sp.simplify(-xs * sp.diff(f, xs))
        out[n] = f
    return out


NMAX = 2 * order + 4
PD = phi_derivs(NMAX + 2)


def at(expr, val):
    return (
        K.from_sympy(sp.nsimplify(0) + expr.subs(xs, K.to_sympy(val)))
        if False
        else K.convert(sp.together(expr.subs(xs, K.to_sympy(val))))
    )


def ev(expr, val):
    e = sp.together(expr)
    n, d = sp.fraction(e)
    pn, pd = sp.Poly(n, xs), sp.Poly(d, xs)
    num = sum(
        (K.convert(c) * val ** int(m[0]) for m, c in zip(pn.monoms(), pn.coeffs())),
        K.zero,
    )
    den = sum(
        (K.convert(c) * val ** int(m[0]) for m, c in zip(pd.monoms(), pd.coeffs())),
        K.zero,
    )
    return num / den


X2 = X * X
phiX = {n: ev(PD[n], X) for n in PD}  # derivatives at alpha* (x = X)
phiS = {n: ev(PD[n], X2) for n in PD}  # at s* = alpha+beta (x = X^2)


# Taylor coefficients T[(i,j)] of F, g, g1 at the saddle (coefficient of u^i v^j)
def taylorF(i, j):
    c = K.zero
    if i + j >= 1 and i + j - 1 >= 1:
        c += phiS[i + j - 1]
    if j == 0 and i >= 2:
        c -= 2 * phiX[i - 1]
    if i == 0 and j >= 2:
        c -= 2 * phiX[j - 1]
    if (i, j) in ((2, 0), (0, 2)):
        c -= 2
    return c / (factorial(i) * factorial(j))


def taylorg(i, j):
    # g = -a - b + 1/2 phi(a+b) - phi(a) - phi(b)
    c = K.zero
    if i + j >= 1:
        c += K.convert(R(1, 2)) * phiS[i + j]
    if j == 0 and i >= 1:
        c -= phiX[i]
    if i == 0 and j >= 1:
        c -= phiX[j]
    if (i, j) in ((1, 0), (0, 1)):
        c -= 1
    return c / (factorial(i) * factorial(j))


def taylorg1(i, j):
    # g1 = -1/24 + psi(a+b)/12 - psi(a)/6 - psi(b)/6, psi = phi'
    c = (
        K.convert(R(-1, 24)) if (i, j) == (0, 0) else K.zero
    )  # -log(q)_oo contributes -h/24
    c += K.convert(R(1, 12)) * phiS[i + j + 1]
    if j == 0:
        c -= K.convert(R(1, 6)) * phiX[i + 1]
    if i == 0:
        c -= K.convert(R(1, 6)) * phiX[j + 1]
    return c / (factorial(i) * factorial(j))


# g3: from B4/4! (-h)^3 Li_{-2}: coefficient of h^3 in l(x) is -B4/24 * Li_{-2}(x) = (1/720) Li_{-2}(x)
# exponent contains -l(xy) + 2 l(x) + 2 l(y): h^3 * (1/720) * (-Li_{-2}(xy) + 2Li_{-2}(x) + 2Li_{-2}(y))
# Li_{-2}(x) = x(1+x)/(1-x)^3 = phi'''-related: (-x d/dx)^2 [x/(1-x)] = phi^{(3)} up to sign: (x d/dx)^2 x/(1-x) = Li_{-2}
# NOTE on signs: PD[n] = (-x d/dx)^{n-1}[x/(1-x)] = d^{n-1}/du^{n-1} psi(u), consistent with d/du = -x d/dx.
# For Li_{-2}(e^{-u}) = (x d/dx)^2 (x/(1-x)) = PD[3]; its u-derivatives are d^k/du^k PD[3] = PD[3+k]. So no (-1)^k.
def taylorg3(i, j):
    c = -K.convert(R(1, 720)) * phiS[3 + i + j]
    if j == 0:
        c += 2 * K.convert(R(1, 720)) * phiX[3 + i]
    if i == 0:
        c += 2 * K.convert(R(1, 720)) * phiX[3 + j]
    return c / (factorial(i) * factorial(j))


# polynomial ring in u, v, e (e = sqrt(h))
Rg, u, v, e = sp.ring("u,v,e", K)
E_MAX = 2 * order


def trunc(p):
    return Rg({m: c for m, c in p.items() if m[2] <= E_MAX})


expo = Rg(0)
for n in range(3, E_MAX + 3):
    for i in range(n + 1):
        expo += taylorF(i, n - i) * u**i * v ** (n - i) * e ** (n - 2)
for n in range(1, E_MAX + 1):
    for i in range(n + 1):
        expo += taylorg(i, n - i) * u**i * v ** (n - i) * e**n
for n in range(0, E_MAX - 1):
    for i in range(n + 1):
        expo += taylorg1(i, n - i) * u**i * v ** (n - i) * e ** (n + 2)
for n in range(0, E_MAX - 5):
    for i in range(n + 1):
        expo += taylorg3(i, n - i) * u**i * v ** (n - i) * e ** (n + 6)
expo = trunc(expo)
# exp(expo) truncated
ex = Rg(1)
term = Rg(1)
for k in range(1, E_MAX + 1):
    term = trunc(term * expo) * K.convert(R(1, k))
    ex += term
# Gaussian weight exp(F20 u^2 + F11 uv + F02 v^2); covariance S = (-H)^{-1}, H = [[2F20, F11],[F11, 2F02]]
F20, F11, F02 = taylorF(2, 0), taylorF(1, 1), taylorF(0, 2)
a, b, c = -2 * F20, -F11, -2 * F02
det = a * c - b * b
S = {(0, 0): c / det, (0, 1): -b / det, (1, 1): a / det}


def moment(i, j):
    # E[u^i v^j] by Wick: sum over pairings of the multiset
    idx = [0] * i + [1] * j
    n = len(idx)
    if n % 2:
        return K.zero
    from functools import lru_cache

    @lru_cache(None)
    def pair(rest):
        if not rest:
            return K.one
        first, others = rest[0], rest[1:]
        tot = K.zero
        for k in range(len(others)):
            key = tuple(sorted((first, others[k])))
            tot += S[key] * pair(others[:k] + others[k + 1 :])
        return tot

    return pair(tuple(idx))


series = {}
for m, cf in ex.items():
    i, j, k = m
    series[k] = series.get(k, K.zero) + cf * moment(i, j)
cs = [series.get(2 * k, K.zero) for k in range(order + 1)]
# log series d_k
import mpmath as mp

mp.mp.dps = 50


def num(z):
    return mp.mpf(sp.N(K.to_sympy(z), 60))


# convert exp-series c_k to log-series d_k numerically and exactly
c_exact = cs
d_exact = []
logs = [K.zero] * (order + 1)
# log(1 + sum c_k t^k) via recursion: d_n = c_n - (1/n) sum_{k=1}^{n-1} k d_k c_{n-k}
for n in range(1, order + 1):
    s = c_exact[n]
    for k in range(1, n):
        s -= K.convert(R(k, n)) * logs[k] * c_exact[n - k]
    logs[n] = s
for n in range(1, order + 1):
    print(f"d{n} = {K.to_sympy(logs[n])}")
    print(f"   = {sp.N(K.to_sympy(logs[n]), 40)}")
    # express as rational combination of 1, X, X^2
    print(
        "   in basis 1, X, X^2:",
        [sp.nsimplify(cc) for cc in reversed(logs[n].to_list())]
        if hasattr(logs[n], "to_list")
        else logs[n],
    )
print("det(-H) =", K.to_sympy(det), "=", sp.N(K.to_sympy(det), 30))
