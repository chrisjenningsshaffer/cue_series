"""Corollary C: asymptotic expansion of c(n) from the k = 1, 2 terms of Theorem B.

 c(n) = M(n) + O(n^C e^{pi sqrt(n/18)}),  M(n) = (-1)^n (T_1(n) + T_2(n)),
 M(n) ~ pi/(8 sqrt(6 n')) sum_j 2^{j+1/2} Gamma(j+1/2) A^{-j-1/2} I_{j+3/2}(A) * Lambda_j(n),
   A = pi sqrt(n'/2), n' = n - 1/24,  Lambda_j = (-1)^n lam1_j + lam2_j/sqrt2,
   lam1_j = [w^{2j}] 1/cosh(pi i/6 + pi w/(4 sqrt3)),
   lam2_j = [w^{2j}] ( 1/cosh(-pi i/12 - pi w/(4 sqrt3)) + 1/cosh(5 pi i/12 - pi w/(4 sqrt3)) ).
 (Sonine: int_{-1}^1 (1-w^2)^{1/2} w^{2j} I_1(A sqrt(1-w^2)) dw = 2^{j+1/2} Gamma(j+1/2) A^{-j-1/2} I_{j+3/2}(A).)
 Elementary form: c(n) = e^{pi sqrt(n/2)}/(12 n) [ (3+(-1)^n) + (a1 + (-1)^n b1)/sqrt n + (a2 + (-1)^n b2)/n + ... ].
Writes asymptotics_output.txt.
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(__file__))
import mpmath as mp
import sympy as sp
from common import c_coeffs
from exact_formula import T_k

t0 = time.time()
mp.mp.dps = 60
out = []
P = out.append
J = 6
beta = mp.pi / (4 * mp.sqrt(3))
t1 = mp.taylor(lambda w: 1 / mp.cosh(1j * mp.pi / 6 + beta * w), 0, 2 * J)
t2 = mp.taylor(lambda w: 1 / mp.cosh(-1j * mp.pi / 12 - beta * w) + 1 / mp.cosh(5j * mp.pi / 12 - beta * w), 0, 2 * J)
lam1 = [mp.re(t1[2 * j]) for j in range(J + 1)]
lam2 = [mp.re(t2[2 * j]) for j in range(J + 1)]
P("Taylor coefficients (even part; odd part integrates to 0):")
for j in range(4):
    P(f"  j={j}: lam1 = {mp.nstr(lam1[j], 15)}   lam2/sqrt2 = {mp.nstr(lam2[j] / mp.sqrt(2), 15)}")
P(f"  check: lam1_0 = 2/sqrt3 = {mp.nstr(2 / mp.sqrt(3), 15)},  lam2_0/sqrt2 = 2 sqrt3 = {mp.nstr(2 * mp.sqrt(3), 15)}")
# Sonine identity check
A0 = mp.mpf(7.3)
for j in range(3):
    lhs = mp.quad(lambda w: mp.sqrt(1 - w * w) * w ** (2 * j) * mp.besseli(1, A0 * mp.sqrt(1 - w * w)), [-1, 0, 1])
    rhs = 2 ** (j + mp.mpf(1) / 2) * mp.gamma(j + mp.mpf(1) / 2) * A0 ** (-j - mp.mpf(1) / 2) * mp.besseli(j + mp.mpf(3) / 2, A0)
    P(f"  Sonine j={j}: |lhs-rhs| = {mp.nstr(abs(lhs - rhs), 3)}")


def M_bessel(n, JJ):
    npr = mp.mpf(n) - mp.mpf(1) / 24
    A = mp.pi * mp.sqrt(npr / 2)
    s = 0
    for j in range(JJ + 1):
        Lj = (-1) ** n * lam1[j] + lam2[j] / mp.sqrt(2)
        s += 2 ** (j + mp.mpf(1) / 2) * mp.gamma(j + mp.mpf(1) / 2) * A ** (-j - mp.mpf(1) / 2) * mp.besseli(j + mp.mpf(3) / 2, A) * Lj
    return mp.pi / (8 * mp.sqrt(6 * npr)) * s


c = c_coeffs(6000)
P("")
P("Relative errors (c(n) - approx)/c(n):  M = (-1)^n(T1+T2) exact quadrature;  B_J = Bessel expansion truncated at j <= J")
P(f"{'n':>6} {'(c-M)/c':>12} {'B_0':>11} {'B_1':>11} {'B_2':>11} {'B_3':>11} {'B_5':>11}")
for n in [100, 101, 400, 401, 1000, 1001, 3000, 3001, 6000, 5999]:
    M = (-1) ** n * mp.re(T_k(1, n, hi=True) + T_k(2, n, hi=True))
    row = [(c[n] - M) / c[n]] + [(c[n] - M_bessel(n, JJ)) / c[n] for JJ in (0, 1, 2, 3, 5)]
    P(f"{n:>6} " + " ".join(f"{float(r):>11.3e}" for r in row))

# elementary expansion with sympy
x = sp.symbols('x', positive=True)          # x = 1/sqrt(n)
n_ = 1 / x ** 2
npr = n_ - sp.Rational(1, 24)
A = sp.pi * sp.sqrt(npr / 2)
ORDER = 4


def Iasym(mu, A, M):
    return sum((-1) ** m * sp.prod([(4 * mu ** 2 - (2 * l - 1) ** 2) for l in range(1, m + 1)]) / (sp.factorial(m) * 8 ** m) / A ** m
               for m in range(M + 1)) / sp.sqrt(2 * sp.pi * A)


lam1s = [sp.nsimplify(0)] * (J + 1)
res = {}
for sgn in (+1, -1):
    tot = 0
    for j in range(ORDER):
        Lj = sp.Float(str(sgn * lam1[j] + lam2[j] / mp.sqrt(2)), 30)
        mu = sp.Rational(2 * j + 3, 2)
        tot += 2 ** (j + sp.Rational(1, 2)) * sp.gamma(j + sp.Rational(1, 2)) * A ** (-j - sp.Rational(1, 2)) * Iasym(mu, A, ORDER) * Lj
    expr = sp.pi / (8 * sp.sqrt(6 * npr)) * tot * sp.exp(A - sp.pi / (sp.sqrt(2) * x)) * 12 * n_
    ser = sp.series(sp.simplify(expr), x, 0, ORDER).removeO()
    res[sgn] = [sp.N(ser.coeff(x, i), 12) for i in range(ORDER)]
P("")
P("Elementary expansion  c(n) = e^{pi sqrt(n/2)}/(12n) * sum_i e_i n^{-i/2}:")
for i in range(ORDER):
    P(f"  n^(-{i}/2):  even n: {res[1][i]},   odd n: {res[-1][i]}")
P(f"{'n':>6} " + " ".join(f"{'I=' + str(I):>11}" for I in range(ORDER)) + "   (relative error after I correction terms)")
for n in [400, 401, 1000, 1001, 3000, 3001, 6000, 5999]:
    s = 1 if n % 2 == 0 else -1
    lead = mp.e ** (mp.pi * mp.sqrt(mp.mpf(n) / 2)) / (12 * n)
    row = []
    acc = 0
    for i in range(ORDER):
        acc += mp.mpf(str(res[s][i])) * mp.mpf(n) ** (-mp.mpf(i) / 2)
        row.append((c[n] - lead * acc) / c[n])
    P(f"{n:>6} " + " ".join(f"{float(r):>11.3e}" for r in row))
P(f"\nrun time {time.time() - t0:.1f} s")
with open(__file__.replace('.py', '_output.txt'), 'w') as fh:
    fh.write("\n".join(out) + "\n")
print("\n".join(out))
